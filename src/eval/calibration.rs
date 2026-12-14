use std::fmt::Write as _;
use std::io::{self, BufRead, Write};

const SCORES: usize = 255;
const PROFILE_HEADER: &str = "# kira-mapq-calibration v1";

#[derive(Clone, Copy, Debug, Default)]
struct Bin {
    total: u64,
    wrong: u64,
}

/// Counts for the reliability of each reported MAPQ, excluding unavailable values.
#[derive(Clone, Debug)]
pub struct MapqReliability {
    bins: [Bin; SCORES],
}

impl Default for MapqReliability {
    fn default() -> Self {
        Self {
            bins: [Bin::default(); SCORES],
        }
    }
}

impl MapqReliability {
    pub(super) fn observe(&mut self, mapq: u8, incorrect: bool) {
        if let Some(bin) = self.bins.get_mut(usize::from(mapq)) {
            bin.total += 1;
            bin.wrong += u64::from(incorrect);
        }
    }

    /// Render exact-score buckets, Wilson 95% intervals, Brier score and ECE.
    pub fn render_report(&self) -> String {
        let mut out = String::new();
        let (mut n, mut squared_error, mut absolute_error) = (0u64, 0.0, 0.0);
        for (quality, bin) in self
            .bins
            .iter()
            .enumerate()
            .filter(|(_, bin)| bin.total > 0)
        {
            let total = bin.total as f64;
            let wrong = bin.wrong as f64;
            let expected = 10.0_f64.powf(-(quality as f64) / 10.0);
            let observed = wrong / total;
            let (lower, upper) = wilson_95(total, observed);
            let _ = writeln!(
                out,
                "[MAPQ] mapq={quality} n={} wrong={} expected_error={expected:.8} observed_error={observed:.8} wilson_95_low={lower:.8} wilson_95_high={upper:.8}",
                bin.total, bin.wrong
            );
            n += bin.total;
            squared_error += wrong * (1.0 - expected).powi(2) + (total - wrong) * expected.powi(2);
            absolute_error += total * (observed - expected).abs();
        }
        if n == 0 {
            out.push_str("[MAPQ] n=0 brier=NA ece=NA\n");
        } else {
            let _ = writeln!(
                out,
                "[MAPQ] n={n} brier={:.8} ece={:.8}",
                squared_error / n as f64,
                absolute_error / n as f64,
            );
        }
        out
    }
}

fn wilson_95(n: f64, proportion: f64) -> (f64, f64) {
    let z = 1.959963984540054_f64;
    let z_squared = z * z;
    let denominator = 1.0 + z_squared / n;
    let midpoint = (proportion + z_squared / (2.0 * n)) / denominator;
    let radius =
        z * ((proportion * (1.0 - proportion) + z_squared / (4.0 * n)) / n).sqrt() / denominator;
    ((midpoint - radius).max(0.0), (midpoint + radius).min(1.0))
}

/// Optional, dataset-specific remapping of reported MAPQ values.
#[derive(Clone, Debug)]
pub struct MapqCalibration {
    scores: [u8; SCORES],
}

impl MapqCalibration {
    /// Fit monotone error probabilities by pooling adjacent score buckets.
    ///
    /// Each observed bucket has a Jeffreys prior of half an error and half a
    /// success. Unobserved scores use the next lower fitted score or zero if
    /// no lower score was observed. Validate the profile on held-out truth
    /// before applying it to production inputs.
    pub fn fit(reliability: &MapqReliability) -> Option<Self> {
        struct Block {
            first: usize,
            total: f64,
            wrong: f64,
        }

        impl Block {
            fn error(&self) -> f64 {
                self.wrong / self.total
            }
        }

        let mut blocks: Vec<Block> = Vec::new();
        for (quality, bin) in reliability
            .bins
            .iter()
            .enumerate()
            .filter(|(_, bin)| bin.total > 0)
        {
            let mut block = Block {
                first: quality,
                total: bin.total as f64 + 1.0,
                wrong: bin.wrong as f64 + 0.5,
            };
            while blocks
                .last()
                .is_some_and(|previous| previous.error() < block.error())
            {
                let previous = blocks.pop().expect("adjacent calibration block");
                block.first = previous.first;
                block.total += previous.total;
                block.wrong += previous.wrong;
            }
            blocks.push(block);
        }
        if blocks.is_empty() {
            return None;
        }

        let mut scores = [0; SCORES];
        for (index, block) in blocks.iter().enumerate() {
            let end = blocks.get(index + 1).map_or(SCORES, |next| next.first);
            scores[block.first..end].fill((-10.0 * block.error().log10()).round() as u8);
        }
        Some(Self { scores })
    }

    /// Apply the fitted quality. Leave the SAM unavailable sentinel intact.
    pub fn apply(&self, mapq: u8) -> u8 {
        self.scores.get(usize::from(mapq)).copied().unwrap_or(mapq)
    }

    pub fn read(reader: impl BufRead) -> io::Result<Self> {
        let invalid = |line| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid MAPQ calibration profile at line {line}"),
            )
        };
        let mut lines = reader.lines();
        if lines.next().transpose()?.as_deref() != Some(PROFILE_HEADER) {
            return Err(invalid(1));
        }
        let mut scores = [0; SCORES];
        for index in 0..SCORES {
            let line = lines
                .next()
                .transpose()?
                .ok_or_else(|| invalid(index + 2))?;
            let (quality, output) = line.split_once('\t').ok_or_else(|| invalid(index + 2))?;
            let output = output.parse::<u8>().map_err(|_| invalid(index + 2))?;
            if quality.parse::<usize>().ok() != Some(index)
                || output == u8::MAX
                || index > 0 && output < scores[index - 1]
            {
                return Err(invalid(index + 2));
            }
            scores[index] = output;
        }
        if lines.next().transpose()?.is_some() {
            return Err(invalid(SCORES + 2));
        }
        Ok(Self { scores })
    }

    pub fn write(&self, mut writer: impl Write) -> io::Result<()> {
        writeln!(writer, "{PROFILE_HEADER}")?;
        for (quality, output) in self.scores.iter().enumerate() {
            writeln!(writer, "{quality}\t{output}")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn calibration_pools_nonmonotone_buckets_and_preserves_missing_mapq() {
        let mut reliability = MapqReliability::default();
        reliability.observe(10, false);
        reliability.observe(30, true);
        reliability.observe(255, true);
        let profile = MapqCalibration::fit(&reliability).unwrap();
        assert_eq!(profile.apply(9), 0);
        assert_eq!(profile.apply(10), 3);
        assert_eq!(profile.apply(20), 3);
        assert_eq!(profile.apply(30), 3);
        assert_eq!(profile.apply(254), 3);
        assert_eq!(profile.apply(255), 255);
        let mut output = Vec::new();
        profile.write(&mut output).unwrap();
        assert_eq!(
            MapqCalibration::read(output.as_slice()).unwrap().scores,
            profile.scores
        );
        let mut corrupt = output.clone();
        corrupt.extend_from_slice(b"255\t255\n");
        assert!(MapqCalibration::read(corrupt.as_slice()).is_err());
    }

    #[test]
    fn reliability_uses_sam_phred_error_probabilities() {
        let mut reliability = MapqReliability::default();
        reliability.observe(10, true);
        reliability.observe(10, false);
        let report = reliability.render_report();
        assert!(report.contains("n=2 wrong=1 expected_error=0.10000000 observed_error=0.50000000"));
        assert!(report.contains("brier=0.41000000 ece=0.40000000"));
    }
}
