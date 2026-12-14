use std::fs::File;
use std::io::{BufReader, BufWriter, Write, stdin};

use anyhow::{Context, Result};

use crate::cli::EvalArgs;
use crate::eval::{EvalConfig, MapqCalibration, TruthDataset, evaluate_with_truth, render_report};

/// Run the `eval` subcommand: score a SAM file against truth-in-name read ids.
pub fn cmd_eval(args: EvalArgs) -> Result<()> {
    let mapq_thresholds: Vec<u8> = args
        .mapq_thresholds
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| {
            s.parse::<u8>()
                .with_context(|| format!("invalid MAPQ threshold '{s}'"))
        })
        .collect::<Result<_>>()?;
    let independent_truth = args
        .truth_tsv
        .as_ref()
        .map(|path| {
            let reader = BufReader::new(File::open(path)?);
            TruthDataset::read(reader)
                .with_context(|| format!("read independent truth {}", path.display()))
        })
        .transpose()?;
    let default_tolerance = if independent_truth.is_some() { 0 } else { 150 };
    let cfg = EvalConfig {
        tolerance: args.tolerance.unwrap_or(default_tolerance),
        mapq_thresholds,
    };

    let reader: Box<dyn std::io::BufRead> = if args.sam.as_os_str() == "-" {
        Box::new(BufReader::new(stdin()))
    } else {
        Box::new(BufReader::new(File::open(&args.sam).with_context(
            || format!("open SAM file {}", args.sam.display()),
        )?))
    };

    let mut dump_writer: Option<BufWriter<File>> = match &args.dump_attribution {
        Some(path) => {
            Some(BufWriter::new(File::create(path).with_context(|| {
                format!("create attribution dump {}", path.display())
            })?))
        }
        None => None,
    };

    let counts = evaluate_with_truth(reader, &cfg, dump_writer.as_mut(), independent_truth)?;
    if let Some(w) = dump_writer.as_mut() {
        w.flush().context("flush attribution dump")?;
    }
    print!("{}", render_report(&counts));
    if args.mapq_reliability {
        print!("{}", counts.mapq_reliability.render_report());
    }
    if let Some(path) = args.write_mapq_calibration {
        let profile = MapqCalibration::fit(&counts.mapq_reliability)
            .context("no mapped truth records with available MAPQ for calibration")?;
        let mut writer = BufWriter::new(
            File::create(&path)
                .with_context(|| format!("create MAPQ profile {}", path.display()))?,
        );
        profile.write(&mut writer).context("write MAPQ profile")?;
        writer.flush().context("flush MAPQ profile")?;
    }
    Ok(())
}
