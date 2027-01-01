# PBMC 1k v3 hit groups

The two reads and their Phred qualities come from [10x Genomics PBMC 1k v3](https://www.10xgenomics.com/datasets/1-k-pbm-cs-from-a-healthy-donor-v-3-chemistry-3-standard-3-0-0)
([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). Names were replaced.
FASTQ comments carry the observed CB, CR, UR and UY. RX duplicates UR for
the generic UMI interface. No gene or alignment labels are supplied.

Each FASTA record is the [Ensembl release 93 GRCh38 chromosome 21](https://ftp.ensembl.org/pub/release-93/fasta/homo_sapiens/dna/)
window from P - 80 through P + 170 inclusive, where P is the one-based
position in its name. The GTF projects one compatible exon per gene onto
the corresponding window. STARsolo 2.7.11b on chromosome 21 with forward
strand and Gene assignment reported two 91M hits per read. The expected
start in each window is 81. The expected gene for pbmc1 is ENSG00000160223
and for pbmc2 is ENSG00000232010. The ordering of tied loci is immaterial.

For an external check, align with mem -x splice --complete-hits -C and run
kira-umi count --stdin hits.bam --annotation pbmc.gtf --strandedness forward
--per-cell --umi-tag UR --resolve-gene-hits --ambiguous skip. Each cell
must have one molecule and one supporting read for its expected gene.
