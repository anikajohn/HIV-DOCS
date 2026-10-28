# HIV-DOCS - HIV diagnostic pipeline for clinical viral samples 

This snakemake pipeline was developed to classify unaligned reads in clinical (HIV) samples. The workflow consists of the following steps:

**1. Preprocessing**  
  
Paired-end reads are pre-processed, which includes:
- **Quality assessment**: FastQC (version 0.12.1) generates quality reports for both raw and processed reads
- **Adaptor trimming**: Trimmomatic (paired-end mode) trims adaptors using `ILLUMINACLIP:<adapters>:2:40:15`, where `<adapters>` is chosen automatically from the sample sheet's `lib` column: `TruSeq.fa` for `InHouse`/`Agilent`/`Twist` libraries, `TruSeq_AmpliSeq.fa` otherwise (e.g. `AmpliSeq`)
- **Base quality filtering**: PRINSEQ-lite filters reads based on:
  - Minimum read length (`min_read_length`)
  - Maximum GC content (`max_read_gc`)
  - Minimum mean quality score (`min_read_qual_mean`)
  - Right-side trimming of ambiguous N bases (6 bases using `-trim_ns_right 6`)
    
**2. Alignment**  
  
Alignment is performed using BWA (version 0.7.18). A fasta file containing multiple sequences can serve as reference, e.g. in case of highly diverse genomes like HIV. Supplementary and non-primary alignments are excluded from the final BAM file using samtools.

**3. Read classification**  
  
Unaligned reads are subjected to taxonomic classification using:
- **Kraken2**: Performs taxonomic classification of unmapped reads against a specified database, generating classification files and reports with `--report-zero-counts` enabled
- **Bracken**: Estimates species and domain-level abundance from Kraken2 reports using Bayesian re-estimation. The pipeline generates both:
  - Domain-level classifications (`bracken_domain`)
  - Species-level classifications (`bracken_species`)

  Samples with too few classified reads (classification rate ≤2%, or fewer than 15 classified reads) are skipped for Bracken by default. Pass `-F`/`--forceall` to Snakemake to run Bracken on all samples regardless.

## Configuration

The pipeline requires a configuration file (YAML format) with the following parameters:

- `Subtype`: HIV subtype/variant being processed (e.g. `A`, `CRF02_AG`)
- `Batch`: Library prep protocol version (e.g. `V1`, `V2`)
- `samples`: Path to the sample sheet (TSV, see `workflow/README.md`)
- `input_dir`: Directory containing input FASTQ files, relative to `PROJECT_ROOT` (see below)
- `result_dir`: Directory results are written to, relative to `PROJECT_ROOT`
- `reference_sequence`: Path to the reference genome fasta file, relative to `PROJECT_ROOT`
- `kraken2_db`: Path to the Kraken2 database, relative to the `workflow/` directory (e.g. `standard_db`)
- `min_read_length`: Minimum read length threshold for quality filtering
- `max_read_gc`: Maximum GC content threshold for quality filtering
- `min_read_qual_mean`: Minimum mean quality score for reads
- `read_length`: Read length for Bracken estimation (default: 150)
- `bracken_threshold`: Minimum number of reads for Bracken (default: 10)

Example configs are organized by protocol under `workflow/config_files/`: `kraken2/` for the standard classification pipeline, `low_level/` for the low viral load (LLV) variant, each further split by library prep version (`V1`, `V2`).

`input_dir`/`result_dir`/`reference_sequence` are stored relative to a `PROJECT_ROOT` that's specific to your machine and never committed - copy `workflow/.env.example` to `workflow/.env` and set it there. See `workflow/README.md` for details.

## Running the pipeline

See `workflow/README.md` for detailed instructions on running the pipeline with Snakemake.
