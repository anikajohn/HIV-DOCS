# Metagenomics pipeline for clinical viral samples 

This snakemake pipeline was developed to classify unaligned reads in clinical (HIV) samples. The workflow consists of the following steps:

**1. Preprocessing**  
  
Paired-end reads are pre-processed, which includes:
- **Quality assessment**: FastQC (version 0.12.1) generates quality reports for both raw and processed reads
- **Adaptor trimming**: Trimmomatic (paired-end mode) trims NexteraPE adaptors using the parameters `ILLUMINACLIP:NexteraPE-PE.fa:2:40:15`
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

## Configuration

The pipeline requires a configuration file (YAML format) with the following parameters:

- `input_dir`: Directory containing input FASTQ files
- `reference_sequence`: Path to the reference genome fasta file
- `kraken2_db`: Path to the Kraken2 database
- `min_read_length`: Minimum read length threshold for quality filtering
- `max_read_gc`: Maximum GC content threshold for quality filtering
- `min_read_qual_mean`: Minimum mean quality score for reads
- `read_length`: Read length for Bracken estimation (default: 150)
- `bracken_threshold`: Minimum number of reads for Bracken (default: 10)

## Running the pipeline

See `workflow/README.md` for detailed instructions on running the pipeline with Snakemake.
