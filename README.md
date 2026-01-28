# Metagenomics pipeline for the clinical viral samples 

This snakemake pipeline was developed to classify unaligned reads in clinical (HIV) samples. The workflow consists of the following steps, where : 

**1. Preprocessing** 
  
Paired-end reads are pre-processed, which includes generating a quality report using FastQC (version 0.12.1) and trimming NexteraPE adaptors, frequently observed in the FastQC report, using Trimmomatic (version 0.39) with adaptors_to_trim set to `"ILLUMINACLIP:NexteraPE-PE.fa:2:40:15"`. Subsequently the preprocessing is completed by filtering low-quality reads using PRINSEQ (version 0.20.4) with settings `min_len=50, max_gc=70, and min_qual_mean=30`; parameter values can be adjusted in the config.yaml file.

**2. Alignment**  

Alignment is performed using using bwa (version 0.7.18). Fasta file containing multiple sequences can serve as refernce, e.g. in case of highly diverse genomes like HIV. Supplementary and non-primary alignments are excluded using samtools view (version 1.20) by specifying `-F 2304`. Subsequently unaligned reads are extracted using samtools view (version 1.20) with the setting `-f 12`.

**3. Read classification**  
  
Unaligned reads are subjected to a DIAMOND blastx (version v2.1.9.163) search using the blast `nr database`, previously configured for DIAMOND. The DIAMOND blastx search is configured such that `--outfmt 6 qseqid stitle evalue bitscore staxids sscinames sskingdoms`, `--evalue 1e-3` and `--top 10`. The resulting hit table is summarised and reads that mapped to more than one species are excluded, in order to avoid bias through hits in homologous genes. 


