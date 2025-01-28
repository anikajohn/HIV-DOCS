#!/bin/bash

# org_bam="/cluster/work/bewi/members/anjohn/projects/HIV/results/Twist/B/USB-VIR-NGS-977/alignment/REF_aln.bam"
output_dir="./"
diamond_out="/cluster/work/bewi/members/anjohn/projects/HIV/results/Twist/B/USB-VIR-NGS-977/diamond/search_results_mates.tsv"
fasta="/cluster/work/bewi/members/anjohn/projects/HIV/results/Twist/B/USB-VIR-NGS-977/unmapped/unmapped_read_mates.fasta"

# samtools view -h -f 76 -b "$org_bam" > "${output_dir}R1.bam"
# samtools view -h -f 140 -b "$org_bam" > "${output_dir}R2.bam"

cat "${diamond_out}" | grep -w Eukaryota | awk -F'\t' '{print $1}' | sort | uniq > "${output_dir}euk_names.txt"
grep -A 1 -f "${output_dir}euk_names.txt" "${fasta}" | grep -v "^--$" > filtered.fasta