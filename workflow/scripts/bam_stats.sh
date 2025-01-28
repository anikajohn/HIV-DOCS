#!/bin/bash

org_bam="/cluster/work/bewi/members/anjohn/projects/HIV/results/Twist/B/USB-VIR-NGS-977/alignment/REF_aln.bam"
output_dir="/cluster/scratch/anjohn/"
diamond_out="/cluster/work/bewi/members/anjohn/projects/HIV/results/Twist/B/USB-VIR-NGS-977/diamond/search_results_mates.tsv"

samtools view -h -f 76 -b "$org_bam" > "${output_dir}R1.bam"
samtools view -h -f 140 -b "$org_bam" > "${output_dir}R2.bam"

awk -F'\t' '$1 ~ /1$/ {print substr($1, 1, length($1)-2)}' "${diamond_out}" | sort | uniq > "${output_dir}R1_names.txt"
awk -F'\t' '$1 ~ /2$/ {print substr($1, 1, length($1)-2)}' "${diamond_out}" | sort | uniq > "${output_dir}R2_names.txt"

samtools view -h -N "${output_dir}R1_names.txt" -b "${output_dir}R1.bam" > "${output_dir}R1_filtered.bam"
samtools view -h -N "${output_dir}R2_names.txt" -b "${output_dir}R2.bam" > "${output_dir}R2_filtered.bam"

samtools stats "${output_dir}R1_filtered.bam" > R1_stats.txt
samtools stats "${output_dir}R2_filtered.bam" > R2_stats.txt