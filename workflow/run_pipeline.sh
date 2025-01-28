#!/usr/bin/env bash
sbatch \
  --mail-type=END \
  --mem-per-cpu=10000 \
  --time=72:00:00 \
  --mail-user="anika.john@bsse.ethz.ch" \
  -o snake.out -e snake.err \
snakemake \
  --profile profile_simple/ \
  --rerun-triggers mtime \
  --rerun-incomplete \
  --keep-incomplete \
  --printshellcmds \
  --cores 200 \
  --use-conda \
  --latency-wait 120 \
  --show-failed-logs \
  "$@"