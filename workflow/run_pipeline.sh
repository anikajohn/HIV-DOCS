#!/usr/bin/env bash

# Accept job name as the first argument
#  bash run_pipeline.sh pre_optimized_F1 kraken2/V1
JOB_NAME="$1" #optimized_CRF01_AE
PROTOCOL="$2" #kraken2/V2 

# OPTIONAL_ARGS="$OPTIONAL_ARGS --forcerun bracken_species bracken_domain"
# OPTIONAL_ARGS="$OPTIONAL_ARGS --allowed-rules rule adaptor_trimming filter_base_quality qc_read_summary_stats read_summary_stats"
OPTIONAL_ARGS="$OPTIONAL_ARGS --rerun-triggers mtime --rerun-incomplete"
# OPTIONAL_ARGS="$OPTIONAL_ARGS -F"
#OPTIONAL_ARGS="$OPTIONAL_ARGS --forcerun preprocessing_output"
# OPTIONAL_ARGS="$OPTIONAL_ARGS --rerun-incomplete"
# OPTIONAL_ARGS="$OPTIONAL_ARGS --keep-incomplete"


# Check if job name was provided
if [ -z "$JOB_NAME" ]; then
  echo "Usage: $0 <job-name> [additional snakemake args]"
  exit 1
fi

# Shift the first argument so remaining ones can go to Snakemake
shift 2

config="config_files/${PROTOCOL}/config_${JOB_NAME}.yaml"
echo "$config"
if [ ! -f "$config" ]; then
  echo "Configuration file $config does not exist."
  exit 1
fi

sbatch \
  --job-name="${JOB_NAME}_${PROTOCOL}" \
  --mail-type=END \
  --mail-type=BEGIN \
  --mem-per-cpu=1000 \
  --time=72:00:00 \
  --mail-user="anika.john@bsse.ethz.ch" \
  -o "snake.out_${JOB_NAME}_${PROTOCOL}" -e "snake.err_${JOB_NAME}_${PROTOCOL}" \
  --wrap="snakemake \
    --profile profile_simple/ \
    --printshellcmds \
    --cores 200 \
    --use-conda \
    --configfile $config \
    --latency-wait 500 \
    --show-failed-logs \
    \$OPTIONAL_ARGS \
    $*"
