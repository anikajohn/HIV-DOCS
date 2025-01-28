#!/bin/bash
#SBATCH --job-name="preprocessing"
#SBATCH --mail-user="anika.john@bsse.ethz.ch"
#SBATCH --mail-type=END
#SBATCH --mem-per-cpu=20000
####### --partition=light
#SBATCH --time=10:00:00

python preprocessing.py -f '../results/Twist/B/USB-VIR-NGS-973/diamond/search_results_mates.tsv'