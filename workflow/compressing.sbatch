#!/bin/bash
#SBATCH --job-name="compressing"
#SBATCH --mail-user="anika.john@bsse.ethz.ch"
#SBATCH --mail-type=END
#SBATCH --mail-type=BEGIN
#SBATCH --mem-per-cpu=10000
#SBATCH --cpus-per-task=64     
####### --partition=light
#SBATCH --time=72:00:00

# BOTTLENECK SAMPLE
# input=./../results_pre_optimized_CRF02_AG/AmpliSeq/CRF02_AG/USB-VIR-NGS-1091/diamond

# input="../../results_pre_optimized_CRF02_AG/Agilent/CRF02_AG/USB-VIR-NGS-1098/diamond/search_results_mates.tsv"
output="../../results_optimized_B/InHouse/B/USB-VIR-NGS-987/diamond/search_results_mates.tsv.bgz"


# bgzip -@ 32 -c $input > $output


kingdom_results="../../results_optimized_B/InHouse/B/USB-VIR-NGS-987/diamond_Hom_test/chunks/kingdom_summary.csv.gz"
species_results="../../results_optimized_B/InHouse/B/USB-VIR-NGS-987/diamond_Hom_test/chunks/species_summary.csv.gz"


python ./scripts/preprocessing_chunks.py -f $output \
        -m InHouse \
        -s USB-VIR-NGS-987 \
        -o1 $kingdom_results \
        -o2 $species_results \
        > ../../results_optimized_B/InHouse/B/USB-VIR-NGS-987/diamond_Hom_test/chunks/preprocessing_chunks_USB-VIR-NGS-987.log 2>&1

        