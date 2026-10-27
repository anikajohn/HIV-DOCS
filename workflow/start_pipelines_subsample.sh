#!/bin/bash
#SBATCH --job-name=start_run  
#SBATCH --output=start_run.out         
#SBATCH --mail-user="anika.john@bsse.ethz.ch"
#SBATCH --mail-type=END
#SBATCH --mail-type=BEGIN
#SBATCH --error=start_run.err        
#SBATCH --ntasks=1                  
#SBATCH --cpus-per-task=50
#SBATCH --time=96:00:00             
#SBATCH --mem-per-cpu=5G                  
#SBATCH --partition=normal 

#
##### RUNNING SUBSAMPLE EXPERIEMENT ########

#V1 vs V2
# bash run_pipeline_subsample.sh pre_optimized_A kraken2_subsample/V1
bash run_pipeline_subsample.sh pre_optimized_B kraken2_subsample/V1
bash run_pipeline_subsample.sh pre_optimized_C kraken2_subsample/V1
bash run_pipeline_subsample.sh pre_optimized_CRF31_BC kraken2_subsample/V1
bash run_pipeline_subsample.sh pre_optimized_CRF02_AG kraken2_subsample/V1
bash run_pipeline_subsample.sh pre_optimized_CRF01_AE kraken2_subsample/V1
bash run_pipeline_subsample.sh pre_optimized_D kraken2_subsample/V1
bash run_pipeline_subsample.sh pre_optimized_F1 kraken2_subsample/V1
bash run_pipeline_subsample.sh pre_optimized_G kraken2_subsample/V1

bash run_pipeline_subsample.sh pre_optimized_A kraken2_subsample/V2
bash run_pipeline_subsample.sh pre_optimized_B kraken2_subsample/V2
bash run_pipeline_subsample.sh pre_optimized_C kraken2_subsample/V2
bash run_pipeline_subsample.sh pre_optimized_CRF31_BC kraken2_subsample/V2
bash run_pipeline_subsample.sh pre_optimized_CRF02_AG kraken2_subsample/V2
bash run_pipeline_subsample.sh pre_optimized_CRF01_AE kraken2_subsample/V2
bash run_pipeline_subsample.sh pre_optimized_D kraken2_subsample/V2
bash run_pipeline_subsample.sh pre_optimized_F1 kraken2_subsample/V2
bash run_pipeline_subsample.sh pre_optimized_G kraken2_subsample/V2


#LLV
bash run_pipeline_subsample.sh pre_optimized_A low_level_subsample/V2
bash run_pipeline_subsample.sh pre_optimized_B low_level_subsample/V2
bash run_pipeline_subsample.sh pre_optimized_CRF02_AG low_level_subsample/V2
bash run_pipeline_subsample.sh pre_optimized_CRF01_AE low_level_subsample/V2