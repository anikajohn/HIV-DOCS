#!/bin/bash
#SBATCH --job-name=start_run  
#SBATCH --output=start_run.out         
#SBATCH --mail-user="user@example.com"
#SBATCH --mail-type=END
#SBATCH --mail-type=BEGIN
#SBATCH --error=start_run.err        
#SBATCH --ntasks=1                  
#SBATCH --cpus-per-task=50
#SBATCH --time=96:00:00             
#SBATCH --mem-per-cpu=5G                  
#SBATCH --partition=normal 

# conda activate blast
# Accept job name as the first argument
# bash run_pipeline.sh pre_optimized_A kraken2/V1
# bash run_pipeline.sh pre_optimized_B kraken2/V1
# bash run_pipeline.sh pre_optimized_C kraken2/V1
# bash run_pipeline.sh pre_optimized_CRF31_BC kraken2/V1
# bash run_pipeline.sh pre_optimized_CRF02_AG kraken2/V1
# bash run_pipeline.sh pre_optimized_CRF01_AE kraken2/V1
# bash run_pipeline.sh pre_optimized_D kraken2/V1
# bash run_pipeline.sh pre_optimized_F1 kraken2/V1
# bash run_pipeline.sh pre_optimized_G kraken2/V1


# bash run_pipeline.sh pre_optimized_A kraken2/V2
# bash run_pipeline.sh pre_optimized_B kraken2/V2
# bash run_pipeline.sh pre_optimized_C kraken2/V2
# bash run_pipeline.sh pre_optimized_CRF31_BC kraken2/V2
# bash run_pipeline.sh pre_optimized_CRF02_AG kraken2/V2
# bash run_pipeline.sh pre_optimized_CRF01_AE kraken2/V2
# bash run_pipeline.sh pre_optimized_D kraken2/V2
# bash run_pipeline.sh pre_optimized_F1 kraken2/V2
# bash run_pipeline.sh pre_optimized_G kraken2/V2


# bash run_pipeline.sh pre_optimized_A low_level/V2
# bash run_pipeline.sh pre_optimized_B low_level/V2
# bash run_pipeline.sh pre_optimized_CRF02_AG low_level/V2
# bash run_pipeline.sh pre_optimized_CRF01_AE low_level/V2

# bash run_pipeline_run222.sh

##### RUNNING Multi-ref pipeline for CRF02_AG only ########


bash run_pipeline.sh optimized_CRF02_AG kraken2/V1

bash run_pipeline.sh optimized_CRF02_AG kraken2/V2
