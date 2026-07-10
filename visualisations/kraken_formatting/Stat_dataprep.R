library(tidyverse)
library(data.table)

###############################################################
#This script is used to preprocess data for the statistical
#analysis of the pol region coverage. 
#PREQUISIT: run regional_coverage.ipynb
###############################################################


####INPUT####

##LLV Data set input ##
dir_LLV = "final_datasets/LLV"
Sample_no_file = "final_datasets/LLV/V2_SampleNumbers.csv"

##V1 vs V2 Data set input ##
dir_V1vsV2 = "final_datasets/V1_vs_V2"
excluded_subtypes = c("D","F1","CRF31_BC")
specific_samples ="final_datasets/V1_vs_V2/protocols_matching.csv"

###DATA PREP #######

##LLV Data prep ##

#file made with regional_coverage.ipynb
files = list.files(dir_LLV,
                   pattern = "coverage_summary_region.csv.gz",
                   full.names = TRUE,
                   recursive = TRUE)

dt_LLV = files %>% 
  map(~fread(.)) %>% 
  bind_rows()

dt_sample_no = fread(Sample_no_file)

dt_sample_no = dt_sample_no %>%  
  melt(., id.vars = c("Subtype","Sample.No.","NGS.Protokoll"), 
       variable.name = "library", value.name = "sample")

dt_LLV = dt_LLV %>% 
  merge(.,dt_sample_no[,.(sample,Sample.No.)], by = 'sample')


##V1 vs. V2 Data prep ##


files = list.files(dir_V1vsV2,
                   pattern = "coverage_summary_region.csv.gz",
                   full.names = TRUE,
                   recursive = TRUE)


matches = fread(specific_samples)

matches_long = melt(matches, 
                    id.vars = c("Sample.No.", "Subtype", "libary"), 
                    measure.vars = patterns(NGS.Protokoll = "^NGS.Protokoll", 
                                            seq_sample = "^seq_sample"),
                    variable.name = "Version")

matches_long = setnames(matches_long,
                        old = c("libary", "NGS.Protokoll","seq_sample"), 
                        new = c("method", "protocol","sample"))

dt_V1vsV2 = files %>% 
  map(~fread(.)) %>% 
  bind_rows() %>% 
  merge(.,matches_long[,.(sample,Sample.No.)], by = 'sample')


###DATA save #######


# write_tsv(dt_LLV,file = "stats_dataset_llv.tsv" )
# write_tsv(dt_V1vsV2,file = "stats_dataset_V1vsV2.tsv")




