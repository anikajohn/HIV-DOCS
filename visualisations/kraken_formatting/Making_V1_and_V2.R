library(ggplot2)
library(data.table)
library(dplyr)
library(stringr)
library(readxl)
library(tidyr)


setwd("/Users/anjohn/Desktop/euler/HIV/GitHub/visualisations/kraken_formatting/")
options(warn=-1)

#This is the ground truth from here: 
# https://docs.google.com/spreadsheets/d/13wZlPooaLDeDmYP1fXoxkoC_s9_gkeSoJc8b_161ZJ0/edit?gid=186260966#gid=186260966
Overview = read_excel("final_datasets/V1_vs_V2/HIV_NGS_V1_V2_v2_export.xlsx") 
write.csv(Overview,file = "final_datasets/V1_vs_V2/GroundTruth_SampleOverview.csv", row.names = FALSE)

Overview = read.csv("final_datasets/V1_vs_V2/GroundTruth_SampleOverview.csv")

V1 = Overview %>% filter(NGS.Protokoll == "V1")

V2 = Overview %>% filter(NGS.Protokoll == "V2") 


write.csv(V1,"final_datasets/V1_vs_V2/V1_SampleNumbers.csv",row.names =FALSE)
write.csv(V2,"final_datasets/V1_vs_V2/V2_SampleNumbers.csv",row.names =FALSE)
