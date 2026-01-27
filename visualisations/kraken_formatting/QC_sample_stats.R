library(ggplot2)
library(data.table)
library(purrr)
library(dplyr)
library(stringr)
library(readxl)
library(tidyr)


setwd("/Users/anjohn/Desktop/euler/HIV/GitHub/visualisations/kraken_formatting/")
options(warn=-1)


files = list.files("../../../results_kranken2/", 
                   pattern = "qc_read_summary_stats.csv",
                   full.names = TRUE,
                   recursive = TRUE)

cov_files = list.files("../../../results_kranken2", 
                   pattern = "coverage_comparison_sample.csv",
                   full.names = TRUE,
                   recursive = TRUE)


protocol_V1 = read.csv("V1_SampleNumbers.csv") 

protocol_V1_for_matching = melt(setDT(protocol_V1), 
                                id.vars = c("Sample No."), 
                                variable.name = "libary", 
                                value.name = "seq_sample_V1") %>% 
  filter(libary %in% c('Agilent 2.Runde', 
                       "AmpliSeq 2.Runde", 
                       "In-House 2.Runde", 
                       "Twist"))%>% 
  mutate(libary = gsub(' 2.Runde', "",libary),
         libary = gsub('-', "",libary),
         seq_sample_V1 = gsub('_','-',seq_sample_V1))

protocol_V1 =  melt(setDT(protocol_V1), 
       id.vars = c("Sample No."), 
       variable.name = "libary", 
       value.name = "seq_sample_V1") %>% 
  mutate(libary = gsub(' 2.Runde', "",libary),
         libary = gsub('-', "",libary),
         seq_sample_V1 = gsub('_','-',seq_sample_V1))


protocol_V2 = read_excel("V2_SampleNumbers.csv") 
protocol_V2 = melt(setDT(protocol_V2), 
       id.vars = c("Sample No.", "Subtype"), 
       variable.name = "libary", 
       value.name = "seq_sample_V2") %>% 
  mutate(libary = gsub(' 2.Runde', "",libary),
         libary = gsub('-', "",libary),
         seq_sample_V2 = gsub('_','-',seq_sample_V2),
         Subtype = gsub('A1|A6','A',Subtype))
       


protocols = left_join(protocol_V2,protocol_V1)

protocols_matching = left_join(protocol_V2,protocol_V1_for_matching)
protocols_matching$seq_sample_V1[protocols_matching$seq_sample_V1 == 'folgt'] <- NA
protocols_matching$seq_sample_V2[protocols_matching$seq_sample_V2 == 'folgt'] <- NA
protocols_matching = protocols_matching %>% drop_na()


write.csv(protocols, "protocols.csv", row.names = FALSE)
write.csv(protocols_matching, "protocols_matching.csv", row.names = FALSE)


protocols_long = melt(setDT(protocols), 
     id.vars = c("Sample No.","Subtype","libary"), 
     variable.name = "protocol", 
     value.name = "seq_sample")


cov_dt = cov_files[str_which(cov_files,"results_optimized")] %>%
  map(~fread(.)) %>% 
  bind_rows() %>% 
  mutate(sample = gsub("_","-",sample))


dt = files[str_which(files,"results_optimized")] %>%
  map(~fread(.)) %>%
  map(~mutate(.,
              num_seqs = as.numeric(gsub(",", "", num_seqs)),
              sum_len = as.numeric(gsub(",", "", sum_len)),
              sum_n = as.numeric(gsub(",", "", sum_n)))) %>% 
  bind_rows() %>%
  mutate(
    library = str_extract(file, "Agilent|InHouse|Twist|AmpliSeq"),
    type = gsub(".fastq.gz|.fasta",
                "",
                basename(file)),
    N_per_seq = sum_n/num_seqs,
    sample = gsub("_","-",
                  str_extract(file, "USB-VIR-NGS(-\\d+)+")),
    gaps_per_seq = sum_gap/num_seqs
  )


dt_out = dt %>% 
  filter(str_detect(type, "trimmed$")) %>% 
  select(-c(file,format)) %>% 
  left_join(.,cov_dt)


dt_out_final = merge(protocols_long,dt_out,all.x = TRUE,
      by.x = "seq_sample", by.y = "sample") %>% 
  mutate(protocol.x = gsub('seq_sample_', '', protocol.x))

write.csv(dt_out_final %>% arrange(protocol.x,`Sample No.`),
          "samgle_qc.csv", row.names = FALSE)
