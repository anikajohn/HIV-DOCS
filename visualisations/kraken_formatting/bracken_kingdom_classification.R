library(ggplot2)
library(data.table) # nolint
library(purrr)
library(dplyr)
library(RColorBrewer)
library(stringr)

setwd("/Users/anjohn/Desktop/euler/HIV/GitHub/visualisations/kraken_formatting/")
options(warn=-1)

# subtype = "A"
# protocol = "V1"
# input_dir = "../../../results_kranken2/"
# t = paste0(input_dir,"results_pre_optimized_", subtype)
# match_file = "protocols_matching_new.csv"
# # target = list(
# #   paste0(input_dir,"results_optimized_", subtype)
# # )


#' Kingdom Type Overview
#'
#' @param subtype Character string. HIV subtype identifier (e.g., "A", "B", "C", "F1", "G", "CRF01_AE", "CRF02_AG", "CRF31_BC")
#' @param new_protocol List of logical values. Specifies which protocols to process. TRUE for V2 protocol, FALSE for V1 protocol. Default: list(TRUE, FALSE)
#' @param input_dir Character string. Path to the directory containing the results folders. Default: "../../"
#' @param match_file Logical or character string. Either FALSE (no matching filter) or path to a CSV file containing matching samples. Default: FALSE
#' @param sample_file_dir Character string. Path to the directory containing sample number CSV files (e.g., "V1_SampleNumbers.csv", "V2_SampleNumbers.csv"). Default: "./"
#' @param output_dir Character string. Path to the directory where output plots and data will be saved. Default: "./"
#'
#' @return NULL (invisibly). Generates and saves kingdom-level taxonomic classification plots (Eukaryota, Bacteria, Archaea, Viruses, HIV) and CSV files to the specified output directory
#' @export
#'
#' @examples
kingdom_type_overview <-  function(subtype,
                                   new_protocol = list(TRUE, FALSE),
                                   input_dir = "../../",
                                   match_file = FALSE,
                                   sample_file_dir = "./",
                                   output_dir = "./"
                                   ) {

  target = list(
    # paste0(input_dir,"results_optimized_", subtype),
    paste0(input_dir,"results_pre_optimized_", subtype)
  )
  
  for (p in new_protocol) {
    
    protocol <- if (p) "V2" else "V1"
    
    for (t in target) {
      
      
      print(paste0("Generating kingdom overview for ",
                   protocol,
                   " ",
                   t))
      
      
      if (grepl('results_optimized',t)){
        
        out_dir = paste0(output_dir,
                        "plot_scripts_",
                         subtype,
                         "/Kingdom_hits_overview/multi_ref/",
                         protocol,
                         "/")
      }else{
        
        out_dir = paste0(output_dir,
                        "plot_scripts_",
                         subtype,
                         "/Kingdom_hits_overview/single_ref/",
                         protocol,
                         "/")
        
      }
      
      sample_file = paste0(sample_file_dir, protocol,"_SampleNumbers.csv")
      
      
      files = list.files(t, 
                         pattern = "bracken_domain_report.txt",
                         full.names = TRUE,
                         recursive = TRUE)
      
      if(match_file == FALSE){
        
        files = files[grepl(protocol, files)]
        
      }else{
        
        matches = read.csv(match_file)
        matches = c(matches$seq_sample_V1,matches$seq_sample_V2)
        
        files = files[sapply(files, 
                             function(x) any(sapply(matches, 
                                                    function(y) grepl(y, x))))]
        
        files = files[grepl(protocol, files)]
        
        
      }
      
      # Check if bracken_domain_report.txt files exist and remove non-existent ones
      files_fixed <- vapply(files, function(f) {
        t <- Sys.readlink(f)
        prefix <- "/cluster/work/bewi/members/anjohn/projects/HIV"
        if (!is.na(t) && nzchar(t) && grepl(prefix, t, fixed = TRUE)) {
          rel <- sub(prefix, "../../..", t, fixed = TRUE)
          if (file.exists(rel)) return(rel)
          if (file.exists(t)) return(t)
          return(f)
        }
        f
      }, FUN.VALUE = character(1))

      existing_files = files_fixed[file.exists(files_fixed)]
      missing_files = files_fixed[!file.exists(files_fixed)]
      
      # Also check for corresponding bracken_species_report.txt files
      species_files = str_replace(existing_files, "bracken_domain_report.txt", "bracken_species_report.txt")
      species_exist = file.exists(species_files)
      
      # Keep only files where both domain and species reports exist
      both_exist = existing_files[species_exist]
      missing_species = existing_files[!species_exist]
      
      # Combine all missing files (domain + species)
      all_missing_files = c(missing_files, missing_species)
      
      if(length(all_missing_files) > 0 && match_file != FALSE) {
        # Extract sample numbers from missing files
        missing_samples = sapply(all_missing_files, function(x) str_extract(x, "USB-VIR-NGS(-\\d+)+"))
        missing_samples = missing_samples[!is.na(missing_samples)]
        
        if(length(missing_samples) > 0) {
          # Read matches again to modify it
          matches_df = read.csv(match_file)
          
          # Remove rows where either V1 or V2 sample matches any missing sample
          matches_df = matches_df[!matches_df$seq_sample_V1 %in% missing_samples & 
                                 !matches_df$seq_sample_V2 %in% missing_samples, ]
          
          # Update matches vector
          matches = c(matches_df$seq_sample_V1, matches_df$seq_sample_V2)
        }
      }
      
      # Use only files where both domain and species reports exist
      files = both_exist
      
      
      dt_numbers = setDT(read.csv(sample_file,na.strings=c("","NA"))) %>% 
        select(-c('Subtype','NGS.Protokoll')) %>% 
        melt(id.vars = c("Sample.No."))%>% 
        mutate(value = gsub("_", "-",value))
      
      dt = files %>%
        map(~{
          filename <- .x 
          domain_data <- fread(filename,
                               col.names = 
                                 c("perc_reads",
                                   "numb_reads",
                                   "numb_direct_assignment",
                                   "rank_code",
                                   "taxid",
                                   "name")) %>%
            mutate(
              sample = str_extract(filename, "USB-VIR-NGS(-\\d+)+"),
              library = str_extract(filename, "(?<=/)\\w+(?=/V\\d)")
            ) %>% 
            filter(name %in% c("Eukaryota","Bacteria", 
                                  "Archaea", "Viruses",
                                  "other sequences",
                                  "unclassified")) 
          
          species_file <- str_replace(filename,
                                      "bracken_domain_report.txt",
                                      "bracken_species_report.txt")
          
          kraken_file <- str_replace(filename,
                                      "bracken_domain_report.txt",
                                      "report.txt")

          

          species_data <- fread(species_file,
                                col.names =
                                  c("perc_reads",
                                    "numb_reads",
                                    "numb_direct_assignment",
                                    "rank_code",
                                    "taxid",
                                    "name"))%>%
            mutate(
              sample = str_extract(filename, "USB-VIR-NGS(-\\d+)+"),
              library = str_extract(filename, "(?<=/)\\w+(?=/V\\d)")
            ) 


          hiv_data <- species_data %>%
            filter(grepl("Human immunodeficiency virus|Lentivirus",
                         name, ignore.case = TRUE)) %>% 
            filter(rank_code == "S") %>% 
            mutate(name="HIV")

          if(nrow(hiv_data) > 0) {
            domain_data <- domain_data %>%
              mutate(
                numb_reads = case_when(
                  name == "Viruses" ~ numb_reads - hiv_data$numb_reads[1],
                  TRUE ~ numb_reads
                ),
                perc_reads = case_when(
                  name == "Viruses" ~ perc_reads - hiv_data$perc_reads[1],
                  TRUE ~ perc_reads
                ))
          }
          
          # Ensure hiv_data exists for rbind (create empty row if needed)
          if(nrow(hiv_data) == 0) {
            hiv_data <- data.frame(
              perc_reads = numeric(0),
              numb_reads = numeric(0),
              numb_direct_assignment = numeric(0),
              rank_code = character(0),
              taxid = numeric(0),
              name = character(0),
              sample = character(0),
              library = character(0)
            )
          }
          
          unclassified_data <- fread(kraken_file,
                                col.names =
                                  c("perc_reads",
                                    "numb_reads",
                                    "numb_direct_assignment",
                                    "rank_code",
                                    "taxid",
                                    "name"))%>%
            mutate(
              sample = str_extract(filename, "USB-VIR-NGS(-\\d+)+"),
              library = str_extract(filename, "(?<=/)\\w+(?=/V\\d)")
            ) %>% filter(rank_code == "U") 
  

            domain_data <- rbind(unclassified_data,domain_data, hiv_data)
        }) %>% 
        bind_rows() %>% 
        merge(.,
              dt_numbers,
              by.x = "sample",
              by.y = "value",
              allow.cartesian = TRUE) %>% 
        mutate(
          label = case_when(
            name == "Viruses" ~ "none HIV-1 Viruses",
            TRUE ~ name
          ))
      
      dt_read_stats = files %>%
        map(~{
          filename <- .x 
          read_summary_file <- str_replace(filename,
                                          "bracken_domain_report.txt",
                                            "../read_summary_stats.csv")

          read_stats <- fread(read_summary_file, sep = ";",
                              select = c("UnAlignedReads", "sample", "library")) %>%
                              bind_rows() %>% 
                              merge(.,
              dt_numbers,
              by.x = "sample",
              by.y = "value",
              allow.cartesian = TRUE)}) %>% bind_rows()
      
      dt_uncertainty_offset = dt %>%
        merge(.,
              dt_read_stats ,
              by = c("sample", "library","Sample.No."),
              all.x = TRUE) %>%
              group_by(sample,library,Sample.No.,UnAlignedReads) %>%
              summarise(total_reads = sum(numb_reads))%>%
              mutate(bracken_uncertainty = abs(UnAlignedReads - total_reads)) 

      dt_uncertainty_offset[c("sample", "library","Sample.No.","bracken_uncertainty")] -> dt_uncertainty_offset_final

      dt = rbind(
        dt,
        dt_uncertainty_offset_final %>%
          mutate(
            perc_reads = NA,
            numb_reads = bracken_uncertainty,
            numb_direct_assignment = NA,
            rank_code = NA,
            taxid = NA,
            name = "bracken_uncertainty",
            label = "bracken_uncertainty",
            variable = as.factor(library),

          ) %>%
          select(
            perc_reads,
            numb_reads,
            numb_direct_assignment,
            rank_code,
            taxid,
            name,
            sample,
            library,
            Sample.No.,
            label,
            variable
          )
      )


      ###SUMMARISING DATA BY SAMPLE & LIBRARY ######


      dt_kingdom_sample = dt %>% 
        group_by(library,Sample.No.,label) %>%
        summarise(kingdom_reads = sum(numb_reads)) %>%
        ungroup() %>% 
        group_by(library) %>%
        mutate(
          total_reads = sum(kingdom_reads),
          perc = (kingdom_reads/total_reads)*100)
      
      
      
      dt_kingdom_lib = dt %>% 
        group_by(library,label) %>%
        summarise(kingdom_reads = sum(numb_reads)) %>%
        ungroup() %>% 
        group_by(library) %>%
        mutate(
          total_reads = sum(kingdom_reads),
          perc = (kingdom_reads/total_reads)*100) %>%
        ungroup()
      
      
      dt_kingdom_seq_sample = dt 

      
      
      
      ##### PLOTTING ######
      
      
      colors = c("HIV" = "#E31A1C",
                 "TTV" = "#f09596",
                 "Bacteria" = "#33A02C",
                 "Eukaryota" = "#6A3D9A",
                 "Archaea" = "#B2DF8A",
                 "HCV" = "#f09596",
                 "none HIV-1 Viruses" = "#950606",
                 'unclassified' = "#ABABAB",
                 'bracken_uncertainty' = "yellow",
                 'other entries' = "yellow",
                 "unclassified bacterial viruses" = "#CECECE",
                 "unclassified satellites"= "#CECECE",
                 "other sequences"= "#CECECE",
                 "environmental samples"= "#CECECE"
      )
      
      kingdom_bySeqSamp = dt_kingdom_seq_sample %>%
        ggplot(aes(x=as.factor(sample), y=numb_reads , fill=label))+
        geom_bar(stat="identity") +
        scale_fill_manual(values=colors)+
        scale_y_continuous(labels = scales::scientific)+
        facet_wrap(vars(library),scales = "free") +
        ylab("Number of Reads")+
        theme(plot.title = element_text(size=14),
              legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.title.x = element_blank(),
              panel.spacing = unit(1, "lines"),
              plot.margin = margin(l = 10, r = 10, t = 10))

          
      kingdom_bySeqSamp_realtive = dt_kingdom_seq_sample %>%
        ggplot(aes(x=as.factor(sample), y=numb_reads , fill=label))+
        geom_bar(position="fill",stat="identity") +
        # geom_text(data= dt_kingdom_seq_sample ,
        #           aes(label = sprintf("%s",
        #                               format(numb_reads,
        #                                      big.mark="'"))),
        #           position = position_fill(vjust = 0.5),
        #           color="white", size=3)+
        scale_fill_manual(values=colors)+
        scale_y_continuous(labels = scales::scientific)+
        facet_wrap(vars(library),scales = "free") +
        ylab("Number of Reads")+
        theme(plot.title = element_text(size=14),
              legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.title.x = element_blank(),
              panel.spacing = unit(1, "lines"),
              plot.margin = margin(l = 10, r = 10, t = 10))
      
     
      
      kingdom_bySamp = dt_kingdom_sample %>%
        # filter(perc >= 5) %>%
        ggplot(aes(x=as.factor(Sample.No.), y=kingdom_reads , fill=label))+
        geom_bar(stat="identity") +
        # geom_text(data= dt_kingdom_sample, 
        #             # %>% filter(perc >= 5),
        #           aes(label = sprintf("%s \n (%s)",
        #                               round(perc,2),
        #                               format(kingdom_reads,big.mark="'"))),
        #           position = position_stack(vjust = 0.5),
        #           color="white", size=3)+
        scale_fill_manual(values=colors)+
        scale_y_continuous(labels = scales::scientific)+
        facet_wrap(vars(library),scales = "free") +
        ylab("Number of Reads")+
        # ggtitle("Hit distribution of unmapped reads")+
        theme(plot.title = element_text(size=14),
              legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.title.x = element_blank(),
              panel.spacing = unit(1, "lines"),
              plot.margin = margin(l = 10, r = 10, t = 10))
      
     
      kingdom_bySamp_realtive = dt_kingdom_sample %>%
        # filter(perc >= 5) %>%
        ggplot(aes(x=as.factor(Sample.No.), y=kingdom_reads , fill=label))+
        geom_bar(position="fill",stat="identity") +
        # geom_text(data= dt_kingdom_sample,  
        #             # %>% filter(perc >= 5),
        #           aes(label = sprintf("%s \n (%s)",
        #                               round(perc,2),
        #                               format(kingdom_reads,big.mark="'"))),
        #           position = position_fill(vjust = 0.5),
        #           color="white", size=3)+
        scale_fill_manual(values=colors)+
        facet_wrap(vars(library),scales = "free") +
        ylab("Proportion of Reads")+
        # ggtitle("Hit distribution of unmapped reads")+
        theme(plot.title = element_text(size=14),
              legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.text.y = element_blank(),
              axis.ticks.y = element_blank(),
              axis.title.x = element_blank(),
              axis.title.y = element_blank(),
              panel.spacing = unit(1, "lines"),
              plot.margin = margin(l = 10, r = 10, t = 10))
    
      
      kingdom_byLib_realtive = dt_kingdom_lib %>%
        # filter(perc >= 5) %>%
        ggplot(aes(x=as.factor(library), y=kingdom_reads , fill=label))+
        geom_bar(stat="identity",position="fill") +
        geom_text(data= dt_kingdom_lib %>% filter(perc >= 20),
                  aes(label = sprintf("%s \n (%s)",
                                      round(perc,2),
                                      format(kingdom_reads,big.mark="'"))),
                  position = position_fill(vjust = 0.5),
                  color="white", size=3)+
        scale_fill_manual(values=colors)+
        ylab("Number of Reads")+
        # ggtitle("Hit distribution of unmapped reads")+
        theme(plot.title = element_text(size=14),
              legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.text.y = element_blank(),
              axis.ticks.y = element_blank(),
              axis.title.x = element_blank(),
              axis.title.y = element_blank(),
              panel.spacing = unit(1, "lines"),
              plot.margin = margin(l = 10, r = 10, t = 10))
    
      
      kingdom_byLib = dt_kingdom_lib %>%
        # filter(perc >= 5) %>%
        ggplot(aes(x=as.factor(library), y=kingdom_reads , fill=label))+
        geom_bar(stat="identity") +
        geom_text(data= dt_kingdom_lib %>% filter(perc >= 20),
                  aes(label = sprintf("%s \n (%s)",
                                      round(perc,2),
                                      format(kingdom_reads,big.mark="'"))),
                  position = position_stack(vjust = 0.5),
                  color="white", size=3)+
        scale_fill_manual(values=colors)+
        scale_y_continuous(labels = scales::scientific)+
        ylab("Number of Reads")+
        # ggtitle("Hit distribution of unmapped reads")+
        theme(plot.title = element_text(size=14),
              legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.title.x = element_blank(),
              panel.spacing = unit(1, "lines"),
              plot.margin = margin(l = 10, r = 10, t = 10))
      
     

      
      if (!dir.exists(out_dir)) {
        dir.create(out_dir, recursive = TRUE)
      }
      
      ggsave(paste0(out_dir,"kingdom_bySeqSamp.png"),
             kingdom_bySeqSamp,
             width=8,
             height=4,
             dpi=300)
      
      ggsave(paste0(out_dir,"kingdom_bySeqSamp_realtive.png"),
             kingdom_bySeqSamp_realtive,
             width=8,
             height=4,
             dpi=300)
      
      ggsave(paste0(out_dir,"kingdom_bySamp.png"),
             kingdom_bySamp,
             width=8,
             height=4,
             dpi=300)
      
      ggsave(paste0(out_dir,"kingdom_bySamp_realtive.png"),
             kingdom_bySamp_realtive,
             width=8,
             height=4,
             dpi=300)
      
      ggsave(paste0(out_dir,"kingdom_byLib_realtive.png"),
             kingdom_byLib_realtive,
             width=8,
             height=4,
             dpi=300)
      
      ggsave(paste0(out_dir,"kingdom_byLib.png"),
             kingdom_byLib,
             width=8,
             height=4,
             dpi=300)
      
      print(paste0(out_dir,"kingdom_byLib.png"))
      
      # Save data tables used to generate plots
      write.csv(dt_kingdom_seq_sample,
                paste0(out_dir,"data_kingdom_bySeqSamp.csv"),
                row.names = FALSE)
      
      write.csv(dt_kingdom_sample,
                paste0(out_dir,"data_kingdom_bySamp.csv"),
                row.names = FALSE)
      
      write.csv(dt_kingdom_lib,
                paste0(out_dir,"data_kingdom_byLib.csv"),
                row.names = FALSE)
      
      print(paste0("Data tables saved in ",out_dir))
      
    }
  }
}




subtypesComplete <- c(
  "A",
  "B",
  # "C",
  # "F1",
  # "D",
  # "G",
  "CRF01_AE",
  "CRF02_AG",
  # "CRF31_BC"
  "G_D_F1_C_CRF31"
  )



lapply(subtypesComplete , 
       kingdom_type_overview,
       new_protocol = list(TRUE,FALSE),
       input_dir = "../../../results_kranken2/",
       match_file = "final_datasets/V1_vs_V2/protocols_matching_G_D_F1_C_CRF31.csv",
       sample_file_dir = "final_datasets/V1_vs_V2/",
       output_dir = "final_datasets/V1_vs_V2/")




# kingdom_type_overview(subtype = "A",
#                       new_protocol = FALSE,
#                       input_dir = "../../../results_kranken2/",
#                       match_file = "protocols_matching_new.csv",
#                       output_dir = "matching_samples_brackenTest/")
# 
# 



####TESTING######


subtype = "A"
protocol = "V2"
input_dir = "../../../results_kranken2/"
t = paste0(input_dir,"results_pre_optimized_", subtype)
new_protocol = FALSE
target = list(
  paste0(input_dir,"results_pre_optimized_", subtype)
)
input_dir = "../../../results_kranken2/",
match_file = "final_datasets/V1_vs_V2/protocols_matching_G_D_F1_C_CRF31.csv",
sample_file_dir = "final_datasets/V1_vs_V2/",
output_dir = "final_datasets/V1_vs_V2/"


for (p in new_protocol) {
    
    protocol <- if (p) "V2" else "V1"
    
    for (t in target) {
      
      
      print(paste0("Generating kingdom overview for ",
                   protocol,
                   t))
      
      
      if (grepl('results_pre_optimized',t)){
        
        out_dir = paste0(output_dir,
                        "plot_scripts_",
                         subtype,
                         "/Kingdom_hits_overview/multi_ref/",
                         protocol,
                         "/")
      }else{
        
        out_dir = paste0(output_dir,
                        "plot_scripts_",
                         subtype,
                         "/Kingdom_hits_overview/single_ref/",
                         protocol,
                         "/")
        
      }
      
      sample_file = paste0(sample_file_dir, protocol,"_SampleNumbers.csv")
      
      
      files = list.files(t, 
                         pattern = "bracken_domain_report.txt",
                         full.names = TRUE,
                         recursive = TRUE)
      
      if(match_file == FALSE){
        
        files = files[grepl(protocol, files)]
        
      }else{
        
        matches = read.csv(match_file)
        matches = c(matches$seq_sample_V1,matches$seq_sample_V2)
        
        files = files[sapply(files, 
                             function(x) any(sapply(matches, 
                                                    function(y) grepl(y, x))))]
        
        files = files[grepl(protocol, files)]
        
        
      }
      
      # Check if bracken_domain_report.txt files exist and remove non-existent ones
      files_fixed <- vapply(files, function(f) {
        t <- Sys.readlink(f)
        prefix <- "/cluster/work/bewi/members/anjohn/projects/HIV"
        if (!is.na(t) && nzchar(t) && grepl(prefix, t, fixed = TRUE)) {
          rel <- sub(prefix, "../../..", t, fixed = TRUE)
          if (file.exists(rel)) return(rel)
          if (file.exists(t)) return(t)
          return(f)
        }
        f
      }, FUN.VALUE = character(1))

      existing_files = files_fixed[file.exists(files_fixed)]
      missing_files = files_fixed[!file.exists(files_fixed)]
      
      # Also check for corresponding bracken_species_report.txt files
      species_files = str_replace(existing_files, "bracken_domain_report.txt", "bracken_species_report.txt")
      species_exist = file.exists(species_files)
      
      # Keep only files where both domain and species reports exist
      both_exist = existing_files[species_exist]
      missing_species = existing_files[!species_exist]
      
      # Combine all missing files (domain + species)
      all_missing_files = c(missing_files, missing_species)
      
      if(length(all_missing_files) > 0 && match_file != FALSE) {
        # Extract sample numbers from missing files
        missing_samples = sapply(all_missing_files, function(x) str_extract(x, "USB-VIR-NGS(-\\d+)+"))
        missing_samples = missing_samples[!is.na(missing_samples)]
        
        if(length(missing_samples) > 0) {
          # Read matches again to modify it
          matches_df = read.csv(match_file)
          
          # Remove rows where either V1 or V2 sample matches any missing sample
          matches_df = matches_df[!matches_df$seq_sample_V1 %in% missing_samples & 
                                 !matches_df$seq_sample_V2 %in% missing_samples, ]
          
          # Update matches vector
          matches = c(matches_df$seq_sample_V1, matches_df$seq_sample_V2)
        }
      }
      
      # Use only files where both domain and species reports exist
      files = both_exist
      
      
      dt_numbers = setDT(read.csv(sample_file,na.strings=c("","NA"))) %>% 
        select(-c('Subtype','NGS.Protokoll')) %>% 
        melt(id.vars = c("Sample.No."))%>% 
        mutate(value = gsub("_", "-",value))
      
      dt = files %>%
        map(~{
          filename <- .x 
          domain_data <- fread(filename,
                               col.names = 
                                 c("perc_reads",
                                   "numb_reads",
                                   "numb_direct_assignment",
                                   "rank_code",
                                   "taxid",
                                   "name")) %>%
            mutate(
              sample = str_extract(filename, "USB-VIR-NGS(-\\d+)+"),
              library = str_extract(filename, "(?<=/)\\w+(?=/V\\d)")
            ) %>% 
            filter(name %in% c("Eukaryota","Bacteria", 
                                  "Archaea", "Viruses",
                                  "other sequences",
                                  "unclassified")) 
          
          species_file <- str_replace(filename,
                                      "bracken_domain_report.txt",
                                      "bracken_species_report.txt")
          
          kraken_file <- str_replace(filename,
                                      "bracken_domain_report.txt",
                                      "report.txt")

          

          species_data <- fread(species_file,
                                col.names =
                                  c("perc_reads",
                                    "numb_reads",
                                    "numb_direct_assignment",
                                    "rank_code",
                                    "taxid",
                                    "name"))%>%
            mutate(
              sample = str_extract(filename, "USB-VIR-NGS(-\\d+)+"),
              library = str_extract(filename, "(?<=/)\\w+(?=/V\\d)")
            )

          hiv_data <- species_data %>%
            filter(grepl("Human immunodeficiency virus|Lentivirus",
                         name, ignore.case = TRUE)) %>% 
            filter(rank_code == "S") %>% 
            mutate(name="HIV")

          if(nrow(hiv_data) > 0) {
            domain_data <- domain_data %>%
              mutate(
                numb_reads = case_when(
                  name == "Viruses" ~ numb_reads - hiv_data$numb_reads[1],
                  TRUE ~ numb_reads
                ),
                perc_reads = case_when(
                  name == "Viruses" ~ perc_reads - hiv_data$perc_reads[1],
                  TRUE ~ perc_reads
                ))
          }
          
          # Ensure hiv_data exists for rbind (create empty row if needed)
          if(nrow(hiv_data) == 0) {
            hiv_data <- data.frame(
              perc_reads = numeric(0),
              numb_reads = numeric(0),
              numb_direct_assignment = numeric(0),
              rank_code = character(0),
              taxid = numeric(0),
              name = character(0),
              sample = character(0),
              library = character(0)
            )
          }
          
          unclassified_data <- fread(kraken_file,
                                col.names =
                                  c("perc_reads",
                                    "numb_reads",
                                    "numb_direct_assignment",
                                    "rank_code",
                                    "taxid",
                                    "name"))%>%
            mutate(
              sample = str_extract(filename, "USB-VIR-NGS(-\\d+)+"),
              library = str_extract(filename, "(?<=/)\\w+(?=/V\\d)")
            ) %>% filter(rank_code == "U") 
  

            domain_data <- rbind(unclassified_data,domain_data, hiv_data)
        }) %>% 
        bind_rows() %>% 
        merge(.,
              dt_numbers,
              by.x = "sample",
              by.y = "value",
              allow.cartesian = TRUE) %>% 
        mutate(
          label = case_when(
            name == "Viruses" ~ "none HIV-1 Viruses",
            TRUE ~ name
          ))
      
      dt_read_stats = files %>%
        map(~{
          filename <- .x 
          read_summary_file <- str_replace(filename,
                                          "bracken_domain_report.txt",
                                            "../read_summary_stats.csv")

          read_stats <- fread(read_summary_file, sep = ";",
                              select = c("UnAlignedReads", "sample", "library")) %>%
                              bind_rows() %>% 
                              merge(.,
              dt_numbers,
              by.x = "sample",
              by.y = "value",
              allow.cartesian = TRUE)}) %>% bind_rows()
      
      dt_uncertainty_offset = dt %>%
        merge(.,
              dt_read_stats ,
              by = c("sample", "library","Sample.No."),
              all.x = TRUE) %>%
              group_by(sample,library,Sample.No.,UnAlignedReads) %>%
              summarise(numb_reads = sum(numb_reads))
              mutate(bracken_uncertainty = abs(UnAlignedReads - total_reads)) 

      dt_uncertainty_offset[c("sample", "library","Sample.No.","bracken_uncertainty")] -> dt_uncertainty_offset_final

      dt = rbind(
        dt,
        dt_uncertainty_offset_final %>%
          mutate(
            perc_reads = NA,
            numb_reads = bracken_uncertainty,
            numb_direct_assignment = NA,
            rank_code = NA,
            taxid = NA,
            name = "bracken_uncertainty",
            label = "bracken_uncertainty",
            variable = as.factor(library),

          ) %>%
          select(
            perc_reads,
            numb_reads,
            numb_direct_assignment,
            rank_code,
            taxid,
            name,
            sample,
            library,
            Sample.No.,
            label,
            variable
          )
      )
      ###ULATONS HER######


      dt_kingdom_sample = dt %>% 
        group_by(library,Sample.No.,label) %>%
        summarise(kingdom_reads = sum(numb_reads)) %>%
        ungroup() %>% 
        group_by(library) %>%
        mutate(
          total_reads = sum(kingdom_reads),
          perc = (kingdom_reads/total_reads)*100)
      
      
      
      dt_kingdom_lib = dt %>% 
        group_by(library,label) %>%
        summarise(kingdom_reads = sum(numb_reads)) %>%
        ungroup() %>% 
        group_by(library) %>%
        mutate(
          total_reads = sum(kingdom_reads),
          perc = (kingdom_reads/total_reads)*100) %>%
        ungroup()
      
      
      dt_kingdom_seq_sample = dt 

      
      
      
      ##### PLOTTING ######
      
      
      colors = c("HIV" = "#E31A1C",
                 "TTV" = "#f09596",
                 "Bacteria" = "#33A02C",
                 "Eukaryota" = "#6A3D9A",
                 "Archaea" = "#B2DF8A",
                 "HCV" = "#f09596",
                 "none HIV-1 Viruses" = "#950606",
                 'unclassified' = "#ABABAB",
                 'bracken_uncertainty' = "yellow",
                 'other entries' = "yellow",
                 "unclassified bacterial viruses" = "#CECECE",
                 "unclassified satellites"= "#CECECE",
                 "other sequences"= "#CECECE",
                 "environmental samples"= "#CECECE"
      )
      
      kingdom_bySeqSamp = dt_kingdom_seq_sample %>%
        ggplot(aes(x=as.factor(sample), y=numb_reads , fill=label))+
        geom_bar(stat="identity") +
        scale_fill_manual(values=colors)+
        scale_y_continuous(labels = scales::scientific)+
        facet_wrap(vars(library),scales = "free") +
        ylab("Number of Reads")+
        theme(plot.title = element_text(size=14),
              legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.title.x = element_blank(),
              panel.spacing = unit(1, "lines"),
              plot.margin = margin(l = 10, r = 10, t = 10))

          
      kingdom_bySeqSamp_realtive = dt_kingdom_seq_sample %>%
        ggplot(aes(x=as.factor(sample), y=numb_reads , fill=label))+
        geom_bar(position="fill",stat="identity") +
        # geom_text(data= dt_kingdom_seq_sample ,
        #           aes(label = sprintf("%s",
        #                               format(numb_reads,
        #                                      big.mark="'"))),
        #           position = position_fill(vjust = 0.5),
        #           color="white", size=3)+
        scale_fill_manual(values=colors)+
        scale_y_continuous(labels = scales::scientific)+
        facet_wrap(vars(library),scales = "free") +
        ylab("Number of Reads")+
        theme(plot.title = element_text(size=14),
              legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.title.x = element_blank(),
              panel.spacing = unit(1, "lines"),
              plot.margin = margin(l = 10, r = 10, t = 10))
      
     
      
      kingdom_bySamp = dt_kingdom_sample %>%
        # filter(perc >= 5) %>%
        ggplot(aes(x=as.factor(Sample.No.), y=kingdom_reads , fill=label))+
        geom_bar(stat="identity") +
        # geom_text(data= dt_kingdom_sample, 
        #             # %>% filter(perc >= 5),
        #           aes(label = sprintf("%s \n (%s)",
        #                               round(perc,2),
        #                               format(kingdom_reads,big.mark="'"))),
        #           position = position_stack(vjust = 0.5),
        #           color="white", size=3)+
        scale_fill_manual(values=colors)+
        scale_y_continuous(labels = scales::scientific)+
        facet_wrap(vars(library),scales = "free") +
        ylab("Number of Reads")+
        # ggtitle("Hit distribution of unmapped reads")+
        theme(plot.title = element_text(size=14),
              legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.title.x = element_blank(),
              panel.spacing = unit(1, "lines"),
              plot.margin = margin(l = 10, r = 10, t = 10))
      
     
      kingdom_bySamp_realtive = dt_kingdom_sample %>%
        # filter(perc >= 5) %>%
        ggplot(aes(x=as.factor(Sample.No.), y=kingdom_reads , fill=label))+
        geom_bar(position="fill",stat="identity") +
        # geom_text(data= dt_kingdom_sample,  
        #             # %>% filter(perc >= 5),
        #           aes(label = sprintf("%s \n (%s)",
        #                               round(perc,2),
        #                               format(kingdom_reads,big.mark="'"))),
        #           position = position_fill(vjust = 0.5),
        #           color="white", size=3)+
        scale_fill_manual(values=colors)+
        facet_wrap(vars(library),scales = "free") +
        ylab("Proportion of Reads")+
        # ggtitle("Hit distribution of unmapped reads")+
        theme(plot.title = element_text(size=14),
              legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.text.y = element_blank(),
              axis.ticks.y = element_blank(),
              axis.title.x = element_blank(),
              axis.title.y = element_blank(),
              panel.spacing = unit(1, "lines"),
              plot.margin = margin(l = 10, r = 10, t = 10))
    
      
      kingdom_byLib_realtive = dt_kingdom_lib %>%
        # filter(perc >= 5) %>%
        ggplot(aes(x=as.factor(library), y=kingdom_reads , fill=label))+
        geom_bar(stat="identity",position="fill") +
        geom_text(data= dt_kingdom_lib %>% filter(perc >= 20),
                  aes(label = sprintf("%s \n (%s)",
                                      round(perc,2),
                                      format(kingdom_reads,big.mark="'"))),
                  position = position_fill(vjust = 0.5),
                  color="white", size=3)+
        scale_fill_manual(values=colors)+
        ylab("Number of Reads")+
        # ggtitle("Hit distribution of unmapped reads")+
        theme(plot.title = element_text(size=14),
              legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.text.y = element_blank(),
              axis.ticks.y = element_blank(),
              axis.title.x = element_blank(),
              axis.title.y = element_blank(),
              panel.spacing = unit(1, "lines"),
              plot.margin = margin(l = 10, r = 10, t = 10))
    
      
      kingdom_byLib = dt_kingdom_lib %>%
        # filter(perc >= 5) %>%
        ggplot(aes(x=as.factor(library), y=kingdom_reads , fill=label))+
        geom_bar(stat="identity") +
        geom_text(data= dt_kingdom_lib %>% filter(perc >= 20),
                  aes(label = sprintf("%s \n (%s)",
                                      round(perc,2),
                                      format(kingdom_reads,big.mark="'"))),
                  position = position_stack(vjust = 0.5),
                  color="white", size=3)+
        scale_fill_manual(values=colors)+
        scale_y_continuous(labels = scales::scientific)+
        ylab("Number of Reads")+
        # ggtitle("Hit distribution of unmapped reads")+
        theme(plot.title = element_text(size=14),
              legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.title.x = element_blank(),
              panel.spacing = unit(1, "lines"),
              plot.margin = margin(l = 10, r = 10, t = 10))
      
     

      
      if (!dir.exists(out_dir)) {
        dir.create(out_dir, recursive = TRUE)
      }
    }}
      