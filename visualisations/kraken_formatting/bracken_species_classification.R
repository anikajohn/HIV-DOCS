library(ggplot2)
library(data.table)
library(purrr)
library(dplyr)
library(RColorBrewer)
library(stringr)

setwd("/Users/anjohn/Desktop/euler/HIV/GitHub/visualisations/kraken_formatting/")
options(warn=-1)

species_type_overview <-  function(subtype,
                                   new_protocol = list(TRUE, FALSE),
                                   input_dir = "../../",
                                   sample_file_dir = "./",
                                   match_file = FALSE,
                                   output_dir = "./") {
  
  target = list(
    # paste0(input_dir,"results_optimized_", subtype),
    paste0(input_dir,"results_pre_optimized_", subtype)
  )
  
  for (p in new_protocol) {
    
    protocol <- if (p) "V2" else "V1"
    
    for (t in target) {
      
      
      print(paste0("Generating species overview for ",
                   protocol,
                   " ",
                   t))
      
      
      if (grepl('results_optimized',t)){
        
        out_dir = paste0(output_dir,
                        "plot_scripts_",
                         subtype,
                         "/Species_hits_overview/multi_ref/",
                         protocol,
                         "/")
      }else{
        
        out_dir = paste0(output_dir,
                        "plot_scripts_",
                         subtype,
                         "/Species_hits_overview/single_ref/",
                         protocol,
                         "/")
        
      }
      
      sample_file = paste0(sample_file_dir, protocol,"_SampleNumbers.csv")
      
      
      files = list.files(t, 
                         pattern = "bracken_species_report.txt",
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
      
      # Check if bracken_species_report.txt files exist and remove non-existent ones
      existing_files = files_fixed[file.exists(files_fixed)]
      missing_files = files_fixed[!file.exists(files_fixed)]

      # Also check for corresponding bracken_domain_report.txt files
      domain_files = str_replace(existing_files, "bracken_species_report.txt", "bracken_domain_report.txt")
      domain_exist = file.exists(domain_files)
      
      # Keep only files where both species and domain reports exist
      both_exist = existing_files[domain_exist]
      missing_domain = existing_files[!domain_exist]
      
      # Combine all missing files (species + domain)
      all_missing_files = c(missing_files, missing_domain)
      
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
      
      # Use only files where both species and domain reports exist
      files = both_exist
      
      
      dt_numbers = setDT(read.csv(sample_file,na.strings=c("","NA"))) %>% 
        melt(id.vars = c("Sample.No."))%>% 
        mutate(value = gsub("_", "-",value))
      
      dt = files %>%
        map(~{
          filename <- .x 
          data <- fread(filename,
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
            filter(rank_code == "S")
            
          kraken_file <- str_replace(filename,
                                     "bracken_species_report.txt",
                                     "report.txt")
            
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
            
          data <- rbind(unclassified_data, data)
          return(data)
        }) %>%
        bind_rows() %>% 
        merge(.,
              dt_numbers,
              by.x = c('sample'),
              by.y = c('value'),
              allow.cartesian = TRUE) %>%
        mutate(
          label = case_when(
            name == "Human immunodeficiency virus 1" ~ "HIV",
            name == "Torque teno virus" ~ "TTV",
            name == "Hepacivirus hominis" ~ "HCV",
            TRUE ~ name
          ))

      dt_read_stats = files %>%
        map(~{
          filename <- .x 
          read_summary_file <- str_replace(filename,
                                          "bracken_species_report.txt",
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
      
      
      dt_species_sample = dt %>% 
        group_by(library,Sample.No., label) %>%
        summarise(species_reads = sum(numb_reads)) %>%
        ungroup() %>% 
        group_by(library) %>%
        mutate(
          total_reads = sum(species_reads),
          perc = (species_reads/total_reads)*100)
    
      
      dt_species_lib = dt %>% 
        group_by(library,name) %>%
        summarise(species_reads = sum(numb_reads)) %>%
        ungroup() %>% 
        group_by(library) %>%
        mutate(
          total_reads = sum(species_reads),
          perc = (species_reads/total_reads)*100,
          label = case_when(name == "Human immunodeficiency virus 1" ~ "HIV",
                            name == "Torque teno virus" ~ "TTV",
                            name == "Hepacivirus hominis" ~ "HCV",
                            TRUE ~ name)) %>%
        ungroup()
      
      
      ##### PLOTTING ######
      
      
      colors <- c(
        # Special categories
        "ambigious" = "#CECECE",
        "unclassified" = "#ABABAB",
        'bracken_uncertainty' = "yellow",
        
        # Eukaryotes (purple shades)
        "Homo sapiens" = "#8E44AD",
        
        # Viruses (red shades)
        "HCV" = "#FF6B35",
        "Gorganvirus isfahan" = "#C0392B",
        "Lentivirus humimdef1" = "#E31A1C",  # HIV as specified
        "Pegivirus hominis" = "#D35400",
        
        # Bacteria (green shades)
        "Mycobaterium caetti" = "#27AE60",
        "Neisseria gonorrhoeae" = "#2ECC71",
        "Klebsiella michiganensis" = "#1ABC9C",
        "Salmonella enterica" = "#16A085",
        "Bdellovibrio bacteriovorus" = "#58D68D",
        "Alloactinosynnema sp. L-07" = "#52C41A",
        "Cutibacterium granulosum" = "#7FB069",
        "Klebsiella grimontii" = "#45B7D1",
        "Klebsiella pneumoniae" = "#229954",
        "Escherichia coli" = "#28B463",
        "Stenotrophomonas maltophilia" = "#2E8B57",
        "Bacillus cereus" = "#3CB371",
        "Halomonas sp. JS92-SW72" = "#66CDAA"
      )
      
      # Get all unique labels from the data
      all_labels <- unique(c(dt_species_sample$label, dt_species_lib$label))
      
      # Find labels that don't have colors assigned
      missing_labels <- setdiff(all_labels, names(colors))
      
      # Generate distinguishable random colors for missing labels
      if(length(missing_labels) > 0) {
        set.seed(123)  # For reproducibility
        # Use a color palette that generates distinguishable colors
        random_colors <- colorRampPalette(c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", 
                                           "#FF7F00", "#FFFF33", "#A65628", "#F781BF",
                                           "#1B9E77", "#D95F02", "#7570B3", "#E7298A",
                                           "#66A61E", "#E6AB02", "#A6761D", "#666666",
                                           "#8DD3C7", "#BEBADA", "#FB8072", "#80B1D3"))(length(missing_labels))
        
        names(random_colors) <- missing_labels
        colors <- c(colors, random_colors)
      }
      
      # species_bySeqSamp = dt_species_seq_sample %>%
      #   ggplot(aes(x=as.factor(sample), y=numb_reads , fill=label))+
      #   geom_bar(stat="identity") +
      #   geom_text(data= dt_species_seq_sample,
      #             aes(label = sprintf("%s",
      #                                 format(numb_reads,
      #                                        big.mark="'"))),
      #             position = position_stack(vjust = 0.5),
      #             color="white", size=3)+
      #   scale_fill_manual(values=colors)+
      #   scale_y_continuous(labels = scales::scientific)+
      #   facet_wrap(vars(sample),scales = "free") +
      #   ylab("Number of Reads")+
      #   theme(plot.title = element_text(size=14),
      #         legend.title=element_blank(),
      #         legend.text=element_text(size=12),
      #         legend.position = "bottom",
      #         axis.title.x = element_blank(),
      #         panel.spacing = unit(1, "lines"),
      #         plot.margin = margin(l = 10, r = 10, t = 10))
      # 
      # 
      # species_bySeqSamp_realtive = dt_species_seq_sample %>%
      #   ggplot(aes(x=as.factor(sample), y=numb_reads , fill=label))+
      #   geom_bar(position="fill",stat="identity") +
      #   geom_text(data= dt_species_seq_sample ,
      #             aes(label = sprintf("%s",
      #                                 format(numb_reads,
      #                                        big.mark="'"))),
      #             position = position_fill(vjust = 0.5),
      #             color="white", size=3)+
      #   scale_fill_manual(values=colors)+
      #   scale_y_continuous(labels = scales::scientific)+
      #   facet_wrap(vars(sample),scales = "free") +
      #   ylab("Number of Reads")+
      #   theme(plot.title = element_text(size=14),
      #         legend.title=element_blank(),
      #         legend.text=element_text(size=12),
      #         legend.position = "bottom",
      #         axis.title.x = element_blank(),
      #         panel.spacing = unit(1, "lines"),
      #         plot.margin = margin(l = 10, r = 10, t = 10))
      
      
      species_bySamp = dt_species_sample %>%
        filter(perc >= 1) %>%
        ggplot(aes(x=as.factor(Sample.No.), y=species_reads , fill=label))+
        geom_bar(stat="identity") +
        geom_text(data= dt_species_sample %>%
                    filter(perc >= 1),
                  aes(label = sprintf("%s \n (%s)",
                                      round(perc,2),
                                      format(species_reads,big.mark="'"))),
                  position = position_stack(vjust = 0.5),
                  color="white", size=3)+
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
      
      species_bySamp
      
      species_bySamp_realtive = dt_species_sample %>%
        filter(perc >= 1) %>%
        ggplot(aes(x=as.factor(Sample.No.), y=species_reads , fill=label))+
        geom_bar(position="fill",stat="identity") +
        geom_text(data= dt_species_sample %>%
                    filter(perc >= 1),
                  aes(label = sprintf("%s \n (%s)",
                                      round(perc,2),
                                      format(species_reads,big.mark="'"))),
                  position = position_fill(vjust = 0.5),
                  color="white", size=3)+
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
      
      species_bySamp_realtive
      
      
      species_byLib_realtive = dt_species_lib %>%
        filter(perc >= 1) %>%
        ggplot(aes(x=as.factor(library), y=species_reads , fill=label))+
        geom_bar(stat="identity",position="fill") +
        geom_text(data= dt_species_lib%>%
                    filter(perc >= 1),
                  aes(label = sprintf("%s \n (%s)",
                                      round(perc,2),
                                      format(species_reads,big.mark="'"))),
                  position = position_fill(vjust = 0.5),
                  color="white", size=3)+
        ylab("Number of Reads")+
        scale_fill_manual(values=colors)+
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
      
      species_byLib_realtive
      
      species_byLib = dt_species_lib %>%
        filter(perc >= 1) %>%
        ggplot(aes(x=as.factor(library), y=species_reads , fill=label))+
        geom_bar(stat="identity") +
        geom_text(data= dt_species_lib  %>%
                    filter(perc >= 1),
                  aes(label = sprintf("%s \n (%s)",
                                      round(perc,2),
                                      format(species_reads,big.mark="'"))),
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
      
      species_byLib
      
      
      if (!dir.exists(out_dir)) {
        dir.create(out_dir, recursive = TRUE)
      }
      
      # ggsave(paste0(out_dir,"species_bySeqSamp.png"),
      #        species_bySeqSamp,
      #        width=8,
      #        height=4,
      #        dpi=300)
      # 
      # ggsave(paste0(out_dir,"species_bySeqSamp_realtive.png"),
      #        species_bySeqSamp_realtive,
      #        width=8,
      #        height=4,
      #        dpi=300)
      
      ggsave(paste0(out_dir,"species_bySamp.png"),
             species_bySamp,
             width=8,
             height=4,
             dpi=300)
      
      ggsave(paste0(out_dir,"species_bySamp_realtive.png"),
             species_bySamp_realtive,
             width=8,
             height=4,
             dpi=300)
      
      ggsave(paste0(out_dir,"species_byLib_realtive.png"),
             species_byLib_realtive,
             width=8,
             height=4,
             dpi=300)
      
      ggsave(paste0(out_dir,"species_byLib.png"),
             species_byLib,
             width=8,
             height=4,
             dpi=300)
      
      print(paste0(out_dir,"species_byLib.png"))
      
      # Save data tables used to generate plots
      write.csv(dt,
                paste0(out_dir,"data_species_bySeqSamp.csv"),
                row.names = FALSE)
      
      write.csv(dt_species_sample,
                paste0(out_dir,"data_species_bySamp.csv"),
                row.names = FALSE)
      
      write.csv(dt_species_lib,
                paste0(out_dir,"data_species_byLib.csv"),
                row.names = FALSE)
      
      print(paste0("Data tables saved in ",out_dir))
      
    }
  }
}


# species_type_overview(subtype = "C",
#                       new_protocol = list(FALSE),
#                       input_dir = "../../../results_kranken2/"
# )


subtypesComplete <- c(
  # "A",
  # "B",
  # "CRF01_AE",
  # "CRF02_AG",
  "G_D_F1_C_CRF31"
  )


lapply(subtypesComplete, 
       species_type_overview,
       new_protocol = list(TRUE,FALSE),
       input_dir = "../../../results_kranken2/",
       match_file = "final_datasets/V1_vs_V2/protocols_matching_G_D_F1_C_CRF31.csv",
       sample_file_dir = "final_datasets/V1_vs_V2/",
       output_dir = "final_datasets/V1_vs_V2/")




subtype = "G_D_F1_C_CRF31"
protocol = "V2"
input_dir = "../../../results_kranken2/"
t = paste0(input_dir,"results_pre_optimized_", subtype)
new_protocol = FALSE
target = list(
  paste0(input_dir,"results_pre_optimized_", subtype)
)
input_dir = "../../../results_kranken2/"
match_file = "final_datasets/V1_vs_V2/protocols_matching_G_D_F1_C_CRF31.csv"
sample_file_dir = "final_datasets/V1_vs_V2/"
output_dir = "final_datasets/V1_vs_V2/"

target = list(
    # paste0(input_dir,"results_optimized_", subtype),
    paste0(input_dir,"results_pre_optimized_", subtype)
  )
  
  for (p in new_protocol) {
    
    protocol <- if (p) "V2" else "V1"
    
    for (t in target) {
      
      
      print(paste0("Generating species overview for ",
                   protocol,
                   " ",
                   t))
      
      
      if (grepl('results_optimized',t)){
        
        out_dir = paste0(output_dir,
                        "plot_scripts_",
                         subtype,
                         "/Species_hits_overview/multi_ref/",
                         protocol,
                         "/")
      }else{
        
        out_dir = paste0(output_dir,
                        "plot_scripts_",
                         subtype,
                         "/Species_hits_overview/single_ref/",
                         protocol,
                         "/")
        
      }
      
      sample_file = paste0(sample_file_dir, protocol,"_SampleNumbers.csv")
      
      
      files = list.files(t, 
                         pattern = "bracken_species_report.txt",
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
      
      # Check if bracken_species_report.txt files exist and remove non-existent ones
      existing_files = files_fixed[file.exists(files_fixed)]
      missing_files = files_fixed[!file.exists(files_fixed)]
      
      # Also check for corresponding bracken_domain_report.txt files
      domain_files = str_replace(existing_files, "bracken_species_report.txt", "bracken_domain_report.txt")
      domain_exist = file.exists(domain_files)
      
      # Keep only files where both species and domain reports exist
      both_exist = existing_files[domain_exist]
      missing_domain = existing_files[!domain_exist]
      
      # Combine all missing files (species + domain)
      all_missing_files = c(missing_files, missing_domain)
      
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
      
      # Use only files where both species and domain reports exist
      files = both_exist
      
      
      dt_numbers = setDT(read.csv(sample_file,na.strings=c("","NA"))) %>% 
        select(-c('Subtype','NGS.Protokoll')) %>% 
        melt(id.vars = c("Sample.No."))%>% 
        mutate(value = gsub("_", "-",value))
      
      dt = files %>%
        map(~{
          filename <- .x 
          data <- fread(filename,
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
            filter(rank_code == "S")
            
          kraken_file <- str_replace(filename,
                                     "bracken_species_report.txt",
                                     "report.txt")
            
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
            
          data <- rbind(unclassified_data, data)
          return(data)
        }) %>%
        bind_rows() %>% 
        merge(.,
              dt_numbers,
              by.x = c('sample'),
              by.y = c('value'),
              allow.cartesian = TRUE) %>%
        mutate(
          label = case_when(
            name == "Human immunodeficiency virus 1" ~ "HIV",
            name == "Torque teno virus" ~ "TTV",
            name == "Hepacivirus hominis" ~ "HCV",
            TRUE ~ name
          ))

      dt_read_stats = files %>%
        map(~{
          filename <- .x 
          read_summary_file <- str_replace(filename,
                                          "bracken_species_report.txt",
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
      
      
      dt_species_sample = dt %>% 
        group_by(library,Sample.No., label) %>%
        summarise(species_reads = sum(numb_reads)) %>%
        ungroup() %>% 
        group_by(library) %>%
        mutate(
          total_reads = sum(species_reads),
          perc = (species_reads/total_reads)*100)
    
      
      dt_species_lib = dt %>% 
        group_by(library,name) %>%
        summarise(species_reads = sum(numb_reads)) %>%
        ungroup() %>% 
        group_by(library) %>%
        mutate(
          total_reads = sum(species_reads),
          perc = (species_reads/total_reads)*100,
          label = case_when(name == "Human immunodeficiency virus 1" ~ "HIV",
                            name == "Torque teno virus" ~ "TTV",
                            name == "Hepacivirus hominis" ~ "HCV",
                            TRUE ~ name)) %>%
        ungroup()
      
      
      ##### PLOTTING ######
      
      
      colors <- c(
        # Special categories
        "ambigious" = "#CECECE",
        "unclassified" = "#ABABAB",
        'bracken_uncertainty' = "yellow",
        
        # Eukaryotes (purple shades)
        "Homo sapiens" = "#8E44AD",
        
        # Viruses (red shades)
        "HCV" = "#FF6B35",
        "Gorganvirus isfahan" = "#C0392B",
        "Lentivirus humimdef1" = "#E31A1C",  # HIV as specified
        "Pegivirus hominis" = "#D35400",
        
        # Bacteria (green shades)
        "Mycobaterium caetti" = "#27AE60",
        "Neisseria gonorrhoeae" = "#2ECC71",
        "Klebsiella michiganensis" = "#1ABC9C",
        "Salmonella enterica" = "#16A085",
        "Bdellovibrio bacteriovorus" = "#58D68D",
        "Alloactinosynnema sp. L-07" = "#52C41A",
        "Cutibacterium granulosum" = "#7FB069",
        "Klebsiella grimontii" = "#45B7D1",
        "Klebsiella pneumoniae" = "#229954",
        "Escherichia coli" = "#28B463",
        "Stenotrophomonas maltophilia" = "#2E8B57",
        "Bacillus cereus" = "#3CB371",
        "Halomonas sp. JS92-SW72" = "#66CDAA"
      )
      
      # Get all unique labels from the data
      all_labels <- unique(c(dt_species_sample$label, dt_species_lib$label))
      
      # Find labels that don't have colors assigned
      missing_labels <- setdiff(all_labels, names(colors))
      
      # Generate distinguishable random colors for missing labels
      if(length(missing_labels) > 0) {
        set.seed(123)  # For reproducibility
        # Use a color palette that generates distinguishable colors
        random_colors <- colorRampPalette(c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", 
                                           "#FF7F00", "#FFFF33", "#A65628", "#F781BF",
                                           "#1B9E77", "#D95F02", "#7570B3", "#E7298A",
                                           "#66A61E", "#E6AB02", "#A6761D", "#666666",
                                           "#8DD3C7", "#BEBADA", "#FB8072", "#80B1D3"))(length(missing_labels))
        
        names(random_colors) <- missing_labels
        colors <- c(colors, random_colors)
      }
      
      
      
      species_bySamp = dt_species_sample %>%
        filter(perc >= 1) %>%
        ggplot(aes(x=as.factor(Sample.No.), y=species_reads , fill=label))+
        geom_bar(stat="identity") +
        geom_text(data= dt_species_sample %>%
                    filter(perc >= 1),
                  aes(label = sprintf("%s \n (%s)",
                                      round(perc,2),
                                      format(species_reads,big.mark="'"))),
                  position = position_stack(vjust = 0.5),
                  color="white", size=3)+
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
      
      species_bySamp
      
      species_bySamp_realtive = dt_species_sample %>%
        filter(perc >= 1) %>%
        ggplot(aes(x=as.factor(Sample.No.), y=species_reads , fill=label))+
        geom_bar(position="fill",stat="identity") +
        geom_text(data= dt_species_sample %>%
                    filter(perc >= 1),
                  aes(label = sprintf("%s \n (%s)",
                                      round(perc,2),
                                      format(species_reads,big.mark="'"))),
                  position = position_fill(vjust = 0.5),
                  color="white", size=3)+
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
      
      species_bySamp_realtive
      
      
      species_byLib_realtive = dt_species_lib %>%
        filter(perc >= 1) %>%
        ggplot(aes(x=as.factor(library), y=species_reads , fill=label))+
        geom_bar(stat="identity",position="fill") +
        geom_text(data= dt_species_lib%>%
                    filter(perc >= 1),
                  aes(label = sprintf("%s \n (%s)",
                                      round(perc,2),
                                      format(species_reads,big.mark="'"))),
                  position = position_fill(vjust = 0.5),
                  color="white", size=3)+
        ylab("Number of Reads")+
        scale_fill_manual(values=colors)+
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
      
      species_byLib_realtive
      
      species_byLib = dt_species_lib %>%
        filter(perc >= 1) %>%
        ggplot(aes(x=as.factor(library), y=species_reads , fill=label))+
        geom_bar(stat="identity") +
        geom_text(data= dt_species_lib  %>%
                    filter(perc >= 1),
                  aes(label = sprintf("%s \n (%s)",
                                      round(perc,2),
                                      format(species_reads,big.mark="'"))),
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
      
      species_byLib
      
      
    }}
