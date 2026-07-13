library(ggplot2)
library(data.table)
library(purrr)
library(dplyr)
library(stringr)


setwd(Sys.getenv("HIV_REPO_DIR"))
options(warn=-1)


#' QC Type Overview
#'
#' @param subtype Character string. HIV subtype identifier (e.g., "A", "B", "C", "F1", "G", "CRF01_AE", "CRF02_AG", "CRF31_BC")
#' @param new_protocol List of logical values. Specifies which protocols to process. TRUE for V2 protocol, FALSE for V1 protocol. Default: list(TRUE, FALSE)
#' @param input_dir Character string. Path to the directory containing the results folders. Default: "../../../results_kranken2/"
#' @param match_file Logical or character string. Either FALSE (no matching filter) or path to a CSV file containing matching samples. Default: FALSE
#' @param output_dir Character string. Path to the directory where output plots and data will be saved. Default: "./"
#'
#' @return NULL (invisibly). Generates and saves QC plots (GC content, gaps, ambiguous bases, read length) and CSV files to the specified output directory
#' @export
#'
#' @examples
QC_type_overview <-  function(subtype,
                              new_protocol = list(TRUE, FALSE),
                              input_dir = "../../../results_kranken2/",
                              match_file = FALSE,
                              output_dir = "./") {
  # new_protocol = list(TRUE, FALSE)
  target = list(
    # paste0(input_dir,"results_optimized_", subtype),
    paste0(input_dir,"results_pre_optimized_", subtype)
  )
  
  for (p in new_protocol) {
    
    protocol <- if (p) "V2" else "V1"
    
    for (t in target) {
      
      print(paste0("Generating QC overview for ",
                   protocol,
                   " ",
                   t))
      
      if (grepl('results_optimized',t)){
        
        out_dir = paste0(output_dir,
                        "plot_scripts_",
                         subtype,
                         "/Read_QC/multi_ref/",
                         protocol,
                         "/")
      }else{
        
        out_dir = paste0(output_dir,
                        "plot_scripts_",
                         subtype,
                         "/Read_QC/single_ref/",
                         protocol,
                         "/")
        
      }
      
      
      # sample_file = paste0(protocol,"_SampleNumbers.xlsx")
      
      files = list.files(t, 
                         pattern = "qc_read_summary_stats.csv",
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
      
      # Check if qc_read_summary_stats.csv files exist and remove non-existent ones
      
      files_fixed <- vapply(files, function(f) {
        t <- Sys.readlink(f)
        prefix <- Sys.getenv("HIV_CLUSTER_ROOT")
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
      species_files = str_replace(existing_files, "qc_read_summary_stats.csv", "kraken2/bracken_species_report.txt")
      species_exist = file.exists(species_files)
      
      # Also check for corresponding bracken_domain_report.txt files
      domain_files = str_replace(existing_files, "qc_read_summary_stats.csv", "kraken2/bracken_domain_report.txt")
      domain_exist = file.exists(domain_files)
      
      # Keep only files where both species and domain reports exist
      both_exist = existing_files[species_exist & domain_exist]
      missing_species = existing_files[!species_exist]
      missing_domain = existing_files[!domain_exist]
      
      # Combine all missing files (qc + species + domain)
      all_missing_files = c(missing_files, missing_species, missing_domain)
      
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
      
      # Use only files where both QC and bracken files exist
      files = both_exist
      
      
      
      dt = files %>%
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
          gaps_per_seq = sum_gap/num_seqs
        )
      
      key_dict <- c("good_reads_1" = "R1 reads",
                    "good_reads_2" = "R2 reads",
                    "unmapped_read_mates" = "unmapped reads")
      
      read_length = dt %>% 
        filter(type %in% c("good_reads_1",
                           "good_reads_2",
                           "unmapped_read_mates")) %>% 
        ggplot(aes(x=library, y=avg_len, fill =type)) + 
        geom_boxplot(alpha=0.4) +
        geom_jitter(position = position_jitterdodge(jitter.width=0.1),
                    # alpha=0.6,
                    aes(x=library, y=avg_len, colour =type))+
        scale_colour_brewer(palette="Dark2",
                            labels = key_dict)+
        scale_fill_brewer(palette="Dark2",
                          labels = key_dict)+
        ylab("Average read length")+
        theme(legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.title.x = element_blank(),
              axis.text.x = element_text(size=14),
              axis.text.y = element_text(size=14),
              axis.title.y = element_text(size=16))
      
      ambigious_bases = dt %>% 
        filter(type %in% c("good_reads_1",
                           "good_reads_2",
                           "unmapped_read_mates")) %>% 
        ggplot(aes(x=library, y=N_per_seq, fill =type)) + 
        geom_boxplot(alpha=0.4) +
        geom_jitter(position = position_jitterdodge(jitter.width=0.1),
                    # alpha=0.6,
                    aes(x=library, y=N_per_seq, colour =type))+
        scale_colour_brewer(palette="Dark2",
                            labels = key_dict)+
        scale_fill_brewer(palette="Dark2",
                          labels = key_dict)+
        ylab("Ambigious bases per sequence")+
        theme(legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.title.x = element_blank(),
              axis.text.x = element_text(size=14),
              axis.text.y = element_text(size=14),
              axis.title.y = element_text(size=16))
      
      ambigious_bases
      
      
      gaps = dt %>% 
        filter(type %in% c("good_reads_1",
                           "good_reads_2",
                           "unmapped_read_mates")) %>% 
        ggplot(aes(x=library, y=gaps_per_seq, fill =type)) + 
        geom_boxplot(alpha=0.4) +
        geom_jitter(position = position_jitterdodge(jitter.width=0.1),
                    # alpha=0.6,
                    aes(x=library, y=gaps_per_seq, colour =type))+
        scale_colour_brewer(palette="Dark2",
                            labels = key_dict)+
        scale_fill_brewer(palette="Dark2",
                          labels = key_dict)+
        ylab("Gaps per sequence")+
        theme(legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.title.x = element_blank(),
              axis.text.x = element_text(size=14),
              axis.text.y = element_text(size=14),
              axis.title.y = element_text(size=16))
      gaps
      
      
      GC_content = dt %>% 
        filter(type %in% c("good_reads_1",
                           "good_reads_2",
                           "unmapped_read_mates")) %>% 
        ggplot(aes(x=library, y=`GC(%)`, fill =type)) + 
        geom_boxplot(alpha=0.4) +
        geom_jitter(position = position_jitterdodge(jitter.width=0.1),
                    # alpha=0.6,
                    aes(x=library, y=`GC(%)`, colour =type))+
        scale_colour_brewer(palette="Dark2",
                            labels = key_dict)+
        scale_fill_brewer(palette="Dark2",
                          labels = key_dict)+
        ylab("GC (%)")+
        theme(legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.title.x = element_blank(),
              axis.text.x = element_text(size=14),
              axis.text.y = element_text(size=14),
              axis.title.y = element_text(size=16))
      
      GC_content
      
      
      
      
      
      
      if (!dir.exists(out_dir)) {
        dir.create(out_dir, recursive = TRUE)
      }
      
      
      ggsave(paste0(out_dir,"GC_content.png"),
             GC_content,
             width=8,
             height=4,
             dpi=300)
      
      
      ggsave(paste0(out_dir,"gaps_per_sequence.png"),
             gaps,
             width=12,
             height=7.5,
             dpi=300)
      
      
      
      ggsave(paste0(out_dir,"ambigious_bases_per_sequence.png"),
             ambigious_bases,
             width=8,
             height=4,
             dpi=300)
      
      ggsave(paste0(out_dir,"read_length.png"),
             read_length,
             width=8,
             height=4,
             dpi=300)
      
      filtered_dt <- dt %>% 
        filter(type %in% c("good_reads_1",
                           "good_reads_2",
                           "unmapped_read_mates"))
      
      fwrite(filtered_dt, paste0(out_dir, "filtered_read_stats.csv"))
      fwrite(dt, paste0(out_dir, "read_stats.csv"))


      
      print(paste0(out_dir,"read_length.png"))
      
      
      
      
    }
  }
}


subtypesComplete <- c(
  "A",
  "B",
  "C",
  "D",
  "F1",
  "G",
  "CRF01_AE",
  "CRF02_AG",
  "CRF31_BC"
)


lapply(subtypesComplete, 
       QC_type_overview,
       new_protocol = list(FALSE,TRUE),
       input_dir = "../../../results_kranken2/",
       match_file = "final_datasets/V1_vs_V2/protocols_matching.csv",
       output_dir = "final_datasets/V1_vs_V2/")


lapply(subtypesComplete, 
       QC_type_overview,
       new_protocol = list(FALSE,TRUE),
       input_dir = "../../../results_kranken2/",
       match_file = "final_datasets/V1_vs_V2/protocols_matching.csv",
       output_dir = paste0(Sys.getenv("HIV_MANUSCRIPT_DIR"), "/V1_vs_V2/"))
