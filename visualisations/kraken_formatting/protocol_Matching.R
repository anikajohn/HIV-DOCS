library(data.table)
library(dplyr)
library(stringr)
library(readxl)
library(tidyr)

setwd("/Users/anjohn/Desktop/euler/HIV/GitHub/visualisations/kraken_formatting/")


protocol_V1 = read.csv("final_datasets/V1_vs_V2/V1_SampleNumbers.csv",na.strings=c("","NA")) 
protocol_V2 = read.csv("final_datasets/V1_vs_V2/V2_SampleNumbers.csv",na.strings=c("","NA"))

#If WhD present, take WHD, otherwise take standard
protocol_V1 <- protocol_V1 %>%
  mutate(
    AmpliSeq = case_when(
      !is.na(AmpliSeq.WHD) & !AmpliSeq.WHD %in% c("", "folgt", "fail", "nd") ~ AmpliSeq.WHD,
      TRUE ~ AmpliSeq
    ),
    In.House = case_when(
      !is.na(In.House.WHD) & !In.House.WHD %in% c("", "folgt", "fail", "nd") ~ In.House.WHD,
      TRUE ~ In.House
    ),
    Agilent = case_when(
      !is.na(Agilent.WHD) & !Agilent.WHD %in% c("", "folgt", "fail", "nd") ~ Agilent.WHD,
      TRUE ~ Agilent
    )
  ) %>%
  select(-ends_with(".WHD"))

protocol_V2 <- protocol_V2 %>%
  mutate(
    AmpliSeq = case_when(
      !is.na(AmpliSeq.WHD) & !AmpliSeq.WHD %in% c("", "folgt", "fail", "nd") ~ AmpliSeq.WHD,
      TRUE ~ AmpliSeq
    ),
    In.House = case_when(
      !is.na(In.House.WHD) & !In.House.WHD %in% c("", "folgt", "fail", "nd") ~ In.House.WHD,
      TRUE ~ In.House
    ),
    Agilent = case_when(
      !is.na(Agilent.WHD) & !Agilent.WHD %in% c("", "folgt", "fail", "nd") ~ Agilent.WHD,
      TRUE ~ Agilent
    )
  ) %>%
  select(-ends_with(".WHD"))


protocol_V1_for_matching = melt(setDT(protocol_V1), 
                                id.vars = c("Sample.No.","Subtype","NGS.Protokoll"), 
                                variable.name = "libary", 
                                value.name = "seq_sample_V1") %>% 
  # filter(libary %in% c('AmpliSeq.WHD', 
  #                      "In.House.WHD", 
  #                      "Agilent.WHD", 
  #                      "Twist")) %>% 
  mutate(libary = gsub('.WHD', "",libary),
         libary = gsub('In.House','inHouse',libary),
         seq_sample_V1 = gsub('_','-',seq_sample_V1),
         Subtype = gsub('A1|A6','A',Subtype))



protocol_V2_for_matching = melt(setDT(protocol_V2), 
                                id.vars = c("Sample.No.","Subtype","NGS.Protokoll"), 
                                variable.name = "libary", 
                                value.name = "seq_sample_V2") %>% 
  # filter(libary %in% c('AmpliSeq', 
  #                      "In.House", 
  #                      "Agilent", 
  #                      "Twist")) %>% 
  mutate(libary = gsub('.WHD', "",libary),
         libary = gsub('In.House','inHouse',libary),
         seq_sample_V2 = gsub('_','-',seq_sample_V2),
         Subtype = gsub('A1|A6','A',Subtype))


protocols_matching = left_join(protocol_V2_for_matching,
                               protocol_V1_for_matching,
                               by = join_by(Sample.No., Subtype, libary))



protocols_matching$seq_sample_V1[protocols_matching$seq_sample_V1 == 'folgt'] <- NA
protocols_matching$seq_sample_V2[protocols_matching$seq_sample_V2 == 'folgt'] <- NA

protocols_matching$seq_sample_V1[protocols_matching$seq_sample_V1 == 'fail'] <- NA
protocols_matching$seq_sample_V2[protocols_matching$seq_sample_V2 == 'fail'] <- NA

protocols_matching$seq_sample_V1[protocols_matching$seq_sample_V1 == 'nd'] <- NA
protocols_matching$seq_sample_V2[protocols_matching$seq_sample_V2 == 'nd'] <- NA

protocols_matching = protocols_matching %>% 
drop_na() %>% 
  mutate(Subtype = gsub('A1|A6','A',Subtype),
         Subtype = gsub('^F$','F1',Subtype),
         Subtype = gsub('^CRF31$','CRF31_BC',Subtype))

write.csv(protocols_matching, "final_datasets/V1_vs_V2/protocols_matching.csv", row.names = FALSE)










protocols_matching %>% 
  group_by(Subtype,libary) %>% 
  summarise(matches = n_distinct(Sample.No.)) %>% 
  write.csv(., "final_datasets/V1_vs_V2/protocols_matching_summary.csv",
            row.names = FALSE)


complete_matches = protocols_matching %>% 
  group_by(Sample.No.) %>% 
  summarise(n_libraries = n_distinct(libary)) %>% 
  filter(n_libraries == 4) %>% 
  pull(Sample.No.)


















# Function to generate file-existence-filtered matching overview
generate_file_filtered_matching <- function(subtype, 
                                          input_dir = "../../../results_kranken2/",
                                          match_file = "protocols_matches_plotting.csv",
                                          output_file = NULL) {
  
  if(is.null(output_file)) {
    output_file = paste0("protocols_matching_filtered_", subtype, ".csv")
  }
  
  # Read the original matches
  matches_df = read.csv(match_file)
  
  # Filter for the specific subtype
  matches_subtype = matches_df %>% filter(Subtype == subtype)
  
  if(nrow(matches_subtype) == 0) {
    warning(paste("No matches found for subtype:", subtype))
    return(data.frame())
  }
  
  # Define target directory
  target = paste0(input_dir, "results_pre_optimized_", subtype)
  
  # Check for both V1 and V2 protocols
  protocols = c("V1", "V2")
  
  # Initialize list to store results
  filtered_matches_list = list()
  
  for(protocol in protocols) {
    
    # Get all bracken domain report files for this protocol
    files = list.files(target, 
                       pattern = "bracken_domain_report.txt",
                       full.names = TRUE,
                       recursive = TRUE)
    
    files = files[grepl(protocol, files)]
    
    # Check which files actually exist
    existing_files = files[file.exists(files)]
    missing_files = files[!file.exists(files)]
    
    # Extract sample numbers from existing files
    existing_samples = sapply(existing_files, function(x) str_extract(x, "USB-VIR-NGS(-\\d+)+"))
    existing_samples = existing_samples[!is.na(existing_samples)]
    
    # Extract sample numbers from missing files
    missing_samples = character(0)
    if(length(missing_files) > 0) {
      missing_samples = sapply(missing_files, function(x) str_extract(x, "USB-VIR-NGS(-\\d+)+"))
      missing_samples = missing_samples[!is.na(missing_samples)]
    }
    
    # Store results for this protocol
    filtered_matches_list[[protocol]] = list(
      existing_samples = existing_samples,
      missing_samples = missing_samples
    )
  }
  
  # Filter the matches based on file existence
  filtered_matches = matches_subtype
  
  # Remove rows where V1 samples don't have existing files
  if(length(filtered_matches_list[["V1"]]$missing_samples) > 0) {
    filtered_matches = filtered_matches[!filtered_matches$seq_sample_V1 %in% filtered_matches_list[["V1"]]$missing_samples, ]
  }
  
  # Remove rows where V2 samples don't have existing files
  if(length(filtered_matches_list[["V2"]]$missing_samples) > 0) {
    filtered_matches = filtered_matches[!filtered_matches$seq_sample_V2 %in% filtered_matches_list[["V2"]]$missing_samples, ]
  }
  
  # Add file existence status columns
  filtered_matches$V1_file_exists = filtered_matches$seq_sample_V1 %in% filtered_matches_list[["V1"]]$existing_samples
  filtered_matches$V2_file_exists = filtered_matches$seq_sample_V2 %in% filtered_matches_list[["V2"]]$existing_samples
  filtered_matches$both_files_exist = filtered_matches$V1_file_exists & filtered_matches$V2_file_exists
  
  # Add summary information
  cat("Subtype:", subtype, "\n")
  cat("Original matches:", nrow(matches_subtype), "\n")
  cat("Filtered matches (both files exist):", nrow(filtered_matches), "\n")
  cat("V1 missing files:", length(filtered_matches_list[["V1"]]$missing_samples), "\n")
  cat("V2 missing files:", length(filtered_matches_list[["V2"]]$missing_samples), "\n")
  cat("Pairs removed due to missing files:", nrow(matches_subtype) - nrow(filtered_matches), "\n\n")
  
  # Write the filtered results
  write.csv(filtered_matches, output_file, row.names = FALSE)
  
  return(filtered_matches)
}

# Generate overview for all subtypes
subtypes_complete <- c("A", "B", "C", "F1", "D", "G", "CRF01_AE", "CRF02_AG", "CRF31_BC")

# Generate file-filtered matching for each subtype
cat("Generating file-existence-filtered matching overviews...\n\n")

filtered_results = lapply(subtypes_complete, function(subtype) {
  generate_file_filtered_matching(subtype, 
                                 input_dir = "../../../results_kranken2/",
                                 match_file = "final_datasets/V1_vs_V2/protocols_matches_plotting.csv")
})

names(filtered_results) = subtypes_complete

# Create a combined overview
combined_filtered = bind_rows(filtered_results)

cat("Summary of all subtypes:\n")
cat("Total original matches:", nrow(protocols_matching), "\n")
cat("Total filtered matches:", nrow(combined_filtered), "\n")
cat("Total pairs removed:", nrow(protocols_matching) - nrow(combined_filtered), "\n")


##MAJOR WORK_AROUND
#exluding samples wher after removal of non-existing bracken-files (mostly AmpliSeq)
#there is one sample too little in respective category.



combined_filtered <- rbind(combined_filtered[combined_filtered$Subtype != "CRF31" &
                                         combined_filtered$both_files_exist != FALSE, ],
                             combined_filtered[combined_filtered$Subtype == "CRF31",])


work_around = combined_filtered %>% 
  group_by(Sample.No.) %>% 
  summarise(n_libraries = n_distinct(libary)) %>% 
  filter(n_libraries == 4) %>% 
  pull(Sample.No.)


write.csv(combined_filtered %>% filter(Sample.No. %in% work_around), 
          "final_datasets/V1_vs_V2/protocols_matches_plotting.csv",
          row.names = FALSE)


write.csv(combined_filtered, "final_datasets/V1_vs_V2/protocols_matching_filtered_all_subtypes.csv", row.names = FALSE)
