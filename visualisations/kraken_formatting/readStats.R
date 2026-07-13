library(ggplot2)
library(data.table)
library(purrr)
library(dplyr)
library(stringr)


setwd(Sys.getenv("HIV_REPO_DIR"))
options(warn=-1)


#' Read Type Overview
#'
#' @param subtype Character string. HIV subtype identifier (e.g., "A", "B", "C", "F1", "G", "CRF01_AE", "CRF02_AG", "CRF31_BC")
#' @param new_protocol List of logical values. Specifies which protocols to process. TRUE for V2 protocol, FALSE for V1 protocol. Default: list(TRUE, FALSE)
#' @param input_dir Character string. Path to the directory containing the results folders. Default: "../../"
#' @param match_file Logical or character string. Either FALSE (no matching filter) or path to a CSV file containing matching samples. Default: FALSE
#' @param sample_file_dir Character string. Path to the directory containing sample number CSV files (e.g., "V1_SampleNumbers.csv", "V2_SampleNumbers.csv"). Default: "./"
#' @param output_dir Character string. Path to the directory where output plots and data will be saved. Default: "./"
#'
#' @return NULL (invisibly). Generates and saves plots and CSV files to the specified output directory
#' @export
#'
#' @examples
read_type_overview <-  function(subtype,
                                new_protocol = list(TRUE, FALSE),
                                input_dir = "../../",
                                match_file = FALSE,
                                sample_file_dir = "./",
                                output_dir = "./" ) {
 
  target = list(
    # paste0(input_dir,"results_optimized_", subtype)
    paste0(input_dir,"results_pre_optimized_", subtype)
  )
  
  for (p in new_protocol) {
    
    protocol <- if (p) "V2" else "V1"
    
    for (t in target) {
      
      print(paste0("Generating read overview for ",
                   protocol,
                   " ",
                   t))
      
      if (grepl('results_optimized',t)){
        
        out_dir = paste0(output_dir,
                        "plot_scripts_",
                         subtype,
                         "/Read_alignment_overview/multi_ref/",
                         protocol,
                         "/")
      }else{
        
        out_dir = paste0(output_dir,
                        "plot_scripts_",
                         subtype,
                         "/Read_alignment_overview/single_ref/",
                         protocol,
                         "/")
        
      }
      
      
      sample_file = paste0(sample_file_dir, protocol,"_SampleNumbers.csv")
      
      files = list.files(t, 
                         pattern = "^read_summary_stats.csv",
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
        prefix <- Sys.getenv("HIV_CLUSTER_ROOT")
        if (!is.na(t) && nzchar(t) && grepl(prefix, t, fixed = TRUE)) {
          rel <- sub(prefix, "../../..", t, fixed = TRUE)
          if (file.exists(rel)) return(rel)
          if (file.exists(t)) return(t)
          return(f)
        }
        f
      }, FUN.VALUE = character(1))
      
      
      
      dt = files_fixed %>% 
        map(~fread(.)) %>% 
        bind_rows() %>% 
        mutate(library = gsub("_protocol_optimized|_protocol_optimized_2", "",
                              .data$library))
      
      
      dt[, BadQuality := RawReads - FiltReads]
      dt[, HalfAligned := FiltReads - (AlignedReads + UnAlignedReads)]
      dt[, Overall := AlignedReads + UnAlignedReads + BadQuality + HalfAligned]
      
      if (dim(dt[Overall != RawReads])[1] == 0){
        
        print("All good for plotting... Plot away!")
        
      }else{
        
        print("!!!ACTION!!! Something is wrong with the read classification, check samples:")
        
        dt[Overall != RawReads, .(sample, library)]
      }
      
      
      
      
      dt_numbers = setDT(read.csv(sample_file)) %>% 
        melt(id.vars = c("Sample.No."))%>% 
        mutate(value = gsub("_", "-",value))
      
      
      
      dt_plot = melt(dt, id.vars = c("sample","library"), 
                     variable.name = "Read_kind",
                     value.name = "Read_count")
      
      
      dt_plot_perc = dt_plot %>% 
        filter(Read_kind %in% c('UnAlignedReads', 'AlignedReads',
                                'BadQuality','HalfAligned')) %>% 
        group_by(library,sample) %>% 
        mutate(perc = round(Read_count/sum(Read_count),2)
        ) %>% 
        mutate(Read_kind = factor(Read_kind, 
                                  levels = unique(Read_kind[order(perc)])))
      
      
      # Set y-axis limits using a named list (dictionary)
      y_limits_dict <- list(
        "A" = c(0, 2e7),
        "B" = c(0, 2.5e7),
        "C" = c(0, 2.5e7),
        "D" = c(0, 5.5e6),
        "CRF01_AE" = c(0, 3e7),
        "CRF02_AG" = c(0, 5e7),
        "G" = c(0, 3e7),
        "F1" = c(0, 9e6),
        "CRF31_BC" = c(0, 4e6)
      )
      y_limits <- y_limits_dict[[subtype]]

      aln_dist <- merge(dt_plot,
            dt_numbers,
            by.x = c('sample'),
            by.y = c('value'))  %>% 
        filter(Read_kind %in% c('UnAlignedReads', 'AlignedReads',
                'BadQuality','HalfAligned')) %>% 
        ggplot(aes(x=as.factor(Sample.No.), y=Read_count, fill=Read_kind)) +
        geom_bar(stat="identity")+
        scale_fill_brewer(palette="Paired")+
        facet_wrap(vars(library),scales = "free")+
        ylab("Read count")+
        theme(legend.title=element_blank(),
          legend.position = "right",
          legend.text=element_text(size=12),
          axis.title.x = element_blank(),
          axis.title.y = element_text(margin = margin(r = 30),
          size = 16),
          panel.spacing = unit(1, "lines"))
           
      
      dt_aln_dist_no = merge(dt_plot,
                             dt_numbers,
                             by.x = c('sample'),
                             by.y = c('value')) 
      
      
      dt_plot %>% 
        filter(Read_kind %in% c('UnAlignedReads', 'AlignedReads',
                                'BadQuality','HalfAligned')) %>% 
        group_by(library,Read_kind) %>% 
        summarise(Read_sum = sum(Read_count)) %>% 
        ungroup() %>% 
        group_by(library) %>% 
        mutate(perc = (Read_sum/sum(Read_sum))) %>% 
        ungroup()
      
      
      
      dt_aln_dist_no_perc =  dt_aln_dist_no %>%  
        filter(Read_kind %in% c('UnAlignedReads', 'AlignedReads',
                                'BadQuality','HalfAligned')) %>% 
        group_by(library,Sample.No.,Read_kind)%>% 
        summarise(Read_sum = sum(Read_count)) %>% 
        ungroup() %>% 
        group_by(library,Sample.No.) %>%
        mutate(perc = round(Read_sum/sum(Read_sum),2)) %>% 
        ungroup()
      
      
      aln_dist_perc = dt_aln_dist_no_perc %>% 
        filter(Read_kind %in% c('UnAlignedReads', 'AlignedReads',
                                'BadQuality','HalfAligned')) %>% 
        ggplot(aes(x= as.factor(Sample.No.), y=perc, fill=Read_kind)) +
        geom_bar(stat="identity",position="fill")+
        geom_text(data = dt_aln_dist_no_perc %>% filter(perc > 0.05),
                  aes(label = sprintf("%s \n (%s)",
                                      scales::percent(perc),
                                      format(Read_sum, big.mark="'"))),
                  position = position_fill(vjust = 0.5),
                  color="white", size=3)+
        scale_fill_brewer(palette="Paired")+
        facet_wrap(vars(library),scales = "free")+
        theme(plot.title = element_text(size=16),
              legend.title=element_blank(),
              legend.text=element_text(size=14),
              legend.position = "right",
              # axis.text.x = element_text(angle=60,vjust = 1,hjust=1),
              axis.text.y = element_blank(),
              axis.ticks.y = element_blank(),
              axis.title.x = element_blank(),
              axis.title.y = element_blank(),
              panel.spacing = unit(1, "lines"),
              plot.margin = margin(l = 40, r = 10, t = 10, b=10))      
      
      
      
      un_aln_dist <- dt_plot %>% 
        merge(dt_numbers,
          by.x = c('sample'),
          by.y = c('value')) %>% 
        filter(Read_kind %in% c('UnAlignedReads')) %>% 
        ggplot(aes(x=as.factor(Sample.No.), y=Read_count, fill=Read_kind)) +
        geom_bar(stat="identity")+
        scale_fill_brewer(palette="Paired")+
        facet_wrap(vars(library),scales = "free")+
        ylab("Read count")+
        theme(legend.title=element_blank(),
          legend.position = "bottom",
          legend.text=element_text(size=14),
          axis.title.x = element_blank(),
          axis.title.y = element_text(margin = margin(r = 30),
                  size = 18),
          panel.spacing = unit(1, "lines"))

      
      
      aln_byLib = dt_plot %>% 
        filter(Read_kind %in% c('UnAlignedReads', 'AlignedReads',
                'BadQuality','HalfAligned')) %>% 
        ggplot(aes(x=library, y=Read_count, fill=Read_kind))+
        geom_bar(stat="identity")+
        scale_fill_brewer(palette="Paired")+
        ylab("Read count")+
        theme(legend.title=element_blank(),
          legend.text=element_text(size=14),
          legend.position = "bottom",
          axis.text.x = element_text(size = 16,
                     margin = margin(b = 10, t=5)),
          axis.text.y = element_text(size = 14),
          axis.title.x = element_blank(),
          axis.title.y = element_text(size = 18,
                  margin = margin(r = 15)),
          panel.spacing = unit(1, "lines"),
          text = element_text(size = rel(1.5)))
      
      
      dt_plot_perc = dt_plot %>% 
        filter(Read_kind %in% c('UnAlignedReads', 'AlignedReads',
                                'BadQuality','HalfAligned')) %>% 
        group_by(library,Read_kind) %>% 
        summarise(Read_sum = sum(Read_count)) %>% 
        ungroup() %>% 
        group_by(library) %>% 
        mutate(perc = (Read_sum/sum(Read_sum))) %>% 
        ungroup()
      
      
      aln_byLib_perc = dt_plot_perc  %>% 
        ggplot(aes(x=library, y=perc, fill=Read_kind))+
        geom_bar(position="fill",stat="identity")+
        geom_text(data = dt_plot_perc %>% filter(perc > 0.05),
                  aes(label = sprintf("%s \n (%s)",
                                      scales::percent(perc),
                                      format(Read_sum, big.mark="'"))),
                  position = position_stack(vjust = 0.5),
                  color="white", size=4.5)+
        scale_fill_brewer(palette="Paired")+
        ylab("Read proportion")+
        theme(legend.title=element_blank(),
              legend.text=element_text(size=14),
              legend.position = "bottom",
              axis.text.x = element_text(size = 16,margin = margin(b = 10, t=5)),
              axis.text.y = element_blank(),
              axis.ticks.y = element_blank(),
              axis.title.x = element_blank(),
              axis.title.y = element_blank(),
              panel.spacing = unit(1, "lines"),
              text = element_text(size = rel(2)))
      
      aln_byLib_perc
      
      
      aln_byLib_abs = dt_plot_perc  %>% 
        ggplot(aes(x=library, y=Read_sum, fill=Read_kind))+
        geom_bar(stat="identity")+
        geom_text(data = dt_plot_perc %>% filter(perc > 0.10),
                  aes(label = sprintf("%s \n (%s)",
                                      scales::percent(perc),
                                      format(Read_sum, big.mark="'"))),
                  position = position_stack(vjust = 0.5),
                  color="white", size=4.5)+
        scale_fill_brewer(palette="Paired")+
        ylab("Reads")+
        scale_y_continuous(labels = scales::scientific)+
        theme(plot.title = element_text(size=14),
              legend.title=element_blank(),
              legend.text=element_text(size=12),
              legend.position = "bottom",
              axis.text.x = element_text(size = 14,margin = margin(b = 10, t=5)),
              axis.title.x = element_blank(), 
              panel.spacing = unit(1, "lines"))
      
      aln_byLib_abs
      
      if (!is.null(y_limits)) {
        aln_byLib_abs <- aln_byLib_abs + scale_y_continuous(labels = scales::scientific, limits = y_limits)
      } else {
        aln_byLib_abs <- aln_byLib_abs + scale_y_continuous(labels = scales::scientific)
      }
      aln_byLib
      
      
      if (!dir.exists(out_dir)) {
        dir.create(out_dir, recursive = TRUE)
      }
      

      dt_aln_dist = merge(dt_plot,
                        dt_numbers,
                        by.x = c('sample'),
                        by.y = c('value'))  %>% 
        filter(Read_kind %in% c('UnAlignedReads', 'AlignedReads',
                                'BadQuality','HalfAligned'))

      # Save data tables used for plots
      write.csv(dt_aln_dist ,
                paste0(out_dir,"data_aln_dist.csv"), 
                row.names = FALSE)
      
      write.csv(dt_aln_dist_no_perc,
                paste0(out_dir,"data_aln_dist_perc.csv"), 
                row.names = FALSE)
      
      write.csv(dt_plot_perc,
                paste0(out_dir,"data_aln_byLib_perc.csv"), 
                row.names = FALSE)
      
      
      ggsave(paste0(out_dir,"aln_dist_v2.png"),
             aln_dist,
             width=12,
             height=7.5,
             dpi=300)
      
      
      ggsave(paste0(out_dir,"aln_dist_perc_v2.png"),
             aln_dist_perc,
             width=12,
             height=7.5,
             dpi=300)
      
      
      
      ggsave(paste0(out_dir,"aln_byLib.png"),
             aln_byLib_abs,
             width=8,
             height=4,
             dpi=300)
      
      
      ggsave(paste0(out_dir,"aln_byLib_perc.png"),
             aln_byLib_perc,
             width=8,
             height=4,
             dpi=300)
      
      print(paste0(out_dir,"aln_byLib_perc.png"))
      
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
       read_type_overview,
       new_protocol = list(TRUE,FALSE),
       input_dir = "../../../results_kranken2/",
       match_file = "final_datasets/V1_vs_V2/protocols_matching.csv",
       sample_file_dir = "final_datasets/V1_vs_V2/",
       output_dir = "final_datasets/V1_vs_V2/")


lapply(subtypesComplete, 
       read_type_overview,
       new_protocol = list(TRUE,FALSE),
       input_dir = "../../../results_kranken2/",
       match_file = "final_datasets/V1_vs_V2/protocols_matching.csv",
       sample_file_dir = "final_datasets/V1_vs_V2/",
       output_dir = paste0(Sys.getenv("HIV_MANUSCRIPT_DIR"), "/V1_vs_V2/"))



read_type_overview(
  subtype = "CRF02_AG",
  new_protocol = list(TRUE,FALSE),
  input_dir = "../../../results_kranken2/",
  match_file = "final_datasets/V1_vs_V2/protocols_matching.csv",
  sample_file_dir = "final_datasets/V1_vs_V2/",
  output_dir = "final_datasets/V1_vs_V2/")



###RUNNING FOR LLV ######

subtypesLLV <- c(
  "A",
  "B",
  "CRF01_AE",
  "CRF02_AG"
)

lapply(subtypesLLV, 
       read_type_overview,
       new_protocol = list(TRUE),
       input_dir = "../../../results_LLV/",
       match_file = FALSE,
       sample_file_dir = "final_datasets/LLV/",
       output_dir = "final_datasets/LLV/")


# Combine all LLV data_aln_dist.csv files into one file
llv_aln_files <- list.files(
  "final_datasets/LLV/",
  pattern = "^data_aln_dist\\.csv$",
  full.names = TRUE,
  recursive = TRUE
)

llv_aln_combined <- lapply(llv_aln_files, function(f) {
  subtype <- sub(".*/plot_scripts_([^/]+)/.*", "\\1", f)
  protocol <- sub(".*/single_ref/([^/]+)/.*", "\\1", f)
  df <- read.csv(f)
  df$subtype  <- subtype
  df$protocol <- protocol
  df
}) |> bind_rows()

write.csv(llv_aln_combined,
          "final_datasets/LLV/overall/LLV_read_alignment.csv",
          row.names = FALSE)

print(paste0("Saved combined LLV read alignment to: final_datasets/LLV/overall/LLV_read_alignment.csv"))
