library(tidyverse)
library(data.table)
library(ggpubr)
library(rstatix)
library(DHARMa)
library(glmmTMB)



dir = "<MOUNT_ROOT>/GitHub/visualisations/kraken_formatting/final_datasets/V1_vs_V2"


files = list.files(dir,
                   pattern = "coverage_summary_region.csv.gz",
                   full.names = TRUE,
                   recursive = TRUE)

matches = fread("<MOUNT_ROOT>/GitHub/visualisations/kraken_formatting/final_datasets/V1_vs_V2/protocols_matching.csv")


matches_long = melt(matches, 
                    id.vars = c("Sample.No.", "Subtype", "libary"), 
                    measure.vars = patterns(NGS.Protokoll = "^NGS.Protokoll", 
                                            seq_sample = "^seq_sample"),
                    variable.name = "Version")

matches_long = setnames(matches_long,
                        old = c("libary", "NGS.Protokoll","seq_sample"), 
                        new = c("method", "protocol","sample"))



dt = files %>% 
  map(~fread(.)) %>% 
  bind_rows() %>% 
  merge(.,matches_long[,.(sample,Sample.No.)], by = 'sample')

#TWO-WAY repeated measure ANOVA per subtype 
#see https://meth.ikmz.uzh.ch/RepeatedMeasurements.html


dt_test = dt_filt %>% filter(Subtype == "A")

write_csv(dt_filt, "~/Desktop/euler/GitHub/visualisations/kraken_formatting/pol_median_cov_dt.csv")



dt_test %>% 
  group_by(method, Batch) %>%
  identify_outliers(median_cov)


dt_test %>% 
  group_by(method, Batch) %>%
  shapiro_test(median_cov)



dt_test$Batch <- as.factor(dt_test$Batch)
dt_test$Sample.No <- as.factor(dt_test$Sample.No.)
dt_test$method <- as.factor(dt_test$method)


res.aov <- rstatix::anova_test(
  data = dt_test, 
  dv = median_cov, 
  wid = Sample.No.,
  within = c(Batch,method)
)

res.aov




res1 = dt_test |>
  rstatix::pairwise_t_test(
    median_cov ~ Batch, 
    paired = TRUE,
    p.adjust.method = "bonferroni"
  )

res1


res2 = dt_test |>
  rstatix::pairwise_t_test(
    median_cov ~ method, 
    paired = TRUE,
    p.adjust.method = "bonferroni"
  )

res2