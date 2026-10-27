library(tidyverse)
library(data.table)
library(ggpubr)
library(rstatix)
library(DHARMa)
library(glmmTMB)
library(broom.mixed)
library(insight)
library(emmeans)

output_dir ='final_datasets/resistance_experiment/plot_scripts_B/coverage_HXB2_pos/'

df_res = read_csv("final_datasets/resistance_experiment/plot_scripts_B/coverage_HXB2_pos/Blatt2.csv")

df_res = df_res |> mutate(median_cov_round = round(median_cov))

#Twist often gold standard
df_res$method <- factor(df_res$method,levels = c("AmpliSeq","Twist"))
df_res$Dilution <- factor(df_res$Dilution,levels = c("V1","V2","V3","V4"))
df_res$Viral_load <-factor(df_res$`Viral load`)
df_res$logVL <- log10(as.numeric(as.character(df_res$Viral_load)))


##############################
###### V1 vs V2 Analysis #####
##############################


#### Visualisation ####

# 1. Visualise effect

df_res$VL <- factor(df_res$logVL)   # boxplots need logVL as a discrete group

p_list <- list(
  effect_subtype = ggplot(df_res, aes(x = method, y = median_cov_round, fill = VL)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75),
               aes(color = VL), alpha = 0.8) +
    geom_boxplot(alpha = 0.3, outlier.shape = NA) +
    scale_y_log10() +
    facet_wrap(vars(Subtype)) +
    theme_grey(base_size = 18),
  
  effect_sample = ggplot(df_res, aes(x = method, y = median_cov_round, fill = VL)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75),
               aes(color = VL), alpha = 0.8) +
    geom_boxplot(alpha = 0.3, outlier.shape = NA) +
    scale_y_log10() +
    facet_wrap(vars(Sample_ID)) +
    theme_grey(base_size = 18),
  
  zi_subtype = ggplot(df_res, aes(median_cov_round)) +
    geom_histogram() +
    scale_x_log10() +
    facet_grid(Subtype ~ method, scales = "free") +
    theme_grey(base_size = 18),
  
  zi_VL = ggplot(df_res, aes(median_cov_round)) +
    geom_histogram() +
    scale_x_log10() +
    facet_grid(VL ~ method, scales = "free") +
    theme_grey(base_size = 18)
)

# One PDF, one plot per page
pdf(paste0(output_dir,"data_visualisation.pdf"), width = 12, height = 8)
for (p in p_list) print(p)
dev.off()

#==> zero-inflation is not visible



#### MODELLING ZERO-INFLATION V1 vs V2 ###

#1. try without zero-inflation because visually does not look like there is

fit.nb.res <- glmmTMB(median_cov_round ~ method*logVL +
                                       (1 | Sample_ID) ,
                                     data = df_res,
                                     family = nbinom2)

summary(fit.nb.res)

fit.nb.res_DilutionNested <- glmmTMB(median_cov_round ~ method*logVL +
                    (1 | Sample_ID/Dilution) ,
                  data = df_res,
                  family = nbinom2)

summary(fit.nb.res_DilutionNested)



AIC(fit.nb.res_DilutionNested)

AIC(fit.nb.res)


#####PREPARING OUTPUT#########

#Point 1
tidy_fit <- tidy(fit.nb.res_DilutionNested, effects = "fixed", conf.int = TRUE)
write.csv(tidy_fit, paste0(output_dir,"fit.nb.res_DilutionNested_summary.csv"), row.names = FALSE)

#Point 2
tr <- as.data.frame(confint(emtrends(fit.nb.res_DilutionNested ,
                                     ~ method, var = "logVL")))
names(tr)[2] <- "slope"                   

slopes_dil <- data.frame(
  method       = tr$method,
  depth_ratio  = exp(-tr$slope),            # Coverage-Verhältnis pro 10x WENIGER Viruslast (<1 = Verlust)
  CI_low       = exp(-tr$asymp.UCL),
  CI_high      = exp(-tr$asymp.LCL)              # dasselbe als "sinkt um Faktor X"
)

write.csv(slopes_dil, paste0(output_dir,"slopes_dil_DilutionNested.csv"), row.names = FALSE)



#Point 3
grid <- c(3,4,5,6)   # log10(10^3) bis log10(10^6)

pred <- as.data.frame(emmeans(fit.nb.res_DilutionNested, ~ method | logVL,
                              at = list(logVL = grid),
                              type = "response"))   # zurück auf Reads/Position

pred_dil_coverage <- data.frame(
  method        = pred$method,
  viral_load    = 10^pred$logVL,       # Kopien/mL
  log10_VL      = pred$logVL,
  coverage      = pred$response,       # vorhergesagte Reads pro Position
  CI_low        = pred$asymp.LCL,
  CI_high       = pred$asymp.UCL
)

write.csv(pred_dil_coverage, paste0(output_dir,"pred_dil_coverage_DilutionNested.csv"), row.names = FALSE)


#Point 4, but tested zero inflation also for other model

# Conclusion  = no zero inflation needed for nested data

df_res$log10_vl   <- log10(as.numeric(as.character(df_res$Viral_load)))
df_res$log10_vl_c <- df_res$log10_vl - mean(df_res$log10_vl)

f_nested <- median_cov_round ~ method * log10_vl_c + (1 | Sample_ID/Dilution)
f_sample <- median_cov_round ~ method * log10_vl_c + (1 | Sample_ID)

fits <- list(
  nested_noZI = glmmTMB(f_nested, data = df_res, family = nbinom2, ziformula = ~0),
  nested_ZI   = glmmTMB(f_nested, data = df_res, family = nbinom2, ziformula = ~1),
  sample_noZI = glmmTMB(f_sample, data = df_res, family = nbinom2, ziformula = ~0),
  sample_ZI   = glmmTMB(f_sample, data = df_res, family = nbinom2, ziformula = ~1)
  
)

sims <- lapply(fits, simulateResiduals, n = 1000, seed = 1)

getvar <- function(vc, g) if (g %in% names(vc)) vc[[g]][1] else NA

model_checks_dil <- do.call(rbind, lapply(names(fits), function(nm) {
  vc <- VarCorr(fits[[nm]])$cond
  data.frame(
    model                  = nm,
    AIC                    = AIC(fits[[nm]]),
    p_zeroinflation        = testZeroInflation(sims[[nm]], plot = FALSE)$p.value,
    p_dispersion           = testDispersion(sims[[nm]], plot = FALSE)$p.value,
    var_Sample_ID          = getvar(vc, "Sample_ID"),
    var_Dilution_in_Sample = getvar(vc, "Dilution:Sample_ID")
  )
}))

model_checks_dil
write.csv(model_checks_dil, paste0(output_dir,"model_checks_dil.csv"), row.names = FALSE)

pdf(paste0(output_dir ,"dharma_checks_dil.pdf"), width = 10, height = 5)
for (nm in names(fits)) {
  plot(sims[[nm]], title = paste("DHARMa –", nm))
  plotResiduals(sims[[nm]], form = model.frame(fits[[nm]])$log10_vl_c,
                main = paste("Residuals vs log10_vl_c –", nm))
  testZeroInflation(sims[[nm]])
  testDispersion(sims[[nm]])
}
dev.off()







##### TESTING MODEL ASSUMPTIONS #####
testDispersion(fit.nb.res)


simulationOutput <- simulateResiduals(fittedModel = fit.nb.res, plot = T)

#Dispersion of the fitted model is not significant
testDispersion(simulationOutput)
testZeroInflation(simulationOutput)
testResiduals(simulationOutput)

#HOMOGENEITY OF VARIANCE IS MET FOR RANDOM EFFECTS
testCategorical(simulationOutput,df_res$Sample_ID)

###FIXED EFFECTS
plotResiduals(simulationOutput, df_res$method)
plotResiduals(simulationOutput, df_res$Dilution)

###RANDOM EFFECTS
plotResiduals(simulationOutput, df_res$Sample_ID)


##### TESTING NESTED MODEL ASSUMPTIONS #####
testDispersion(fit.nb.res_DilutionNested)

simulationOutput <- simulateResiduals(fittedModel = fit.nb.res_DilutionNested, plot = T)

testDispersion(simulationOutput)
testZeroInflation(simulationOutput)
testResiduals(simulationOutput)

#HOMOGENEITY OF VARIANCE IS NOT MET FOR SAMPLE IDs

testCategorical(simulationOutput,df_res$Sample_ID)
testCategorical(simulationOutput,df_res$Viral_load)

###FIXED EFFECTS

plotResiduals(simulationOutput, df_res$method)
plotResiduals(simulationOutput, df_res$Viral_load)


###RANDOM EFFECTS
plotResiduals(simulationOutput, df_res$Sample_ID)
plotResiduals(simulationOutput, df_res$Viral_load)













