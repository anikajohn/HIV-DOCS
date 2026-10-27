library(tidyverse)
library(data.table)
library(ggpubr)
library(rstatix)
library(DHARMa)
library(glmmTMB)
library(broom.mixed)



source("Stat_dataprep.R")

#or alternatively:
#dt_V1vsV2 = fread("stats_dataset_V1vsV2.tsv")
#dt_LLV = fread("stats_dataset_llv.tsv")


##############################
###### V1 vs V2 Analysis #####
##############################

dt_filt = dt_V1vsV2 %>% filter(!(Subtype %in% excluded_subtypes))

#Twist often gold standard
dt_filt$method <- factor(dt_filt$method, 
                         levels = c("Twist", "Agilent", "AmpliSeq", "InHouse"))

#B very common HIV subtype, well studied
dt_filt$Subtype <- factor(dt_filt$Subtype, 
                          levels = c("B", "A", "C", "CRF01_AE", "CRF02_AG", "G"))

#Rounding required by model assumptions
dt_filt$median_cov_round = round(dt_filt$median_cov)


#### Visualisation ####

# 1. Visualise effect

ggplot(dt_filt,aes(x=method, y=median_cov, fill = Batch)) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75),
             aes(color = Batch),
             alpha = 0.8)+
  geom_boxplot(alpha = 0.3) +
  scale_y_log10() +
  facet_wrap(vars(Subtype))


ggplot(dt_filt,aes(x=method, fill = Batch)) +
  geom_bar() +
  scale_y_log10() +
  facet_wrap(vars(Subtype))

ggplot(dt_filt,aes(x=Subtype, fill = Batch)) +
  geom_bar() +
  scale_y_log10() +
  facet_wrap(vars(method))


# 2. Visualise Zero-inflation

ggplot(dt_filt, aes(median_cov_round)) +
  geom_histogram() +
  facet_grid(Subtype ~ method, margins=TRUE, scales="free")


ggplot(dt_filt, aes(median_cov_round)) +
  geom_histogram() +
  facet_grid(Subtype ~ Batch, margins=TRUE, scales="free")

#==> zero-inflation is visible



#### MODELLING ZERO-INFLATION V1 vs V2 ###

#Is the effect of V1 vs V2 significant?

fit.nb.V1vsV2 <- glmmTMB(median_cov_round ~ method +
                    Subtype +
                    Batch +
                    method:Subtype +
                    Batch:Subtype+
                    (1 | Sample.No.) ,
                  data = dt_filt,
                  ziformula = ~ 1,
                  family = nbinom2)

summary(fit.nb.V1vsV2)

tidy_fit <- tidy(fit.nb.V1vsV2, effects = "fixed", conf.int = TRUE)
write.csv(tidy_fit, "fit_nb_V1vsV2_summary.csv", row.names = FALSE)


##### TESTING MODEL ASSUMPTIONS #####
testDispersion(fit.nb.V1vsV2)


simulationOutput <- simulateResiduals(fittedModel = fit.nb.V1vsV2, plot = T)

#Dispersion of the fitted model is not significant
testDispersion(simulationOutput)
testZeroInflation(simulationOutput)
testResiduals(simulationOutput)

#HOMOGENEITY OF VARIANCE IS MET FOR RANDOM EFFECTS
testCategorical(simulationOutput,dt_filt$Sample.No.)

###FIXED EFFECTS
plotResiduals(simulationOutput, dt_filt$method)
plotResiduals(simulationOutput, dt_filt$Subtype)
plotResiduals(simulationOutput, dt_filt$Batch)

###RANDOM EFFECTS
plotResiduals(simulationOutput, dt_filt$Sample.No.)




##############################
###### LLV Analysis #####
##############################

dt_filt = dt_LLV %>% filter(!(Subtype %in% excluded_subtypes))

#Twist often gold standard
dt_filt$method <- factor(dt_filt$method, 
                         levels = c("Twist", "Agilent", "AmpliSeq", "InHouse"))

#B very common HIV subtype, well studied
dt_filt$Subtype <- factor(dt_filt$Subtype, 
                          levels = c("B", "A", "C", "CRF01_AE", "CRF02_AG", "G"))

#Rounding required by model assumptions
dt_filt$median_cov_round = round(dt_filt$median_cov)


#### Visualisation ####

# 1. Visualise effect

ggplot(dt_filt,aes(x=method, y=median_cov, fill = Batch)) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75),
             aes(color = Batch),
             alpha = 0.8)+
  geom_boxplot(alpha = 0.3) +
  scale_y_log10() +
  facet_wrap(vars(Subtype))


ggplot(dt_filt,aes(x=method, fill = Batch)) +
  geom_bar() +
  scale_y_log10() +
  facet_wrap(vars(Subtype))

ggplot(dt_filt,aes(x=Subtype, fill = Batch)) +
  geom_bar() +
  scale_y_log10() +
  facet_wrap(vars(method))


# 2. Visualise Zero-inflation

ggplot(dt_filt, aes(median_cov_round)) +
  geom_histogram() +
  facet_grid(Subtype ~ method, margins=TRUE, scales="free")


ggplot(dt_filt, aes(median_cov_round)) +
  geom_histogram() +
  facet_grid(Subtype ~ Batch, margins=TRUE, scales="free")

#==> zero-inflation is visible





##### MODELLING ZERO-INFLATION LLV ####

fit.nb.llv <- glmmTMB(median_cov_round ~ method + 
                    Subtype +
                    ( 1 | Sample.No.),
                  data = dt_filt,
                  ziformula = ~ 1,
                  family = nbinom2)

summary(fit.nb.llv)

tidy_fit <- tidy(fit.nb.llv, effects = "fixed", conf.int = TRUE)
write.csv(tidy_fit, "fit_nb_llv_summary.csv", row.names = FALSE)



##### TESTING MODEL ASSUMPTIONS #####
testDispersion(fit.nb.llv)

simulationOutput <- simulateResiduals(fittedModel = fit.nb.llv, plot = T)

#Dispersion of the fitted model is not significant
testDispersion(simulationOutput)
testZeroInflation(simulationOutput)
testResiduals(simulationOutput)

#HOMOGENEITY OF VARIANCE IS MET FOR RANDOM EFFECTS
testCategorical(simulationOutput,dt_filt$Sample.No.)

###FIXED EFFECTS
plotResiduals(simulationOutput, dt_filt$method)
plotResiduals(simulationOutput, dt_filt$Subtype)
plotResiduals(simulationOutput, dt_filt$Batch)

###RANDOM EFFECTS
plotResiduals(simulationOutput, dt_filt$Sample.No.)





##### MODELLING ZERO-INFLATION LLV W/O Agilent ####

dt_filt_noAgilent = dt_filt |> filter(method != "Agilent")

fit.nb.llv.noagilent <- glmmTMB(median_cov_round ~ method + 
                        Subtype +
                        ( 1 | Sample.No.),
                      data = dt_filt_noAgilent,
                      ziformula = ~ 1,
                      family = nbinom2)

summary(fit.nb.llv.noagilent)

tidy_fit <- tidy(fit.nb.llv.noagilent, effects = "fixed", conf.int = TRUE)
write.csv(tidy_fit, "fit_nb_llv_noagilent_summary.csv", row.names = FALSE)



##### TESTING MODEL ASSUMPTIONS #####
testDispersion(fit.nb.llv.noagilent)

simulationOutput <- simulateResiduals(fittedModel = fit.nb.llv.noagilent, plot = T)

#Dispersion of the fitted model is not significant
testDispersion(simulationOutput)
testZeroInflation(simulationOutput)
testResiduals(simulationOutput)

#HOMOGENEITY OF VARIANCE IS MET FOR RANDOM EFFECTS
testCategorical(simulationOutput,dt_filt_noAgilent$Sample.No.)

###FIXED EFFECTS
plotResiduals(simulationOutput, dt_filt_noAgilent$method)
plotResiduals(simulationOutput, dt_filt_noAgilent$Subtype)
plotResiduals(simulationOutput, dt_filt_noAgilent$Batch)

###RANDOM EFFECTS
plotResiduals(simulationOutput, dt_filt_noAgilent$Sample.No.)



