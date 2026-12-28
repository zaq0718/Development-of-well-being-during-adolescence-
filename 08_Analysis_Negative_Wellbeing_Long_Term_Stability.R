# ==============================================================================
# Meta-Analysis: Long-Term Stability in Positive Aspects of Well-Being
# Date: 2026-12-25
# Data: 08_Negative_Wellbeing_Long_Term_Stability_Clean.RData
# Name of data: datNL_c (50 effect sizes)
# ==============================================================================
# Information for key variables
# Study characteristics
# StudyID           : Study identifier
# SampleID_correct  : Sample identifier
# ESID              : Effect size identifier
# Author            : Author(s) of the study
# Year.x            : Publication year
# Sample characteristics
# Size              : Sample size
# Mage              : Mean age of participants
# BirthY            : birth year of participants
# Eth               : Ethnicity
# Female            : Proportion of female participants
# CNT_income        : Country income classification based on World Bank
# Well-being characteristics
# WBtype            : Type of well-being
#                     Hedonic well-being
#                     Eudaimonic well-being
#                     Quality of life
# HedMeasure        : Type of hedonic well-being measure
#                     0 = Life satisfaction
#                     1 = Positive affect
# WBcorrij          : Correlation between two time points of well-being measure
# WBtitj            : Time length in years
# Study quality 
# GR_mean           : Mean quality of general reporting 
# QRD_mean          : Mean quality of data reporting
# QDA_mean          : Mean quality of data analyses
# Age function      : Centered age at 13.30
# ageL              : Linear age effect
# ageQ              : Quadratic age effect
# ageC              : Cubic age effect
# Effect size information
# corrdis_z         : Transformed correlation based on Fisher's z transformation
# v_corradj         : Sampling variance of the effect size based on Fisher's z transformation
# ==============================================================================
# Analysis overview
#   0. Load packages and data
#   1. Construct the sampling covariance matrix
#   2. Fit three correlated and hierarchical effects (CHE) models
#   3. Moderator analyses
#   4. Publication bias
#   5. Examine study quality 
#   6. Subgroup analyses of life satisfaction
#   7. Subgroup analyses of positive affect
# ==============================================================================


# 0. Load packages and data ----------------------------------------------------
library(dplyr)
library(metafor)
library(meta)
library(clubSandwich)
load("08_Negative_Wellbeing_Long_Term_Stability_Clean.RData")


# 1. Construct the sampling covariance matrix ---------------------------------
rhoN <-mean(datNL_c$WBcorrij)
VN <- metafor::vcalc(
  vi = v_corradj,
  cluster = StudyID,
  subgroup = SampleID_correct,
  obs = ESID,
  data = datNL_c,
  rho = rhoN,
  checkpd = TRUE,
  nearpd = TRUE)


# 2. Fit three correlated and hierarchical effects (CHE) models ----------------

# 2.1. Model 1: Effect sizes nested within studies -----------------------------
CHE.modelN <- rma.mv(
  yi = corrdis_z,
  V = VN,
  data = datNL_c,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model.robustN <- robust(
  CHE.modelN,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model.robustN)

## Converting fisher z to r
fisherz2r(0.5626) 
lowerbound <- 0.5626-1.96*CHE.model.robustN$se 
fisherz2r(lowerbound) 
upperbound <- 0.5626+1.96*CHE.model.robustN$se
fisherz2r(upperbound)

# 2.2. Model 2: Effect sizes nested within samples -----------------------------
CHE.model2N <- rma.mv(
  yi = corrdis_z,
  V = VN,
  data = datNL_c,
  random = list(~ 1 | SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model2.robustN <- robust(
  CHE.model2N,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model2.robustN)

fisherz2r(0.5766) 
lowerbound <- 0.5766-1.96*CHE.model2.robustN$se 
fisherz2r(lowerbound) 
upperbound <- 0.5766+1.96*CHE.model2.robustN$se
fisherz2r(upperbound) 

# 2.3. Model 3: Effect sizes nested within samples within studies --------------
CHE.model3N <- rma.mv(
  yi = corrdis_z,
  V = VN,
  data = datNL_c,
  random = list(~ 1 | StudyID/SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model3.robustN <- robust(
  CHE.model3N,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model3.robustN)

fisherz2r(0.5626)
lowerbound <- 0.5626-1.96*CHE.model3.robustN$se 
fisherz2r(lowerbound)
upperbound <- 0.5626+1.96*CHE.model3.robustN$se
fisherz2r(upperbound) 

# Model 1 was selected for subsequent analyses.


# 3. Age effects analyses-------------------------------------------------------

# 3.1. Linear effect -----------------------------------------------------------
CHE.model1_ageN <- rma.mv(yi = corrdis_z,
                         V = VN,
                         data = datNL_c,
                         random = list(~ 1 |StudyID/ESID),
                         method = "REML",
                         time = TRUE,
                         sparse = TRUE,
                         mods = ~ ageL) 
CHE.model1.ageN <- robust(CHE.model1_ageN, 
                         cluster = StudyID, 
                         clubSandwich = TRUE)
summary(CHE.model1.ageN)

# 3.2. Linear+ Quadratic effects -----------------------------------------------
CHE.model1_ageQN <- rma.mv(yi = corrdis_z,
                          V = VN,
                          data = datNL_c,
                          random = list(~ 1 | StudyID/ESID),
                          method = "REML",
                          time = TRUE,
                          sparse = TRUE,
                          mods = ~ ageL+ageQ) 
CHE.model1.ageQN <- robust(CHE.model1_ageQN , 
                          cluster = StudyID, 
                          clubSandwich = TRUE)
summary(CHE.model1.ageQN)

# 3.3. Linear+ Quadratic+ Cubic effects ----------------------------------------
CHE.model1_ageCN <- rma.mv(yi = corrdis_z,
                          V = VN,
                          data = datNL_c,
                          random = list(~ 1 | StudyID/ESID),
                          method = "REML",
                          time = TRUE,
                          sparse = TRUE,
                          mods = ~ ageL+ageQ+ageC) 
CHE.model1.ageCN <- robust(CHE.model1_ageCN, 
                          cluster = StudyID, 
                          clubSandwich = TRUE)
summary(CHE.model1.ageCN)

# 4. Conduct moderator analyses ------------------------------------------------

# 4.1. Prepare moderator variables ---------------------------------------------
# Recode ethnicity into White, Non-White, and Not specified.
datNL_c <- datNL_c %>%
  mutate(
    Eth_r = case_when(
      Eth %in% c("White/European") ~ "White",
      Eth %in% c(
        "Asian", "Black", "Hispanic/Latin American",
        "Indigenous", "Middle Eastern", "Other"
      ) ~ "Non-White",
      Eth %in% c("Not specified") ~ "Not specified",
      TRUE ~ NA_character_))
datNL_c$Eth_r <- factor(
  datNL_c$Eth_r,
  levels = c("White", "Non-White", "Not specified"))
datNL_c$WBtitj_centered <- datNL_c$WBtitj - mean(datNL_c$WBtitj, na.rm=TRUE)

# 4.2. Moderator analyses ------------------------------------------------------
CHE.model1_m <- rma.mv(
  yi = corrdis_z,
  V = VN,
  data = datNL_c,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE,
  mods = ~ Female + Eth_r + BirthY +
    CNT_income + WBtitj_centered)
CHE.model1.mod <- robust(
  CHE.model1_m,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model1.mod)


# 5. Publication bias  ---------------------------------------------------------

# 5.1. Funnel plot -------------------------------------------------------------
resN <- rma.mv(
  yi = corrdis_z,
  V = v_corradj,
  random = list(~ 1 | StudyID/ESID),
  data = datNL_c)
print(resN, digits = 3)
funnel(
  resN,
  xlab = "Effect Size (Fisher’s z score)",
  ylab = "Standard Error")

# 5.2. Egger's regression test -------------------------------------------------
res_EN <- rma.mv(
  yi = corrdis_z,
  V = v_corradj,
  mods = ~ sqrt(v_corradj),
  random = ~ 1 | StudyID/ESID,
  data = datNL_c)
summary(res_EN)

# 5.3. Precision-effect test (PET) and PEESE -----------------------------------
datNL_c$w_k <- 1 / datNL_c$v_corradj
petN <- lm(
  corrdis_z ~ sqrt(v_corradj),
  weights = w_k,
  data = datNL_c)
summary(petN)$coefficients
peeseN <- lm(
  corrdis_z ~ v_corradj,
  weights = w_k,
  data = datNL_c)
summary(peeseN)$coefficients


# 6. Examine study quality------------------------------------------------------
CHE.model_QN <- rma.mv(
  yi = corrdis_z,
  V = VN,
  data = datNL_c,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE,
  mods = ~ GR_mean + QRD_mean + QDA_mean)
CHE.model1.modqN <- robust(
  CHE.model_QN,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model1.modqN)


# End of script ----------------------------------------------------------------
