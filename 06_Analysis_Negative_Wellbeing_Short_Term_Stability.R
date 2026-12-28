# ==============================================================================
# Meta-Analysis: Short-Term Stability in Negative Aspect of Well-Being
# Date: 2026-12-25
# Data: 06_Negative_Wellbeing_Short_Term_Stability_Clean.RData
# Name of data: datN (37 effect sizes)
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
load("06_Negative_Wellbeing_Short_Term_Stability_Clean.RData")


# 1. Construct the sampling covariance matrix ---------------------------------
rho <-mean(datNS_c$WBcorrij)
VN <- metafor::vcalc(
  vi = v_corradj,
  cluster = StudyID,
  subgroup = SampleID_correct,
  obs = ESID,
  data = datNS_c,
  rho = rho,
  checkpd = TRUE,
  nearpd = TRUE)


# 2. Fit three correlated and hierarchical effects (CHE) models ----------------

# 2.1. Model 1: Effect sizes nested within studies -----------------------------
CHE.modelN <- rma.mv(
  yi = corrdis_z,
  V = VN,
  data = datNS_c,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.modelN.robust <- robust(
  CHE.modelN,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.modelN.robust)

## Converting fisher z to r
fisherz2r(0.7450) 
lowerbound <- 0.7450-1.96*CHE.modelN.robust$se 
fisherz2r(lowerbound) 
upperbound <- 0.7450+1.96*CHE.modelN.robust$se
fisherz2r(upperbound)

# 2.2. Model 2: Effect sizes nested within samples -----------------------------
CHE.model2N <- rma.mv(
  yi = corrdis_z,
  V = VN,
  data = datNS_c,
  random = list(~ 1 | SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model2N.robust <- robust(
  CHE.model2N,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model2N.robust)

fisherz2r(0.7336) 
lowerbound <-0.7336-1.96*CHE.model2N.robust$se 
fisherz2r(lowerbound) 
upperbound <-0.7336+1.96*CHE.model2N.robust$se
fisherz2r(upperbound) 

# 2.3. Model 3: Effect sizes nested within samples within studies --------------
CHE.model3N <- rma.mv(
  yi = corrdis_z,
  V = VN,
  data = datNS_c,
  random = list(~ 1 | StudyID/SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model3N.robust <- robust(
  CHE.model3N,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model3N.robust)

fisherz2r(0.7440)
lowerbound <- 0.7440-1.96*CHE.model3N.robust$se 
fisherz2r(lowerbound)
upperbound <- 0.7440+1.96*CHE.model3N.robust$se
fisherz2r(upperbound) 

# Model 1 was selected for subsequent analyses.


# 3. Conduct moderator analyses ------------------------------------------------

# 3.1. Prepare moderator variables ---------------------------------------------
# Recode ethnicity into White, Non-White, and Not specified.
datNS_c <- datNS_c %>%
  mutate(
    Eth_r = case_when(
      Eth %in% c("White/European") ~ "White",
      Eth %in% c(
        "Asian", "Black", "Hispanic/Latin American",
        "Indigenous", "Middle Eastern", "Other"
      ) ~ "Non-White",
      Eth %in% c("Not specified") ~ "Not specified",
      TRUE ~ NA_character_))
datNS_c$Eth_r <- factor(
  datNS_c$Eth_r,
  levels = c("White", "Non-White", "Not specified"))
# Convert the measurement interval from years to months and mean-center it.
datNS_c$WBtitjM <- datNS_c$WBtitj * 12
datNS_c$WBtitj_centered <-
  datNS_c$WBtitjM - mean(datNS_c$WBtitjM, na.rm = TRUE)


# 3.2. Moderator analyses ------------------------------------------------------
CHE.model_m <- rma.mv(
  yi = corrdis_z,
  V = VN,
  data = datNS_c,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE,
  mods = ~ Female + Eth_r + BirthY +
    CNT_income + WBtitj_centered)
CHE.model1.mod <- robust(
  CHE.model_m,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model1.mod)


# 4. Publication bias  ---------------------------------------------------------

# 4.1. Funnel plot -------------------------------------------------------------
resN <- rma.mv(
  yi = corrdis_z,
  V = v_corradj,
  random = list(~ 1 | StudyID/ESID),
  data = datNS_c)
print(resN, digits = 3)
funnel(
  resN,
  xlab = "Effect Size (Fisher’s z score)",
  ylab = "Standard Error")

# 4.2. Egger's regression test -------------------------------------------------
res_EN <- rma.mv(
  yi = corrdis_z,
  V = v_corradj,
  mods = ~ sqrt(v_corradj),
  random = ~ 1 | StudyID/ESID/ESID,
  data = datNS_c)
summary(res_EN)

# 4.3. Precision-effect test (PET) and PEESE -----------------------------------
datNS_c$w_k <- 1 / datNS_c$v_corradj
petN <- lm(
  corrdis_z ~ sqrt(v_corradj),
  weights = w_k,
  data = datNS_c)
summary(petN)$coefficients
peeseN <- lm(
  corrdis_z ~ v_corradj,
  weights = w_k,
  data = datNS_c)
summary(peeseN)$coefficients


# 5. Examine study quality------------------------------------------------------
CHE.model_QN <- rma.mv(
  yi = corrdis_z,
  V = VN,
  data = datNS_c,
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
