# ==============================================================================
# Meta-Analysis: Short-Term Stability in Positive Aspects of Well-Being
# Date: 2026-12-25
# Data: 05_Positive_Wellbeing_Short_Term_Stability_Clean.RData
# Name of data: datPS_c (91 effect sizes)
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
load("05_Positive_Wellbeing_Short_Term_Stability_Clean.RData")


# 1. Construct the sampling covariance matrix ---------------------------------
rho <-mean(datPS_c$WBcorrij)
V <- metafor::vcalc(
  vi = v_corradj,
  cluster = StudyID,
  subgroup = SampleID_correct,
  obs = ESID,
  data = datPS_c,
  rho = rho,
  checkpd = TRUE,
  nearpd = TRUE)


# 2. Fit three correlated and hierarchical effects (CHE) models ----------------

# 2.1. Model 1: Effect sizes nested within studies -----------------------------
CHE.model <- rma.mv(
  yi = corrdis_z,
  V = V,
  data = datPS_c,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model.robust <- robust(
  CHE.model,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model.robust)

## Converting fisher z to r
fisherz2r(0.8339) 
lowerbound <- 0.8339-1.96*CHE.model.robust$se 
fisherz2r(lowerbound) 
upperbound <- 0.8339+1.96*CHE.model.robust$se
fisherz2r(upperbound)

# 2.2. Model 2: Effect sizes nested within samples -----------------------------
CHE.model2 <- rma.mv(
  yi = corrdis_z,
  V = V,
  data = datPS_c,
  random = list(~ 1 | SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model2.robust <- robust(
  CHE.model2,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model2.robust)

fisherz2r(0.8615) 
lowerbound <-0.8615 -1.96*CHE.model2.robust$se 
fisherz2r(lowerbound) 
upperbound <-0.8615 +1.96*CHE.model2.robust$se
fisherz2r(upperbound) 

# 2.3. Model 3: Effect sizes nested within samples within studies --------------
CHE.model3 <- rma.mv(
  yi = corrdis_z,
  V = V,
  data = datPS_c,
  random = list(~ 1 | StudyID/SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model3.robust <- robust(
  CHE.model3,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model3.robust)

fisherz2r(0.8524)
lowerbound <- 0.8524-1.96*CHE.model3.robust$se 
fisherz2r(lowerbound)
upperbound <- 0.8524+1.96*CHE.model3.robust$se
fisherz2r(upperbound) 

# Model 2 was selected for subsequent analyses.


# 3. Conduct moderator analyses ------------------------------------------------

# 3.1. Prepare moderator variables ---------------------------------------------
# Recode ethnicity into White, Non-White, and Not specified.
datPS_c <- datPS_c %>%
  mutate(
    Eth_r = case_when(
      Eth %in% c("White/European") ~ "White",
      Eth %in% c(
        "Asian", "Black", "Hispanic/Latin American",
        "Indigenous", "Middle Eastern", "Other"
      ) ~ "Non-White",
      Eth %in% c("Not specified") ~ "Not specified",
      TRUE ~ NA_character_))
datPS_c$Eth_r <- factor(
  datPS_c$Eth_r,
  levels = c("White", "Non-White", "Not specified"))
datPS_c$WBtype <- factor(
  datPS_c$WBtype,
  levels = c(
    "Hedonic well-being",
    "Eudaimonic well-being",
    "Quality of life"))

# Convert the measurement interval from years to months and mean-center it.
datPS_c$WBtitjM <- datPS_c$WBtitj * 12
datPS_c$WBtitj_centered <-
  datPS_c$WBtitjM - mean(datPS_c$WBtitjM, na.rm = TRUE)


# 3.2. Moderator analyses ------------------------------------------------------
CHE.model_m <- rma.mv(
  yi = corrdis_z,
  V = V,
  data = datPS_c,
  random = list(~ 1 | SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE,
  mods = ~ Female + Eth_r + BirthY +
    CNT_income + WBtitj_centered + WBtype)
CHE.model2.mod <- robust(
  CHE.model_m,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model2.mod)


# 4. Publication bias  ---------------------------------------------------------

# 4.1. Funnel plot -------------------------------------------------------------
res <- rma.mv(
  yi = corrdis_z,
  V = v_corradj,
  random = list(~ 1 | SampleID_correct/ESID),
  data = datPS_c)
print(res, digits = 3)
funnel(
  res,
  xlab = "Effect Size (Fisher’s z score)",
  ylab = "Standard Error")

# 4.2. Egger's regression test -------------------------------------------------
res_E <- rma.mv(
  yi = corrdis_z,
  V = v_corradj,
  mods = ~ sqrt(v_corradj),
  random = ~ 1 | SampleID_correct/ESID,
  data = datPS_c)
summary(res_E)

# 4.3. Precision-effect test (PET) and PEESE -----------------------------------
datPS_c$w_k <- 1 / datPS_c$v_corradj
pet <- lm(
  corrdis_z ~ sqrt(v_corradj),
  weights = w_k,
  data = datPS_c)
summary(pet)$coefficients
peese <- lm(
  corrdis_z ~ v_corradj,
  weights = w_k,
  data = datPS_c)
summary(peese)$coefficients


# 5. Examine study quality------------------------------------------------------
CHE.model_Q <- rma.mv(
  yi = corrdis_z,
  V = V,
  data = datPS_c,
  random = list(~ 1 | SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE,
  mods = ~ GR_mean + QRD_mean + QDA_mean)
CHE.model1.modq <- robust(
  CHE.model_Q,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model1.modq)


# 6. Subgroup analyses of life satisfaction ------------------------------------

# 6.1. Fitting data in Model 2 -------------------------------------------------
datLS <- datPS_c %>%
  filter(HedMeasure == 0)
rhoLS <- mean(datLS$WBcorrij, na.rm = TRUE)
VLS <- metafor::vcalc(
  vi = v_corradj,
  cluster = StudyID,
  subgroup = SampleID_correct,
  obs = ESID,
  data = datLS,
  rho = rhoLS,
  checkpd = TRUE,
  nearpd = TRUE)
CHE.modelLS <- rma.mv(
  yi = corrdis_z,
  V = VLS,
  data = datLS,
  random = list(~ 1 | SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.modelLS.robust <- robust(
  CHE.modelLS,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.modelLS.robust)

fisherz2r(0.8496) 
lowerbound <- 0.8496 -1.96*CHE.modelLS$se 
fisherz2r(lowerbound) 
upperbound <- 0.8496+1.96*CHE.modelLS$se
fisherz2r(upperbound) 

# 6.2. Moderator analyses ------------------------------------------------------
CHE.model_mLS <- rma.mv(
  yi = corrdis_z,
  V = VLS,
  data = datLS,
  random = list(~ 1 | SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE,
  mods = ~ Female + Eth_r + BirthY +
    CNT_income + WBtitj_centered)
CHE.model2.modLS <- robust(
  CHE.model_mLS,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model2.modLS)


# 7. Conduct subgroup analyses of positive affect ------------------------------

# 7.1. Fitting data in Model 2--------------------------------------------------
datPA <- datPS_c %>%
  filter(HedMeasure == 1)
rhoPA <- mean(datPA$WBcorrij, na.rm = TRUE)
VP <- metafor::vcalc(
  vi = corrdis_z,
  cluster = StudyID,
  subgroup = SampleID_correct,
  obs = ESID,
  data = datPA,
  rho = rhoPA,
  checkpd = TRUE,
  nearpd = TRUE)
CHE.modelP <- rma.mv(
  yi = corrdis_z,
  V = VP,
  data = datPA,
  random = list(~ 1 | SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.modelP.robust <- robust(
  CHE.modelP,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.modelP.robust)

fisherz2r( 0.7156)
lowerbound <- 0.7156 -1.96*CHE.modelP$se 
fisherz2r(lowerbound) 
upperbound <-  0.7156 +1.96*CHE.modelP $se
fisherz2r(upperbound) 


# 7.2. Moderator analyses ------------------------------------------------------
CHE.model2.m<- rma.mv(yi = corrdis_z,
                      V = VP,
                      data =datPA,
                      random = list(~ 1 |SampleID_correct/ESID),
                      method = "REML",
                      time = TRUE,
                      sparse = TRUE,
                      mods = ~ Female+BirthY+
                        CNT_income+ WBtitj_centered)
CHE.model2.mP<- robust(CHE.model2.m, 
                       cluster = StudyID, 
                       clubSandwich = TRUE)
summary(CHE.model2.mP)


# End of script ----------------------------------------------------------------
