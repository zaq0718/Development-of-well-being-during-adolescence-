# ==============================================================================
# Meta-Analysis: Long-Term Stability in Positive Aspects of Well-Being
# Date: 2026-12-25
# Data: 07_Positive_Wellbeing_Long_Term_Stability_Clean.RData
# Name of data: datPS_c (243 effect sizes)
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
load("07_Positive_Wellbeing_Long_Term_Stability_Clean.RData")


# 1. Construct the sampling covariance matrix ---------------------------------
rho <-mean(datPL_c$WBcorrij)
V <- metafor::vcalc(
  vi = v_corradj,
  cluster = StudyID,
  subgroup = SampleID_correct,
  obs = ESID,
  data = datPL_c,
  rho = rho,
  checkpd = TRUE,
  nearpd = TRUE)


# 2. Fit three correlated and hierarchical effects (CHE) models ----------------

# 2.1. Model 1: Effect sizes nested within studies -----------------------------
CHE.model <- rma.mv(
  yi = corrdis_z,
  V = V,
  data = datPL_c,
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
fisherz2r(0.6890) 
lowerbound <- 0.6890-1.96*CHE.model.robust$se 
fisherz2r(lowerbound) 
upperbound <- 0.6890+1.96*CHE.model.robust$se
fisherz2r(upperbound)

# 2.2. Model 2: Effect sizes nested within samples -----------------------------
CHE.model2 <- rma.mv(
  yi = corrdis_z,
  V = V,
  data = datPL_c,
  random = list(~ 1 | SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model2.robust <- robust(
  CHE.model2,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model2.robust)

fisherz2r(0.6905) 
lowerbound <-0.6905 -1.96*CHE.model2.robust$se 
fisherz2r(lowerbound) 
upperbound <-0.6905 +1.96*CHE.model2.robust$se
fisherz2r(upperbound) 

# 2.3. Model 3: Effect sizes nested within samples within studies --------------
CHE.model3 <- rma.mv(
  yi = corrdis_z,
  V = V,
  data = datPL_c,
  random = list(~ 1 | StudyID/SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model3.robust <- robust(
  CHE.model3,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model3.robust)

fisherz2r(0.6899)
lowerbound <- 0.6899-1.96*CHE.model3.robust$se 
fisherz2r(lowerbound)
upperbound <- 0.6899+1.96*CHE.model3.robust$se
fisherz2r(upperbound) 

# Model 2 was selected for subsequent analyses.


# 3. Age effects analyses-------------------------------------------------------

# 3.1. Linear effect -----------------------------------------------------------
CHE.model2_age <- rma.mv(yi = corrdis_z,
                         V = V,
                         data = datPL_c,
                         random = list(~ 1 |SampleID_correct/ESID),
                         method = "REML",
                         time = TRUE,
                         sparse = TRUE,
                         mods = ~ ageL) 
CHE.model2.age <- robust(CHE.model2_age, 
                         cluster = StudyID, 
                         clubSandwich = TRUE)
summary(CHE.model2.age)

# 3.2. Linear+ Quadratic effects -----------------------------------------------
CHE.model2_ageQ <- rma.mv(yi = corrdis_z,
                          V = V,
                          data = datPL_c,
                          random = list(~ 1 |SampleID_correct/ESID),
                          method = "REML",
                          time = TRUE,
                          sparse = TRUE,
                          mods = ~ ageL+ageQ) 
CHE.model2.ageQ <- robust(CHE.model2_ageQ , 
                          cluster = StudyID, 
                          clubSandwich = TRUE)
summary(CHE.model2.ageQ)

# 3.3. Linear+ Quadratic+ Cubic effects ----------------------------------------
CHE.model2_ageC <- rma.mv(yi = corrdis_z,
                          V = V,
                          data = datPL_c,
                          random = list(~ 1 |SampleID_correct/ESID),
                          method = "REML",
                          time = TRUE,
                          sparse = TRUE,
                          mods = ~ ageL+ageQ+ageC) 
CHE.model2.ageC <- robust(CHE.model2_ageC, 
                          cluster = StudyID, 
                          clubSandwich = TRUE)
summary(CHE.model2.ageC)

# 4. Conduct moderator analyses ------------------------------------------------

# 4.1. Prepare moderator variables ---------------------------------------------
# Recode ethnicity into White, Non-White, and Not specified.
datPL_c <- datPL_c %>%
  mutate(
    Eth_r = case_when(
      Eth %in% c("White/European") ~ "White",
      Eth %in% c(
        "Asian", "Black", "Hispanic/Latin American",
        "Indigenous", "Middle Eastern", "Other"
      ) ~ "Non-White",
      Eth %in% c("Not specified") ~ "Not specified",
      TRUE ~ NA_character_))
datPL_c$Eth_r <- factor(
  datPL_c$Eth_r,
  levels = c("White", "Non-White", "Not specified"))
datPL_c$WBtype <- factor(
  datPL_c$WBtype,
  levels = c(
    "Hedonic well-being",
    "Eudaimonic well-being",
    "Quality of life"))

datPL_c$WBtitj_centered <- datPL_c$WBtitj - mean(datPL_c$WBtitj, na.rm=TRUE)


# 4.2. Moderator analyses ------------------------------------------------------
CHE.model2_m <- rma.mv(
  yi = corrdis_z,
  V = V,
  data = datPL_c,
  random = list(~ 1 | SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE,
  mods = ~ Female + Eth_r + BirthY +
    CNT_income + WBtitj_centered + WBtype)
CHE.model2.mod <- robust(
  CHE.model2_m,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model2.mod)


# 5. Publication bias  ---------------------------------------------------------

# 5.1. Funnel plot -------------------------------------------------------------
res <- rma.mv(
  yi = corrdis_z,
  V = v_corradj,
  random = list(~ 1 | SampleID_correct/ESID),
  data = datPL_c)
print(res, digits = 3)
funnel(
  res,
  xlab = "Effect Size (Fisher’s z score)",
  ylab = "Standard Error")

# 5.2. Egger's regression test -------------------------------------------------
res_E <- rma.mv(
  yi = corrdis_z,
  V = v_corradj,
  mods = ~ sqrt(v_corradj),
  random = ~ 1 | SampleID_correct/ESID,
  data = datPL_c)
summary(res_E)

# 5.3. Precision-effect test (PET) and PEESE -----------------------------------
datPL_c$w_k <- 1 / datPL_c$v_corradj
pet <- lm(
  corrdis_z ~ sqrt(v_corradj),
  weights = w_k,
  data = datPL_c)
summary(pet)$coefficients
peese <- lm(
  corrdis_z ~ v_corradj,
  weights = w_k,
  data = datPL_c)
summary(peese)$coefficients


# 6. Examine study quality------------------------------------------------------
CHE.model_Q <- rma.mv(
  yi = corrdis_z,
  V = V,
  data = datPL_c,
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


# 7. Subgroup analyses of life satisfaction ------------------------------------

# 7.1. Fitting data in Model 2 -------------------------------------------------
datLS <- datPL_c %>%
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

fisherz2r(0.7118) 
lowerbound <- 0.7118-1.96*CHE.modelLS$se 
fisherz2r(lowerbound) 
upperbound <- 0.7118+1.96*CHE.modelLS$se
fisherz2r(upperbound) 

# 7.2. Age effects analyses ----------------------------------------------------
## Linear effect
CHE.model_ageLS <- rma.mv(yi = corrdis_z,
                          V = VLS,
                          data = datLS,
                          random =list(~ 1 | SampleID_correct/ESID),
                          method = "REML",
                          time = TRUE,
                          sparse = TRUE,
                          mods = ~ ageL) 
CHE.model1.ageLS <- robust(CHE.model_ageLS, 
                           cluster = StudyID, 
                           clubSandwich = TRUE)
summary(CHE.model1.ageLS)

## Linear+ Quadratic effects
CHE.model_ageQLS <- rma.mv(yi = corrdis_z,
                           V = VLS,
                           data = datLS,
                           random = list(~ 1 | SampleID_correct/ESID),
                           method = "REML",
                           time = TRUE,
                           sparse = TRUE,
                           mods = ~ ageL+ageQ) 
CHE.model1.ageQLS <- robust(CHE.model_ageQLS, 
                            cluster = StudyID, 
                            clubSandwich = TRUE)
summary(CHE.model1.ageQLS)

## Linear+ Quadratic+ Cubic effects
CHE.model_ageCLS<- rma.mv(yi = corrdis_z,
                          V = VLS,
                          data = datLS,
                          random =list(~ 1 | SampleID_correct/ESID),
                          method = "REML",
                          time = TRUE,
                          sparse = TRUE,
                          mods = ~ ageL+ageQ+ageC) 
CHE.model1.ageCLS <- robust(CHE.model_ageCLS, 
                            cluster = StudyID, 
                            clubSandwich = TRUE)
summary(CHE.model1.ageCLS)

# 7.3. Moderator analyses ------------------------------------------------------
CHE.model2_mLS <- rma.mv(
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
  CHE.model2_mLS,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model2.modLS)


# 8. Conduct subgroup analyses of positive affect ------------------------------

# 8.1. Fitting data in Model 2--------------------------------------------------
datPA <- datPL_c %>%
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

# One sampling variance is 0, replacING 0.0001 for this sampling variance.
zero_idx <- which(diag(VP) == 0)
diag(VP)[zero_idx] <- 0.0001
summary(diag(VP))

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

fisherz2r(0.3932)
lowerbound <- 0.3932-1.96*CHE.modelP$se 
fisherz2r(lowerbound) 
upperbound <- 0.3932+1.96*CHE.modelP $se
fisherz2r(upperbound) 

# 8.2. Age effects analyses ----------------------------------------------------
## Linear effect
CHE.model_ageP <- rma.mv(yi = corrdis_z,
                          V = VP,
                          data = datPA,
                          random =list(~ 1 | SampleID_correct/ESID),
                          method = "REML",
                          time = TRUE,
                          sparse = TRUE,
                          mods = ~ ageL) 
CHE.model2.ageP <- robust(CHE.model_ageP, 
                           cluster = StudyID, 
                           clubSandwich = TRUE)
summary(CHE.model2.ageP)

## Linear+ Quadratic effects
CHE.model_ageQP <- rma.mv(yi = corrdis_z,
                           V = VP,
                           data = datPA,
                           random = list(~ 1 | SampleID_correct/ESID),
                           method = "REML",
                           time = TRUE,
                           sparse = TRUE,
                           mods = ~ ageL+ageQ) 
CHE.model2.ageQP <- robust(CHE.model_ageQP, 
                            cluster = StudyID, 
                            clubSandwich = TRUE)
summary(CHE.model2.ageQP)

## Linear+ Quadratic+ Cubic effects
CHE.model_ageQP <- rma.mv(yi = corrdis_z,
                           V = VP,
                           data = datPA,
                           random = list(~ 1 | SampleID_correct/ESID),
                           method = "REML",
                           time = TRUE,
                           sparse = TRUE,
                           mods = ~ ageL+ageQ+ageC) 
CHE.model1.ageQP <- robust(CHE.model_ageQP, 
                            cluster = StudyID, 
                            clubSandwich = TRUE)
summary(CHE.model1.ageQP)

# 8.2. Moderator analyses ------------------------------------------------------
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
