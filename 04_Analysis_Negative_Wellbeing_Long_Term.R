# ==============================================================================
# Meta-Analysis: Long-Term Changes in Negative Aspect of Well-Being
# Date: 2026-12-25
# Data: 04_Negative_Wellbeing_Long_Term_Clean.RData
# Name of data: datPL_c (48 effect sizes)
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
# Age function      : Centered age at 13.58
# ageL              : Linear age effect
# ageQ              : Quadratic age effect
# ageC              : Cubic age effect
# Effect size information
# es_dyear          : Annualized standardized mean change
# v_dyear           : Annualized sampling variance 
# ==============================================================================
# Analysis overview
#   0. Load packages and data
#   1. Construct the sampling covariance matrix
#   2. Fit three correlated and hierarchical effects (CHE) models
#   3. Age effects analyses
#   4. Moderator analyses
#   5. Publication bias
#   6. Examine study quality 
#   7. Subgroup analyses of life satisfaction
#   8. Subgroup analyses of positive affect
# ==============================================================================


# 0. Load packages and data ----------------------------------------------------
library(dplyr)
library(metafor)
library(meta)
library(clubSandwich)
load("04_Negative_Wellbeing_Long_Term_Clean.RData")


# 1. Construct the sampling covariance matrix ---------------------------------
rho <- mean(datNL_c$WBcorrij, na.rm = TRUE)
V <- metafor::vcalc(
  vi = v_dyear,
  cluster = StudyID,
  subgroup = SampleID_correct,
  obs = ESID,
  data = datNL_c,
  rho = rho,
  checkpd = TRUE,
  nearpd = TRUE)


# 2. Fit three correlated and hierarchical effects (CHE) models ----------------

# 2.1. Model 1: Effect sizes nested within studies -----------------------------
CHE.modelN <- rma.mv(
  yi = es_dyear,
  V = V,
  data = datNL_c,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.modelN.robust <- robust(
  CHE.modelN,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.modelN.robust)

# 2.2. Model 2: Effect sizes nested within samples -----------------------------
CHE.model2N <- rma.mv(
  yi = es_dyear,
  V = V,
  data = datNL_c,
  random = list(~ 1 | SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model2N.robust <- robust(
  CHE.model2N,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model2N.robust)

# 2.3. Model 3: Effect sizes nested within samples within studies --------------
CHE.model3N <- rma.mv(
  yi = es_dyear,
  V = V,
  data = datNL_c,
  random = list(~ 1 | StudyID/SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model3N.robust <- robust(
  CHE.model3N,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model3N.robust)

# Model 3 was selected for subsequent analyses.


# 3. Age effects analyses-------------------------------------------------------

# 3.1. Linear effect -----------------------------------------------------------
CHE.model_ageN <- rma.mv(yi = es_dyear,
                        V = V,
                        data = datNL_c,
                        random =list(~ 1 |StudyID/SampleID_correct/ESID),
                        method = "REML",
                        time = TRUE,
                        sparse = TRUE,
                        mods = ~ ageL) 
CHE.model1.ageN <- robust(CHE.model_ageN, 
                         cluster = StudyID, 
                         clubSandwich = TRUE)
summary(CHE.model1.ageN)

# 3.2. Linear+ Quadratic effects -----------------------------------------------
CHE.model_ageQN <- rma.mv(yi = es_dyear,
                         V = V,
                         data = datNL_c,
                         random = list(~ 1 |StudyID/SampleID_correct/ESID),
                         method = "REML",
                         time = TRUE,
                         sparse = TRUE,
                         mods = ~ ageL+ageQ) 
CHE.model1.ageQN <- robust(CHE.model_ageQN, 
                          cluster = StudyID, 
                          clubSandwich = TRUE)
summary(CHE.model1.ageQN)

# 3.3. Linear+ Quadratic+ Cubic effects --------------------------------------------
CHE.model_ageCN <- rma.mv(yi = es_dyear,
                        V = V,
                        data = datNL_c,
                        random =list(~ 1 |StudyID/SampleID_correct/ESID),
                        method = "REML",
                        time = TRUE,
                        sparse = TRUE,
                        mods = ~ ageL+ageQ+ageC) 
CHE.model1.ageCN <- robust(CHE.model_ageCN, 
                          cluster = StudyID, 
                          clubSandwich = TRUE)
summary(CHE.model1.ageCN)

# 3. Conduct moderator analyses -----------------------------------------------

# 3.1. Prepare moderator variables --------------------------------------------
# Recode ethnicity into White, Non-White, and Not specified.
datNL_c<- datNL_c %>%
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

# Combine lower-middle-income and upper-middle-income countries because
# the former category contains only five cases.
datNL_c <- datNL_c %>%
  mutate(
    CNT_income = case_when(
      CNT_income == "Lower middle income" ~ "Upper middle income",
      TRUE ~ as.character(CNT_income)
    ),
    CNT_income = factor(CNT_income))

datNL_c$WBtitj_centered <- datNL_c$WBtitj - mean(datNL_c$WBtitj, na.rm=TRUE)

# 3.2. Moderator analyses ------------------------------------------------------
CHE.model_mN <- rma.mv(
  yi = es_dyear,
  V = V,
  data = datNL_c,
  random = list(~ 1 |StudyID/SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE,
  mods = ~ Female + Eth_r + BirthY +
    CNT_income + WBtitj_centered + WBtype)
CHE.model1.modN <- robust(
  CHE.model_mN,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model1.modN)


# 4. Publication bias  ---------------------------------------------------------

# 4.1. Funnel plot -------------------------------------------------------------
resN <- rma.mv(
  yi = es_dyear,
  V = v_dyear,
  random = list(~ 1 |StudyID/SampleID_correct/ESID),
  data = datNL_c)
print(resN, digits = 3)
funnel(
  resN,
  xlab = "Effect Size (d)",
  ylab = "Standard Error")

# 4.2. Egger's regression test ------------------------------------------------
resN_E <- rma.mv(
  yi = es_dyear,
  V = v_dyear,
  mods = ~ sqrt(v_dyear),
  random = ~ 1 |StudyID/SampleID_correct/ESID,
  data = datNL_c)
summary(resN_E)

# 4.3. Precision-effect test (PET) and PEESE ----------------------------------
datNL_c$w_k <- 1 / datNL_c$v_dyear
pet <- lm(
  es_dyear ~ sqrt(v_dyear),
  weights = w_k,
  data = datNL_c)
summary(pet)$coefficients
peese <- lm(
  es_dyear ~ v_dyear,
  weights = w_k,
  data = datNL_c)
summary(peese)$coefficients


# 5. Examine study quality------------------------------------------------------
CHE.modelN_Q <- rma.mv(
  yi = es_dyear,
  V = V,
  data = datNL_c,
  random = list(~ 1 |StudyID/SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE,
  mods = ~ GR_mean + QRD_mean + QDA_mean)
CHE.model1.modNq <- robust(
  CHE.modelN_Q,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model1.modNq)


# End of script ----------------------------------------------------------------
