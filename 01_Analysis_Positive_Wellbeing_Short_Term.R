# ==============================================================================
# Meta-Analysis: Short-Term Changes in Positive Aspects of Well-Being
# Date: 2026-12-25
# Data: 01_Positive_Wellbeing_Short_Term_Clean.RData
# Name of data: datP_c (164 effect sizes)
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
# es_d              : Standardized mean change (d)
# v_d               : Sampling variance of the effect size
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
load("01_Positive_Wellbeing_Short_Term_Clean.RData")


# 1. Construct the sampling covariance matrix ---------------------------------
rho <- mean(datP_c$WBcorrij, na.rm = TRUE)
V <- metafor::vcalc(
  vi = v_d,
  cluster = StudyID,
  subgroup = SampleID_correct,
  obs = ESID,
  data = datP_c,
  rho = rho,
  checkpd = TRUE,
  nearpd = TRUE)


# 2. Fit three correlated and hierarchical effects (CHE) models ----------------

# 2.1. Model 1: Effect sizes nested within studies -----------------------------
CHE.model <- rma.mv(
  yi = es_d,
  V = V,
  data = datP_c,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model.robust <- robust(
  CHE.model,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model.robust)

# 2.2. Model 2: Effect sizes nested within samples -----------------------------
CHE.model2 <- rma.mv(
  yi = es_d,
  V = V,
  data = datP_c,
  random = list(~ 1 | SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model2.robust <- robust(
  CHE.model2,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model2.robust)

# 2.3. Model 3: Effect sizes nested within samples within studies --------------
CHE.model3 <- rma.mv(
  yi = es_d,
  V = V,
  data = datP_c,
  random = list(~ 1 | StudyID/SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model3.robust <- robust(
  CHE.model3,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model3.robust)

# Model 1 was selected for subsequent analyses.


# 3. Conduct moderator analyses ------------------------------------------------

# 3.1. Prepare moderator variables ---------------------------------------------
# Recode ethnicity into White, Non-White, and Not specified.
datP_c <- datP_c %>%
  mutate(
    Eth_r = case_when(
      Eth %in% c("White/European") ~ "White",
      Eth %in% c(
        "Asian", "Black", "Hispanic/Latin American",
        "Indigenous", "Middle Eastern", "Other"
      ) ~ "Non-White",
      Eth %in% c("Not specified") ~ "Not specified",
      TRUE ~ NA_character_))
datP_c$Eth_r <- factor(
  datP_c$Eth_r,
  levels = c("White", "Non-White", "Not specified"))

# Combine lower-middle-income and upper-middle-income countries because
# the former category contains only five cases.
datP_c <- datP_c %>%
  mutate(
    CNT_income = case_when(
      CNT_income == "Lower middle income" ~ "Upper middle income",
      TRUE ~ as.character(CNT_income)
    ),
    CNT_income = factor(CNT_income))

datP_c$WBtype <- factor(
  datP_c$WBtype,
  levels = c(
    "Hedonic well-being",
    "Eudaimonic well-being",
    "Quality of life"))

# Convert the measurement interval from years to months and mean-center it.
datP_c$WBtitjM <- datP_c$WBtitj * 12
datP_c$WBtitjM_centered <-
  datP_c$WBtitjM - mean(datP_c$WBtitjM, na.rm = TRUE)


# 3.2. Moderator analyses ------------------------------------------------------
CHE.model_m <- rma.mv(
  yi = es_d,
  V = V,
  data = datP_c,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE,
  mods = ~ Female + Eth_r + BirthY +
    CNT_income + WBtitjM_centered + WBtype)
CHE.model1.mod <- robust(
  CHE.model_m,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model1.mod)


# 4. Publication bias  ---------------------------------------------------------

# 4.1. Funnel plot -------------------------------------------------------------
res <- rma.mv(
  yi = es_d,
  V = v_d,
  random = list(~ 1 | StudyID/ESID),
  data = datP_c)
print(res, digits = 3)
funnel(
  res,
  xlab = "Effect Size (d)",
  ylab = "Standard Error")

# 4.2. Egger's regression test -------------------------------------------------
res_E <- rma.mv(
  yi = es_d,
  V = v_d,
  mods = ~ sqrt(v_d),
  random = ~ 1 | StudyID/ESID,
  data = datP_c)
summary(res_E)

# 4.3. Precision-effect test (PET) and PEESE -----------------------------------
datP_c$w_k <- 1 / datP_c$v_d
pet <- lm(
  es_d ~ sqrt(v_d),
  weights = w_k,
  data = datP_c)
summary(pet)$coefficients
peese <- lm(
  es_d ~ v_d,
  weights = w_k,
  data = datP_c)
summary(peese)$coefficients


# 5. Examine study quality------------------------------------------------------
CHE.model_Q <- rma.mv(
  yi = es_d,
  V = V,
  data = datP_c,
  random = list(~ 1 | StudyID/ESID),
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

# 6.1. Fitting data in Model 1 -------------------------------------------------
datLS <- datP_c %>%
  filter(HedMeasure == 0)
rhoLS <- mean(datLS$WBcorrij, na.rm = TRUE)
VLS <- metafor::vcalc(
  vi = v_d,
  cluster = StudyID,
  subgroup = SampleID_correct,
  obs = ESID,
  data = datLS,
  rho = rhoLS,
  checkpd = TRUE,
  nearpd = TRUE)
CHE.modelLS <- rma.mv(
  yi = es_d,
  V = VLS,
  data = datLS,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.modelLS.robust <- robust(
  CHE.modelLS,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.modelLS.robust)

# 6.2. Moderator analyses ------------------------------------------------------
CHE.model_mLS <- rma.mv(
  yi = es_d,
  V = VLS,
  data = datLS,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE,
  mods = ~ Female + Eth_r + BirthY +
    CNT_income + WBtitjM_centered)
CHE.model1.modLS <- robust(
  CHE.model_mLS,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model1.modLS)


# 7. Conduct subgroup analyses of positive affect ------------------------------

# 7.1. Fitting data in Model 1--------------------------------------------------
datPA <- datP_c %>%
  filter(HedMeasure == 1)
rhoPA <- mean(datPA$WBcorrij, na.rm = TRUE)
VP <- metafor::vcalc(
  vi = v_d,
  cluster = StudyID,
  subgroup = SampleID_correct,
  obs = ESID,
  data = datPA,
  rho = rhoPA,
  checkpd = TRUE,
  nearpd = TRUE)
CHE.modelP <- rma.mv(
  yi = es_d,
  V = VP,
  data = datPA,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.modelP.robust <- robust(
  CHE.modelP,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.modelP.robust)


# 7.2. Moderator analyses ------------------------------------------------------

# Moderator analyses were not conducted for positive affect because the
# moderator model failed to converge in the original analysis.


# End of script ----------------------------------------------------------------
