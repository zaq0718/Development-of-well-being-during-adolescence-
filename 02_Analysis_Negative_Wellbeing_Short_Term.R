# ==============================================================================
# Meta-Analysis: Short-Term Changes in Negative Aspect of Well-Being
# Date: 2026-12-25
# Data: 02_Negative_Wellbeing_Short_Term_Clean.RData
# Name of data: datN_c (51 effect sizes)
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
# ==============================================================================


# 0. Load packages and data ----------------------------------------------------
library(dplyr)
library(metafor)
library(meta)
library(clubSandwich)
load("02_Negative_Wellbeing_Short_Term_Clean.RData")


# 1. Construct the sampling covariance matrix ---------------------------------
rhoN <- mean(datN_c$WBcorrij, na.rm = TRUE)
VN <- metafor::vcalc(
  vi = v_d,
  cluster = StudyID,
  subgroup = SampleID_correct,
  obs = ESID,
  data = datN_c,
  rho = rhoN,
  checkpd = TRUE,
  nearpd = TRUE)


# 2. Fit three correlated and hierarchical effects (CHE) models ----------------

# 2.1. Model 1: Effect sizes nested within studies -----------------------------
CHE.modelN <- rma.mv(
  yi = es_d,
  V = VN,
  data = datN_c,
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
  yi = es_d,
  V = VN,
  data = datN_c,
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
  yi = es_d,
  V = VN,
  data = datN_c,
  random = list(~ 1 | StudyID/SampleID_correct/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE)
CHE.model3N.robust <- robust(
  CHE.model3N,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model3N.robust)

# Model 1 was selected for subsequent analyses.


# 3. Conduct moderator analyses ------------------------------------------------

# 3.1. Prepare moderator variables ---------------------------------------------
# Recode ethnicity into White, Non-White, and Not specified.
datN_c <- datN_c %>%
  mutate(
    Eth_r = case_when(
      Eth %in% c("White/European") ~ "White",
      Eth %in% c(
        "Asian", "Black", "Hispanic/Latin American",
        "Indigenous", "Middle Eastern", "Other"
      ) ~ "Non-White",
      Eth %in% c("Not specified") ~ "Not specified",
      TRUE ~ NA_character_))
datN_c$Eth_r <- factor(
  datN_c$Eth_r,
  levels = c("White", "Non-White", "Not specified"))

# Combine lower-middle-income and upper-middle-income countries because
# the former category contains only five cases.
datN_c <- datN_c %>%
  mutate(
    CNT_income = case_when(
      CNT_income == "Lower middle income" ~ "Upper middle income",
      TRUE ~ as.character(CNT_income)
    ),
    CNT_income = factor(CNT_income))

# Convert the measurement interval from years to months and mean-center it.
datN_c$WBtitjM <- datN_c$WBtitj * 12
datN_c$WBtitjM_centered <-
  datN_c$WBtitjM - mean(datN_c$WBtitjM, na.rm = TRUE)


# 3.2. Moderator analyses ------------------------------------------------------
CHE.model_mN <- rma.mv(
  yi = es_d,
  V = VN,
  data = datN_c,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE,
  mods = ~ Female + Eth_r + BirthY +
    CNT_income + WBtitjM_centered)
CHE.model1.modN <- robust(
  CHE.model_mN,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model1.modN)


# 4. Publication bias ----------------------------------------------------------
# 4.1. Funnel plot -------------------------------------------------------------
resN <- rma.mv(
  yi = es_d,
  V = v_d,
  random = list(~ 1 | StudyID/ESID),
  data = datN_c)
print(resN, digits = 3)
funnel(
  resN,
  xlab = "Effect Size (d)",
  ylab = "Standard Error")

# 4.2. Egger's regression test -------------------------------------------------
res_EN <- rma.mv(
  yi = es_d,
  V = v_d,
  mods = ~ sqrt(v_d),
  random = ~ 1 | StudyID/ESID,
  data = datN_c)
summary(res_EN)

# 4.3. Precision-effect test (PET) and PEESE -----------------------------------
datN_c$w_k <- 1 / datN_c$v_d
pet <- lm(
  es_d ~ sqrt(v_d),
  weights = w_k,
  data = datN_c)
summary(pet)$coefficients
peese <- lm(
  es_d ~ v_d,
  weights = w_k,
  data = datN_c)
summary(peese)$coefficients


# 5. Examine study quality------------------------------------------------------
CHE.model_QN <- rma.mv(
  yi = es_d,
  V = VN,
  data = datN_c,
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


# 7. Conduct subgroup analyses of positive affect -----------------------------

# 7.1. Fitting data in Model 1-------------------------------------------------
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


# 7.2. Moderator analyses -----------------------------------------------------

# Moderator analyses were not conducted for positive affect because the
# moderator model failed to converge in the original analysis.


# End of script ---------------------------------------------------------------
