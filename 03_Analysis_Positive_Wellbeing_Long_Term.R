# ==============================================================================
# Meta-Analysis: Long-Term Changes in Positive Aspect of Well-Being
# Date: 2026-12-25
# Data: 03_Positive_Wellbeing_Long_Term_Clean.RData
# Name of data: datPL_c (243 effect sizes)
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
load("03_Positive_Wellbeing_Long_Term_Clean.RData")


# 1. Construct the sampling covariance matrix ---------------------------------
rho <- mean(datPL_c$WBcorrij, na.rm = TRUE)
V <- metafor::vcalc(
  vi = v_dyear,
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
  yi = es_dyear,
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

# 2.2. Model 2: Effect sizes nested within samples -----------------------------
CHE.model2 <- rma.mv(
  yi = es_dyear,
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

# 2.3. Model 3: Effect sizes nested within samples within studies --------------
CHE.model3 <- rma.mv(
  yi = es_dyear,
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

# Model 1 was selected for subsequent analyses.


# 3. Age effects analyses-------------------------------------------------------

# 3.1. Linear effect -----------------------------------------------------------
CHE.model_age <- rma.mv(yi = es_dyear,
                        V = V,
                        data = datPL_c,
                        random =list(~ 1 |StudyID/ESID),
                        method = "REML",
                        time = TRUE,
                        sparse = TRUE,
                        mods = ~ ageL) 
CHE.model1.age <- robust(CHE.model_age, 
                         cluster = StudyID, 
                         clubSandwich = TRUE)
summary(CHE.model1.age)

# 3.2. Linear+ Quadratic effects -----------------------------------------------
CHE.model_ageQ <- rma.mv(yi = es_dyear,
                         V = V,
                         data = datPL_c,
                         random = list(~ 1 |StudyID/ESID),
                         method = "REML",
                         time = TRUE,
                         sparse = TRUE,
                         mods = ~ ageL+ageQ) 
CHE.model1.ageQ <- robust(CHE.model_ageQ , 
                          cluster = StudyID, 
                          clubSandwich = TRUE)
summary(CHE.model1.ageQ)

# 3.3. Linear+ Quadratic+ Cubic effects ----------------------------------------
CHE.model_ageC<- rma.mv(yi = es_dyear,
                        V = V,
                        data = datPL_c,
                        random =list(~ 1 | StudyID/ESID),
                        method = "REML",
                        time = TRUE,
                        sparse = TRUE,
                        mods = ~ ageL+ageQ+ageC) 
CHE.model1.ageC <- robust(CHE.model_ageC, 
                          cluster = StudyID, 
                          clubSandwich = TRUE)
summary(CHE.model1.ageC)

# 3. Conduct moderator analyses -----------------------------------------------

# 3.1. Prepare moderator variables --------------------------------------------
# Recode ethnicity into White, Non-White, and Not specified.
datPL_c<- datPL_c %>%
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

# Combine lower-middle-income and upper-middle-income countries because
# the former category contains only five cases.
datPL_c <- datPL_c %>%
  mutate(
    CNT_income = case_when(
      CNT_income == "Lower middle income" ~ "Upper middle income",
      TRUE ~ as.character(CNT_income)
    ),
    CNT_income = factor(CNT_income))

datPL_c$WBtype <- factor(
  datPL_c$WBtype,
    levels = c(
      "Hedonic well-being",
      "Eudaimonic well-being",
      "Quality of life"))

datPL_c$WBtitj_centered <- datPL_c$WBtitj - mean(datPL_c$WBtitj, na.rm=TRUE)

# 3.2. Moderator analyses ------------------------------------------------------
CHE.model_m <- rma.mv(
  yi = es_dyear,
  V = V,
  data = datPL_c,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE,
  mods = ~ Female + Eth_r + BirthY +
    CNT_income + WBtitj_centered + WBtype)
CHE.model1.mod <- robust(
  CHE.model_m,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model1.mod)


# 4. Publication bias  ---------------------------------------------------------

# 4.1. Funnel plot -------------------------------------------------------------
res <- rma.mv(
  yi = es_dyear,
  V = v_dyear,
  random = list(~ 1 | StudyID/ESID),
  data = datPL_c)
print(res, digits = 3)
funnel(
  res,
  xlab = "Effect Size (d)",
  ylab = "Standard Error")

# 4.2. Egger's regression test ------------------------------------------------
res_E <- rma.mv(
  yi = es_dyear,
  V = v_dyear,
  mods = ~ sqrt(v_dyear),
  random = ~ 1 | StudyID/ESID,
  data = datPL_c)
summary(res_E)

# 4.3. Precision-effect test (PET) and PEESE ----------------------------------
datPL_c$w_k <- 1 / datPL_c$v_dyear
pet <- lm(
  es_dyear ~ sqrt(v_dyear),
  weights = w_k,
  data = datPL_c)
summary(pet)$coefficients
peese <- lm(
  es_dyear ~ v_dyear,
  weights = w_k,
  data = datPL_c)
summary(peese)$coefficients


# 5. Examine study quality------------------------------------------------------
CHE.model_Q <- rma.mv(
  yi = es_dyear,
  V = V,
  data = datPL_c,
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
datLS <- datPL_c %>%
  filter(HedMeasure == 0)
rhoLS <- mean(datLS$WBcorrij, na.rm = TRUE)
VLS <- metafor::vcalc(
  vi = v_dyear,
  cluster = StudyID,
  subgroup = SampleID_correct,
  obs = ESID,
  data = datLS,
  rho = rhoLS,
  checkpd = TRUE,
  nearpd = TRUE)
CHE.modelLS <- rma.mv(
  yi = es_dyear,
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

# 6.2. Age effects analyses ----------------------------------------------------
## Linear effect
CHE.model_ageLS <- rma.mv(yi = es_dyear,
                          V = VLS,
                          data = datLS,
                          random =list(~ 1 | StudyID/ESID),
                          method = "REML",
                          time = TRUE,
                          sparse = TRUE,
                          mods = ~ ageL) 
CHE.model1.ageLS <- robust(CHE.model_ageLS, 
                           cluster = StudyID, 
                           clubSandwich = TRUE)
summary(CHE.model1.ageLS)

## Linear+ Quadratic effects
CHE.model_ageQLS <- rma.mv(yi = es_dyear,
                           V = VLS,
                           data = datLS,
                           random = list(~ 1 |StudyID/ESID),
                           method = "REML",
                           time = TRUE,
                           sparse = TRUE,
                           mods = ~ ageL+ageQ) 
CHE.model1.ageQLS <- robust(CHE.model_ageQLS, 
                            cluster = StudyID, 
                            clubSandwich = TRUE)
summary(CHE.model1.ageQLS)

## Linear+ Quadratic+ Cubic effects
CHE.model_ageCLS<- rma.mv(yi = es_dyear,
                          V = VLS,
                          data = datLS,
                          random =list(~ 1 | StudyID/ESID),
                          method = "REML",
                          time = TRUE,
                          sparse = TRUE,
                          mods = ~ ageL+ageQ+ageC) 
CHE.model1.ageCLS <- robust(CHE.model_ageCLS, 
                            cluster = StudyID, 
                            clubSandwich = TRUE)
summary(CHE.model1.ageCLS)

# 6.3. Moderator analyses ------------------------------------------------------
CHE.model_mLS <- rma.mv(
  yi = es_dyear,
  V = VLS,
  data = datLS,
  random = list(~ 1 | StudyID/ESID),
  method = "REML",
  time = TRUE,
  sparse = TRUE,
  mods = ~ Female + Eth_r + BirthY +
    CNT_income + WBtitj_centered)
CHE.model1.modLS <- robust(
  CHE.model_mLS,
  cluster = StudyID,
  clubSandwich = TRUE)
summary(CHE.model1.modLS)


# 7. Conduct subgroup analyses of positive affect -----------------------------

# 7.1. Fitting data in Model 1-------------------------------------------------
datPA <- datPL_c %>%
  filter(HedMeasure == 1)
rhoPA <- mean(datPA$WBcorrij, na.rm = TRUE)
VP <- metafor::vcalc(
  vi = v_dyear,
  cluster = StudyID,
  subgroup = SampleID_correct,
  obs = ESID,
  data = datPA,
  rho = rhoPA,
  checkpd = TRUE,
  nearpd = TRUE)
CHE.modelP <- rma.mv(
  yi = es_dyear,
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

# 7.2. Age effects analyses ----------------------------------------------------
## Linear effect
CHE.model_ageP <- rma.mv(yi = es_dyear,
                         V = VP,
                         data = datPA,
                         random =list(~ 1 |StudyID/ESID),
                         method = "REML",
                         time = TRUE,
                         sparse = TRUE,
                         mods = ~ ageL)
CHE.model1.ageP <- robust(CHE.model_ageP, 
                          cluster = StudyID, 
                          clubSandwich = TRUE)
summary(CHE.model1.ageP)

## Linear+ Quadratic effects
CHE.model_ageQP <- rma.mv(yi = es_dyear,
                          V = VP,
                          data = datPA,
                          random = list(~ 1 | StudyID/ESID),
                          method = "REML",
                          time = TRUE,
                          sparse = TRUE,
                          mods = ~ ageL+ageQ)
CHE.model1.ageQP <- robust(CHE.model_ageQP, 
                           cluster = StudyID, 
                           clubSandwich = TRUE)
summary(CHE.model1.ageQP)


## Linear+ Quadratic+Cubic effects
CHE.model_ageCP<- rma.mv(yi = es_dyear,
                         V = VP,
                         data = datPA,
                         random =list(~ 1 |StudyID/ESID),
                         method = "REML",
                         time = TRUE,
                         sparse = TRUE,
                         mods = ~ ageL+ageQ+ageC) 
CHE.model1.ageCP <- robust(CHE.model_ageCP, 
                           cluster = StudyID, 
                           clubSandwich = TRUE)
summary(CHE.model1.ageCP)

# 7.3. Moderator analyses ------------------------------------------------------
CHE.model_m4P <- rma.mv(yi = es_dyear,
                        V = VP,
                        data = datPA,
                        random = list(~ 1 | StudyID/ESID),
                        method = "REML",
                        time = TRUE,
                        sparse = TRUE,
                        mods = ~ Female+Eth_r+BirthY+
                          CNT_income+ WBtitj_centered)
CHE.model1.modP <- robust(CHE.model_m4P, 
                          cluster = StudyID, 
                          clubSandwich = TRUE)
summary(CHE.model1.modP)


# End of script ----------------------------------------------------------------
