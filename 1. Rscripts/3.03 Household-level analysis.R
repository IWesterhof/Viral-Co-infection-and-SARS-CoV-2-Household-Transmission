##########

## Goal: Household-level analysis (+ sub and sensitivity analyses)
## Started: 09-05-2026
## Last updated: 22-06-2026

## Author: Femke Toekiran
## R-version: R 4.4.3

##########

# Load the packages.
library(geepack)
library(emmeans)
library(dplyr)
library(broom)

# Set the working directory.
setwd("C:/Users/Femke.Toekiran/Documents/studies_data")

##########
## Data preparation
##########

# Read the pooled index case and household member datasets.
Household_SAR <- readRDS("E_ResearchData/Master files/Household_SAR.rds")
##########
## Primary analysis
##########

### Univariable models

# Fit the univariable model for the main exposure.
# This model estimates whether household transmission differs by index case co-infection group.
m1_h_exposure <- glm(
  secondary_transmission ~ Group,
  family = binomial(link = "logit"),
  data = Household_SAR
)

# Estimate the predicted transmission percentages by exposure group.
sar_h <- emmeans(m1_h_exposure, ~ Group, type = "response") |>
  as.data.frame() |>
  transmute(
    Group,
    Percentage = round(prob * 100, 1),
    LCL = round(asymp.LCL * 100, 1),
    UCL = round(asymp.UCL * 100, 1)
  )

# Extract odds ratios and confidence intervals from the exposure model.
or_h <- tidy(m1_h_exposure, conf.int = TRUE, exponentiate = TRUE) |>
  transmute(
    covariate = term,
    OR = round(estimate, 2),
    LCL = round(conf.low, 2),
    UCL = round(conf.high, 2),
    p_value = signif(p.value, 2)
  )

# Fit the model adjusted for household size.
m2_h <- glm(
  secondary_transmission ~ Group + Household_size_category,
  family = binomial(link = "logit"),
  data = Household_SAR
)

# Extract odds ratios and confidence intervals for the household-size model.
m2_or_h <- tidy(m2_h, conf.int = TRUE, exponentiate = TRUE) |>
  transmute(
    covariate = term,
    OR = round(estimate, 2),
    LCL = round(conf.low, 2),
    UCL = round(conf.high, 2),
    p_value = signif(p.value, 2)
  )

# Fit the model adjusted for inclusion season.
m3_h <- glm(
  secondary_transmission ~ Group + Inclusion_season,
  family = binomial(link = "logit"),
  data = Household_SAR
)

# Extract odds ratios and confidence intervals for the inclusion-season model.
m3_or_h <- tidy(m3_h, conf.int = TRUE, exponentiate = TRUE) |>
  transmute(
    covariate = term,
    OR = round(estimate, 2),
    LCL = round(conf.low, 2),
    UCL = round(conf.high, 2),
    p_value = signif(p.value, 2)
  )

# Fit the model adjusted for variant period.
m4_h <- glm(
  secondary_transmission ~ Group + Variant_period,
  family = binomial(link = "logit"),
  data = Household_SAR
)

# Extract odds ratios and confidence intervals for the variant-period model.
m4_or_h <- tidy(m4_h, conf.int = TRUE, exponentiate = TRUE) |>
  transmute(
    covariate = term,
    OR = round(estimate, 2),
    LCL = round(conf.low, 2),
    UCL = round(conf.high, 2),
    p_value = signif(p.value, 2)
  )

# Fit the model adjusted for cohort.
m5_h <- glm(
  secondary_transmission ~ Group + Cohort,
  family = binomial(link = "logit"),
  data = Household_SAR
)

# Extract odds ratios and confidence intervals for the cohort model.
m5_or_h <- tidy(m5_h, conf.int = TRUE, exponentiate = TRUE) |>
  transmute(
    covariate = term,
    OR = round(estimate, 2),
    LCL = round(conf.low, 2),
    UCL = round(conf.high, 2),
    p_value = signif(p.value, 2)
  )

# Fit the model adjusted for index case age.
m6_h <- glm(
  secondary_transmission ~ Group + Age_group_index,
  family = binomial(link = "logit"),
  data = Household_SAR
)

# Extract odds ratios and confidence intervals for the index case age model.
m6_or_h <- tidy(m6_h, conf.int = TRUE, exponentiate = TRUE) |>
  transmute(
    covariate = term,
    OR = round(estimate, 2),
    LCL = round(conf.low, 2),
    UCL = round(conf.high, 2),
    p_value = signif(p.value, 2)
  )

# Fit the model adjusted for index case comorbidities.
m7_h <- glm(
  secondary_transmission ~ Group + Comorbidities_index,
  family = binomial(link = "logit"),
  data = Household_SAR
)

# Extract odds ratios and confidence intervals for the index case comorbidity model.
m7_or_h <- tidy(m7_h, conf.int = TRUE, exponentiate = TRUE) |>
  transmute(
    covariate = term,
    OR = round(estimate, 2),
    LCL = round(conf.low, 2),
    UCL = round(conf.high, 2),
    p_value = signif(p.value, 2)
  )

# Fit the model adjusted for index case vaccination status.
m8_h <- glm(
  secondary_transmission ~ Group + Vaccinated_index,
  family = binomial(link = "logit"),
  data = Household_SAR
)

# Extract odds ratios and confidence intervals for the index case vaccination model.
m8_or_h <- tidy(m8_h, conf.int = TRUE, exponentiate = TRUE) |>
  transmute(
    covariate = term,
    OR = round(estimate, 2),
    LCL = round(conf.low, 2),
    UCL = round(conf.high, 2),
    p_value = signif(p.value, 2)
  )

# Fit the model adjusted for index case symptom status.
m9_h <- glm(
  secondary_transmission ~ Group + Symptom_status_index,
  family = binomial(link = "logit"),
  data = Household_SAR
)

# Extract odds ratios and confidence intervals for the index case symptom model.
m9_or_h <- tidy(m9_h, conf.int = TRUE, exponentiate = TRUE) |>
  transmute(
    covariate = term,
    OR = round(estimate, 2),
    LCL = round(conf.low, 2),
    UCL = round(conf.high, 2),
    p_value = signif(p.value, 2)
  )


### Final multivariable model

# Fit the final multivariable model.
final_m_h <- glm(
  secondary_transmission ~ Group + Household_size_category + Variant_period + Age_group_index,
  family = binomial(link = "logit"),
  data = Household_SAR
)

# Extract adjusted odds ratios and confidence intervals from the final model.
aor_h <- tidy(final_m_h, conf.int = TRUE, exponentiate = TRUE) |>
  transmute(
    covariate = term,
    OR = round(estimate, 2),
    LCL = round(conf.low, 2),
    UCL = round(conf.high, 2),
    p_value = signif(p.value, 2)
  )

##########
## Subgroup analysis
##########

# Fit the subgroup model separating HRV co-infection from other viral co-infections.
# This evaluates whether rhinovirus differs from other viruses in household-level transmission risk.
HRV_h <- glm(
  secondary_transmission ~ Infection_group + Household_size_category + Variant_period + Age_group_index,
  family = binomial(link = "logit"),
  data = Household_SAR
)

# Estimate predicted transmission percentages for each infection group.
sar_h_HRV <- emmeans(HRV_h, ~ Infection_group, type = "response") |>
  as.data.frame() |>
  transmute(
    Infection_group,
    Percentage = round(prob * 100, 1),
    LCL = round(asymp.LCL * 100, 1),
    UCL = round(asymp.UCL * 100, 1)
  )

# Extract adjusted odds ratios and confidence intervals for the HRV subgroup model.
aor_h_HRV <- tidy(HRV_h, conf.int = TRUE, exponentiate = TRUE) |>
  transmute(
    covariate = term,
    OR = round(estimate, 2),
    LCL = round(conf.low, 2),
    UCL = round(conf.high, 2),
    p_value = signif(p.value, 2)
  )

##########
## Sensitivity analyses
##########

### Excluding co-primary cases

# Exclude possible co-primary cases.
# This sensitivity analysis focuses on likely secondary household transmission.
No_coprimary_h <- Household_SAR |> filter(Coprimary == FALSE)

# Refit the final model after excluding co-primary cases.
No_coprimary_h <- glm(
  secondary_transmission ~ Group + Household_size_category + Variant_period + Age_group_index,
  family = binomial(link = "logit"),
  data = No_coprimary_h
)

# Estimate predicted transmission percentages for the no-co-primary analysis.
sar_h_no_coprimary <- emmeans(No_coprimary_h, ~ Group, type = "response") |>
  as.data.frame() |>
  transmute(
    Group,
    Percentage = round(prob * 100, 1),
    LCL = round(asymp.LCL * 100, 1),
    UCL = round(asymp.UCL * 100, 1)
  )

# Extract adjusted odds ratios and confidence intervals for the no-co-primary analysis.
aor_h_no_coprimary <- tidy(No_coprimary_h, conf.int = TRUE, exponentiate = TRUE) |>
  transmute(
    covariate = term,
    OR = round(estimate, 2),
    LCL = round(conf.low, 2),
    UCL = round(conf.high, 2),
    p_value = signif(p.value, 2)
  )

#################### END ####################