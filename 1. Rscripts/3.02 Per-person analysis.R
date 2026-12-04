##########

## Goal: Per-person level analysis (+ sub and sensitvity analyses)
## Started: 07-05-2026
## Last updated: 22-06-2026

## Authors: Femke Toekiran & I Steffens-Westerhof
## R-version: R 4.4.3

##########

# Load the packages.
library(geepack)
library(emmeans)
library(dplyr)
library(broom)

# Set the working directory.
setwd("~/Networkshares/Datamanagement/Research/ID/SARS_co-inf_S_Toekiran")

# Read data
Per_person_SAR <- readRDS("E_ResearchData/Master files/Per_person_SAR.rds")

##########
## Primary analysis
##########

### Univariable models

# Fit the univariable GEE model for the main exposure.
# GEE accounts for correlation between household members within the same household.
m1_pp_exposure <- geeglm(Infected ~ Group, family = binomial(link = "logit"),
                         data = Per_person_SAR, id = `Household ID numeric`, corstr = "exchangeable")

# Estimate the predicted infection percentages by exposure group.
# This provides an interpretable measure of the secondary attack risk in each group.
sar_pp_df <- emmeans(m1_pp_exposure, ~Group, type = "response") |>
  as.data.frame() |>
  transmute(Group, Percentage = round(prob * 100,1),
            LCL = round(lower.CL * 100, 1),
            UCL = round(upper.CL * 100, 1))

# Extract odds ratios and confidence intervals from the exposure model.
or_pp <- coef(summary(m1_pp_exposure)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

# Exclude missing household size data for the household size model.
Per_person_SAR_householdsize <- Per_person_SAR |>
  filter(!is.na(Household_size_category))

# Fit the GEE model adjusted for household size.
# Household size is an important determinant of exposure opportunity.
m2_pp <- geeglm(Infected ~ Group + Household_size_category, family = binomial(link = "logit"),
                data = Per_person_SAR_householdsize, id = `Household ID numeric`, corstr = "exchangeable")

# Extract odds ratios and confidence intervals for the household size model.
m2_or_pp <- coef(summary(m2_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

# Fit the GEE model adjusted for inclusion season.
m3_pp <- geeglm(Infected ~ Group + Inclusion_season, family = binomial(link = "logit"),
                data = Per_person_SAR, id = `Household ID numeric`, corstr = "exchangeable")

# Extract odds ratios and confidence intervals for the inclusion season model.
m3_or_pp <- coef(summary(m3_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

# Fit the GEE model adjusted for variant period.
m4_pp <- geeglm(Infected ~ Group + Variant_period, family = binomial(link = "logit"),
                data = Per_person_SAR, id = `Household ID numeric`, corstr = "exchangeable")

# Extract odds ratios and confidence intervals for the variant period model.
m4_or_pp <- coef(summary(m4_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

# Fit the GEE model adjusted for cohort.
m5_pp <- geeglm(Infected ~ Group + Cohort, family = binomial(link = "logit"),
                data = Per_person_SAR, id = `Household ID numeric`, corstr = "exchangeable")

# Extract odds ratios and confidence intervals for the cohort model.
m5_or_pp <- coef(summary(m5_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

# Exclude missing index age data for the age-adjusted model.
Per_person_SAR_ageindex <- Per_person_SAR |> filter(!is.na(Age_group_index))

# Fit the GEE model adjusted for index case age.
m6_pp <- geeglm(Infected ~ Group + Age_group_index, family = binomial(link = "logit"),
                data = Per_person_SAR_ageindex, id = `Household ID numeric`, corstr = "exchangeable")

# Extract odds ratios and confidence intervals for the index age model.
m6_or_pp <- coef(summary(m6_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

# Exclude missing index comorbidity data for the comorbidity-adjusted model.
Per_person_SAR_comorbiditiesindex <- Per_person_SAR |> filter(!is.na(Comorbidities_index))

# Fit the GEE model adjusted for index case comorbidities.
m7_pp <- geeglm(Infected ~ Group + Comorbidities_index, family = binomial(link = "logit"),
                data = Per_person_SAR_comorbiditiesindex, id = `Household ID numeric`, corstr = "exchangeable")

# Extract odds ratios and confidence intervals for the index comorbidity model.
m7_or_pp <- coef(summary(m7_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

# Fit the GEE model adjusted for index case vaccination status.
m8_pp <- geeglm(Infected ~ Group + Vaccinated_index, family = binomial(link = "logit"),
                data = Per_person_SAR, id = `Household ID numeric`, corstr = "exchangeable")

# Extract odds ratios and confidence intervals for the index vaccination model.
m8_or_pp <- coef(summary(m8_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

# Fit the GEE model adjusted for index case symptom status.
m9_pp <- geeglm(Infected ~ Group + Symptom_status_index, family = binomial(link = "logit"),
                data = Per_person_SAR, id = `Household ID numeric`, corstr = "exchangeable")

# Extract odds ratios and confidence intervals for the index symptom model.
m9_or_pp <- coef(summary(m9_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

# Exclude missing household member age data for the age-adjusted model.
Per_person_SAR_age <- Per_person_SAR |> filter(!is.na(Age_group))

# Fit the GEE model adjusted for household member age.
# Susceptibility to infection may differ by age.
m10_pp <- geeglm(Infected ~ Group + Age_group, family = binomial(link = "logit"),
                 data = Per_person_SAR_age, id = `Household ID numeric`, corstr = "exchangeable")

# Extract odds ratios and confidence intervals for the household member age model.
m10_or_pp <- coef(summary(m10_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

# Exclude missing household member comorbidity data for the comorbidity-adjusted model.
Per_person_SAR_comorbidities <- Per_person_SAR |> filter(!is.na(Comorbidities))

# Fit the GEE model adjusted for household member comorbidities.
m11_pp <- geeglm(Infected ~ Group + Comorbidities, family = binomial(link = "logit"),
                 data = Per_person_SAR_comorbidities, id = `Household ID numeric`, corstr = "exchangeable")

# Extract odds ratios and confidence intervals for the household member comorbidity model.
m11_or_pp <- coef(summary(m11_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

# Fit the GEE model adjusted for household member vaccination status.
m12_pp <- geeglm(Infected ~ Group + Vaccinated, family = binomial(link = "logit"),
                 data = Per_person_SAR, id = `Household ID numeric`, corstr = "exchangeable")

# Extract odds ratios and confidence intervals for the household member vaccination model.
m12_or_pp <- coef(summary(m12_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

# Fit the GEE model adjusted for other virus detection in household members.
m13_pp <- geeglm(Infected ~ Group + Other_virus, family = binomial(link = "logit"),
                 data = Per_person_SAR, id = `Household ID numeric`, corstr = "exchangeable")

# Extract odds ratios and confidence intervals for the other-virus model.
m13_or_pp <- coef(summary(m13_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))


### Final multivariable model

# Exclude missing index age data for the final model.
Per_person_SAR_final <- Per_person_SAR |> filter(!is.na(Age_group_index))

# Fit the final multivariable GEE model.
final_m_pp <- geeglm(Infected ~ Group + Variant_period + Age_group_index + Other_virus , family = binomial(link = "logit"),
                     data = Per_person_SAR_final, id = `Household ID numeric`, corstr = "exchangeable") 

# Extract adjusted odds ratios and confidence intervals from the final model.
aor_pp <- coef(summary(final_m_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

##########
## Subgroup analysis
##########

# Fit a subgroup model that separates HRV co-infection from other viral co-infections.
# This evaluates whether rhinovirus co-infection differs from other viruses in transmission risk.
HRV_pp <- geeglm(Infected ~ Infection_group + Variant_period + Age_group_index + Other_virus , family = binomial(link = "logit"),
                 data = Per_person_SAR_final, id = `Household ID numeric`, corstr = "exchangeable")

# Estimate predicted infection percentages for each infection group.
sar_pp_HRV <- emmeans(HRV_pp, ~ Infection_group, type = "response") |>
  as.data.frame() |>
  transmute(Infection_group, Percentage = round(prob * 100,1),
            LCL = round(lower.CL * 100, 1),
            UCL = round(upper.CL * 100, 1))

# Extract adjusted odds ratios and confidence intervals for the HRV subgroup model.
aor_pp_HRV <- coef(summary(HRV_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

##########
## Sensitivity analyses
##########

### Excluding co-primary cases

# Exclude possible co-primary cases.
No_coprimary_pp <- Per_person_SAR_final |> filter(Coprimary == FALSE)

# Refit the final model after excluding co-primary cases.
No_coprimary_pp <- geeglm(Infected ~ Group + Variant_period + Age_group_index + Other_virus, family = binomial(link = "logit"),
                          data = No_coprimary_pp, id = `Household ID numeric`, corstr = "exchangeable")

# Estimate predicted infection percentages for the no-co-primary analysis.
sar_pp_no_coprimary <- emmeans(No_coprimary_pp, ~ Group, type = "response") |>
  as.data.frame() |>
  transmute(Group, Percentage = round(prob * 100,1),
            LCL = round(lower.CL * 100, 1),
            UCL = round(upper.CL * 100, 1))

# Extract adjusted odds ratios and confidence intervals for the no-co-primary analysis.
aor_pp_no_coprimary <- coef(summary(No_coprimary_pp)) |>
  as.data.frame() |>
  tibble::rownames_to_column("covariate") |>
  transmute(covariate,
            OR = round(exp(Estimate),2),
            LCL = round(exp(Estimate - 1.96 * Std.err),2),
            UCL = round(exp(Estimate + 1.96 * Std.err), 2),
            p_value = signif(`Pr(>|W|)`,2))

#################### END ####################
