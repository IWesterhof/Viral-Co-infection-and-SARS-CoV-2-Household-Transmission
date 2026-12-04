##########

## Goal: Merge and prepare for analyses
## Started: 07-05-2026
## Last updated: 22-06-2026

## Authors: Femke Toekiran & I Steffens-Westerhof
## R-version: R 4.4.3

##########

# Load the packages.
library(dplyr)
library(gtsummary)
library(ggplot2)
library(tidyverse)
library(viridisLite)
library(ggthemes)

# Set the working directory.
setwd("~/Networkshares/Datamanagement/Research/ID/SARS_co-inf_S_Toekiran")

# Read the index-case datasets.
# These files contain the index cases stratified by viral co-infection status for each cohort.
index_coinf_CT1 <- readRDS("E_ResearchData/Master files/CORONAthuis 1/index_coinf_CT1.rds")
index_no_coinf_CT1 <- readRDS("E_ResearchData/Master files/CORONAthuis 1/index_no_coinf_CT1.rds")
index_coinf_CT2 <- readRDS("E_ResearchData/Master files/CORONAthuis 2/index_coinf_CT2.rds")
index_no_coinf_CT2 <- readRDS("E_ResearchData/Master files/CORONAthuis 2/index_no_coinf_CT2.rds")
index_coinf_CK1 <- readRDS("E_ResearchData/Master files/CoKids/index_coinf_CK1.rds")
index_no_coinf_CK1 <- readRDS("E_ResearchData/Master files/CoKids/index_no_coinf_CK1.rds")
index_coinf_CK2 <- readRDS("E_ResearchData/Master files/CoKids/index_coinf_CK2.rds")
index_no_coinf_CK2 <- readRDS("E_ResearchData/Master files/CoKids/index_no_coinf_CK2.rds")

# Read the household-member datasets.
household_members_coinf_CT1 <- readRDS("E_ResearchData/Master files/CORONAthuis 1/household_members_coinf_CT1.rds")
household_members_no_coinf_CT1 <- readRDS("E_ResearchData/Master files/CORONAthuis 1/household_members_no_coinf_CT1.rds")
household_members_coinf_CT2 <- readRDS("E_ResearchData/Master files/CORONAthuis 2/household_members_coinf_CT2.rds")
household_members_no_coinf_CT2 <- readRDS("E_ResearchData/Master files/CORONAthuis 2/household_members_no_coinf_CT2.rds")
household_members_coinf_CK1 <- readRDS("E_ResearchData/Master files/CoKids/household_members_coinf_CK1.rds")
household_members_no_coinf_CK1 <- readRDS("E_ResearchData/Master files/CoKids/household_members_no_coinf_CK1.rds")
household_members_coinf_CK2 <- readRDS("E_ResearchData/Master files/CoKids/household_members_coinf_CK2.rds")
household_members_no_coinf_CK2 <- readRDS("E_ResearchData/Master files/CoKids/household_members_no_coinf_CK2.rds")

# Combine all index-case datasets into one file.
# This creates one pooled dataset for descriptive analyses across cohorts.
index_all <- bind_rows(
  index_coinf_CT1,index_coinf_CT2, index_coinf_CK1, index_coinf_CK2, 
  index_no_coinf_CT1, index_no_coinf_CT2,index_no_coinf_CK1, index_no_coinf_CK2)

# Combine all household member datasets into one file.
# This creates one pooled dataset for descriptive analyses of household members.
household_members_all <- bind_rows(
  household_members_coinf_CT1,household_members_coinf_CT2,
  household_members_coinf_CK1, household_members_coinf_CK2,
  household_members_no_coinf_CT1, household_members_no_coinf_CT2,
  household_members_no_coinf_CK1, household_members_no_coinf_CK2) 

# Recode and order the index-case variables for descriptive tables.
# This ensures consistent category labels and ordering across cohorts.
index_all <- index_all |> 
  mutate(
    Variant_period = factor(
      Variant_period, 
      levels = c("Wildtype", "Alpha", "Omicron")),
    
    Age_group = factor(
      Age_group, levels = c("Below 12", "12-18", "Above 18")),
    
    Symptom_status = factor(
      Symptom_status, levels = c("No ARI", "ARI")),
    
    # Recode one participant manually and replace missing symptom status with "No ARI".
    Symptom_status = case_when(
      ref_id == "n166" ~"ARI",
      is.na(Symptom_status) ~ "No ARI", TRUE ~Symptom_status),
    
    Cohort = factor(
      Cohort, levels = c("RECOVER", "CoKids", "VERDI-RECOVER")),
    
    Comorbidities = factor(
      Comorbidities, levels = c("No comorbidities", "Any comorbidities")),
    
    # Relabel vaccination status for clearer presentation in tables.
    Vaccinated = case_when(
      Vaccinated == "Yes" ~ "Vaccinated",
      Vaccinated == "No" ~ "Not vaccinated"),
    
    Vaccinated = factor(
      Vaccinated, levels = c("Not vaccinated", "Vaccinated"))
  )

# Recode and order the household member variables for descriptive tables.
# This creates consistent categories across the pooled household member dataset.
household_members_all <- household_members_all |>
  mutate(
    Age_group = factor(Age_group, levels = c("Below 12", "12-18", "Above 18")),
    Cohort = factor(Cohort, levels = c("RECOVER", "CoKids", "VERDI-RECOVER")),
    Symptom_status = factor(Symptom_status, levels = c("No ARI", "ARI")),
    Comorbidities = factor(Comorbidities, levels = c("No comorbidities", "Any comorbidities")),
    
    # Relabel vaccination status for clearer presentation in tables.
    Vaccinated = case_when(
      Vaccinated == "Yes" ~ "Vaccinated",
      Vaccinated == "No" ~ "Not vaccinated"),
    
    Vaccinated = factor(Vaccinated, levels = c("Not vaccinated", "Vaccinated")),
    
    # Create an indicator for detection of any other virus in household members.
    # This allows comparison of virus detection between the two household member groups.
    Other_virus = ifelse(!is.na(Virus) & Virus != "",1,0)
  )


# Save the pooled datasets.
saveRDS(index_all, "E_ResearchData/Master files/index_all.rds")
saveRDS(household_members_all, "E_ResearchData/Master files/household_members_all.rds")

#### Per_person_SAR ####

# Select the index case variables needed for the per-person analysis. 
# These variables are later linked by household ID.
index_datappSAR <- index_all |>
  select(
    household_id,
    Age_group,
    Sex,
    Comorbidities,
    Vaccinated,
    Symptom_status,
    Viral_coinfection,
    `Co-infecting virus`
  ) |> 
  rename(
    "Age_group_index" = Age_group,
    "Sex_index" = Sex,
    "Comorbidities_index" = Comorbidities,
    "Vaccinated_index" = Vaccinated,
    "Symptom_status_index" = Symptom_status,
  ) |>
  mutate(
    # Create a more detailed exposure variable for the HRV subgroup analysis.
    # This separates mono-infected index cases from viral co-infected index cases with HRV and other viruses.
    Infection_group = case_when(
      Viral_coinfection == "Viral co-infection" & `Co-infecting virus` == "Rhinovirus" ~"SARS-CoV-2 + HRV",
      `Viral_coinfection` == "Viral co-infection" & `Co-infecting virus` != "Rhinovirus" ~"SARS-CoV-2 + other virus",
      `Viral_coinfection` == "No co-infection" ~ "SARS-CoV-2 only", TRUE ~NA_character_),
    Infection_group = factor(Infection_group, levels = c("SARS-CoV-2 only", "SARS-CoV-2 + HRV", "SARS-CoV-2 + other virus" ))
  )

# Link household members to their index case characteristics.
household_members_allppSAR <- household_members_all |>
  left_join(index_datappSAR, by = "household_id") |> 
  mutate(
    # Identify possible co-primary cases based on positivity at enrollment.
    # These cases may not represent secondary household transmission and are used in a sensitivity analysis.
    Coprimary = if_else(NTS_enrollment== TRUE|
                          Saliva_enrollment== TRUE|
                          Stool_enrollment == TRUE, TRUE,FALSE,FALSE))

# Create the final per-person transmission dataset.
# The outcome is SARS-CoV-2 infection in household members.
Per_person_SAR <- household_members_allppSAR |>
  mutate(
    Infected = as.integer(Any_positivity),
    
    # Recode missing index symptom status to "No ARI".
    # This ensures a complete covariate for modelling.
    Symptom_status_index = case_when( 
      Symptom_status_index == "ARI" ~ "ARI",
      Symptom_status_index == "No ARI" ~ "No ARI",
      is.na(Symptom_status_index) ~ "No ARI"),
    
    Symptom_status_index = factor(Symptom_status_index, levels = c("No ARI", "ARI")),
    
    # Create a numeric household ID for clustering in GEE models.
    `Household ID numeric` = as.integer(factor(household_id)),
    
    # Recode cohort and variant variables with fixed reference order.
    Variant_period = factor(Variant_period, levels = c("Wildtype", "Alpha", "Omicron")),
    Cohort = factor(Cohort, levels = c( "RECOVER", "CoKids", "VERDI-RECOVER")),
    
    # Set the mono-infected group as the reference category.
    Group = relevel(factor(Group), ref = "Mono-infected group"))

# Save the final per-person dataset.
saveRDS(Per_person_SAR, "E_ResearchData/Master files/Per_person_SAR.rds")

#### Household_SAR ####
# Select the index case variables needed for the household-level analysis.
# These variables are later linked by household ID.
index_datahhSAR <- index_all |>
  select(
    household_id,
    Age_group,
    Sex,
    Comorbidities,
    Vaccinated,
    Symptom_status,
    Viral_coinfection,
    `Co-infecting virus`
  ) |>
  rename(
    "Age_group_index" = Age_group,
    "Sex_index" = Sex,
    "Comorbidities_index" = Comorbidities,
    "Vaccinated_index" = Vaccinated,
    "Symptom_status_index" = Symptom_status,
  ) |>
  mutate(
    # Create a more detailed exposure variable for the HRV subgroup analysis.
    # This separates mono-infected index cases from viral co-infected index cases with HRV and other viruses.
    Infection_group = case_when(
      Viral_coinfection == "Viral co-infection" & `Co-infecting virus` == "Rhinovirus" ~ "SARS-CoV-2 + HRV",
      Viral_coinfection == "Viral co-infection" & `Co-infecting virus` != "Rhinovirus" ~ "SARS-CoV-2 + other virus",
      Viral_coinfection == "No co-infection" ~ "SARS-CoV-2 only",
      TRUE ~ NA_character_
    ),
    Infection_group = factor(
      Infection_group,
      levels = c("SARS-CoV-2 only", "SARS-CoV-2 + HRV", "SARS-CoV-2 + other virus")
    )
  )

# Link household members to their corresponding index case characteristics.
household_members_allhhSAR <- household_members_all |>
  left_join(index_datahhSAR, by = "household_id") |>
  mutate(
    # Identify possible co-primary cases based on positivity at enrollment.
    # These cases may not represent secondary household transmission and are used in a sensitivity analysis.
    Coprimary = if_else(
      NTS_enrollment == TRUE |
        Saliva_enrollment == TRUE |
        Stool_enrollment == TRUE,
      TRUE, FALSE, FALSE
    )
  )

# Create the household-level transmission dataset.
# The outcome indicates whether at least one household member became infected within the household.
Household_SAR <- household_members_allhhSAR |>
  mutate(
    Infected = as.integer(Any_positivity),
    
    # Recode missing index case symptom status to "No ARI".
    # This ensures a complete covariate for modelling.
    Symptom_status_index = case_when(
      Symptom_status_index == "ARI" ~ "ARI",
      Symptom_status_index == "No ARI" ~ "No ARI",
      is.na(Symptom_status_index) ~ "No ARI"
    ),
    Symptom_status_index = factor(Symptom_status_index, levels = c("No ARI", "ARI")),
    
    # Recode cohort and variant variables with fixed reference order.
    `Household ID numeric` = as.integer(factor(household_id)),
    Variant_period = factor(Variant_period, levels = c("Wildtype", "Alpha", "Omicron")),
    Cohort = factor(Cohort, levels = c("RECOVER", "CoKids", "VERDI-RECOVER")),
    
    # Set the mono-infected group as the reference category.
    Group = relevel(factor(Group), ref = "Mono-infected group")
  ) |>
  group_by(household_id) |>
  mutate(
    # Count the number of infected household members per household.
    n_secondary = sum(Infected, na.rm = TRUE),
    
    # Define household-level transmission as at least one infected household member.
    secondary_transmission = ifelse(n_secondary > 0, 1, 0)
  ) |>
  ungroup()

# Save the final household-level dataset.
saveRDS(Household_SAR, "E_ResearchData/Master files/Household_SAR.rds")

#################### END  ####################
