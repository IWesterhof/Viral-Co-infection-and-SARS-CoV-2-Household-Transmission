##########

## Goal: RECOVER cohort
## Started: 07-05-2026
## Last updated: 22-06-2026

## Authors: Femke Toekiran & I Steffens-Westerhof
## R-version: R 4.4.3

##########

# Load the packages.
library(dplyr)
library(tidyr)
library(forcats)
library(lubridate)

# Set the working directory.
setwd("~/Networkshares/Datamanagement/Research/ID/SARS_co-inf_S_Toekiran")

# Import datasets
CT1_all_raw <- read.csv("C:/Users/Femke.Toekiran/Documents/studies_data/CT1/CT_DEM_ALL_cleaned.csv")
CT1_MLPA <- read.csv("C:/Users/Femke.Toekiran/Documents/studies_data/CT1/20250417 - co-infection data_master 20251218 file.csv")

# List the virus variables from the MLPA panel.
# These variables are used to identify additional viruses besides SARS-CoV-2.
virus_columns <- c(
  "lab_SARS_CoV",
  "lab_adeno",
  "lab_boca",
  "lab_rhino",
  "lab_infl" ,
  "lab_RSV",
  "lab_cor",
  "lab_corNL63HKU1" ,
  "lab_corOC43",
  "lab_cor229E" ,
  "lab_hMPV",
  "lab_Pinfl1_4" ,
  "lab_MERS_CoV" ,
  "lab_Parecho" ,
  "lab_Entero"
)

# Add readable names for the virus variables.
virus_labels <- c(
  "lab_SARS_CoV" = "SARS-CoV",
  "lab_adeno" = "Adenovirus",
  "lab_boca" = "Bocavirus",
  "lab_rhino" = "Rhinovirus",
  "lab_infl" = "Influenza virus",
  "lab_RSV" = "RSV",
  "lab_cor" = "Seasonal corona",
  "lab_corNL63HKU1" = "Corona NL63 HKU1",
  "lab_corOC43" = "Corona OC43",
  "lab_cor229E" = "Corona 229E",
  "lab_hMPV" = "hMPV",
  "lab_Pinfl1_4" = "Parainfluenza",
  "lab_MERS_CoV" = "MERS-CoV",
  "lab_Parecho" = "Parechovirus",
  "lab_Entero" = "Enterovirus"
)

# Select the PCR and serology variables needed to define SARS-CoV-2 positivity.
# These measures are combined to improve classification of infection status.
CT1_results <- CT1_all_raw |> 
  select(ref_id,
         household_id, 
         PCR_enroll_Swab_Result_Sars_CoV_1,
         PCR_enroll_Swab_Result_Sars_CoV_2,
         PCR_enroll_SALIVA_VIRUS_Result_Sars_CoV_1, 
         PCR_enroll_Stool_Result_Sars_CoV_1,
         PCR_sympt_Swab_Result_Sars_CoV_1, 
         PCR_sympt_Swab_Result_Sars_CoV_2,
         PCR_sympt_SALIVA_VIRUS_Result_Sars_CoV_1,
         PCR_sympt_Stool_Result_Sars_CoV_1,
         PCR_sympt_Stool_Result_Sars_CoV_2,
         PCR_sympt_Swab_Result_Sars_CoV_2, 
         SERO_ENROLLMENT,
         SERO_ENDSTUDY) |>
  mutate(
    # Create a binary result for enrollment NTS samples.
    # A positive result in either duplicate sample is treated as positive.
    NTS_enrollment = case_when(
      PCR_enroll_Swab_Result_Sars_CoV_1 == "POS"|
      PCR_enroll_Swab_Result_Sars_CoV_2 == "POS" ~TRUE,
      PCR_enroll_Swab_Result_Sars_CoV_1 == "NEG"|
      PCR_enroll_Swab_Result_Sars_CoV_2 == "NEG" ~FALSE,
      is.na(PCR_enroll_Swab_Result_Sars_CoV_1) &
      is.na(PCR_enroll_Swab_Result_Sars_CoV_2) ~NA),
    
    # Create a binary result for enrollment saliva samples.
    # Not tested samples are kept as missing.
    Saliva_enrollment = case_when(
      PCR_enroll_SALIVA_VIRUS_Result_Sars_CoV_1 == "POS" ~TRUE,
      PCR_enroll_SALIVA_VIRUS_Result_Sars_CoV_1 == "NEG" ~FALSE,
      is.na(PCR_enroll_SALIVA_VIRUS_Result_Sars_CoV_1)| PCR_enroll_SALIVA_VIRUS_Result_Sars_CoV_1 == "NT" ~NA),
    
    # Create a binary result for enrollment stool samples.
    # This keeps the same coding approach across specimen types.
    Stool_enrollment = case_when(
      PCR_enroll_Stool_Result_Sars_CoV_1 == "POS" ~TRUE,
      PCR_enroll_Stool_Result_Sars_CoV_1 == "NEG" ~FALSE,
      is.na(PCR_enroll_Stool_Result_Sars_CoV_1)| PCR_enroll_Stool_Result_Sars_CoV_1 == "NT" ~NA),
    
    # Create a binary result for NTS samples collected during ARI follow-up.
    # This captures infections detected after enrollment.
    NTS_ARI = case_when(
      PCR_sympt_Swab_Result_Sars_CoV_1 == "POS"|
      PCR_sympt_Swab_Result_Sars_CoV_2 == "POS" ~TRUE,
      PCR_sympt_Swab_Result_Sars_CoV_1 == "NEG"|
      PCR_sympt_Swab_Result_Sars_CoV_2 == "NEG" ~FALSE,
      is.na(PCR_sympt_Swab_Result_Sars_CoV_1) &
      is.na(PCR_sympt_Swab_Result_Sars_CoV_2) ~NA),
    
    # Create a binary result for saliva samples collected during ARI follow-up.
    Saliva_ARI = case_when(
      PCR_sympt_SALIVA_VIRUS_Result_Sars_CoV_1 == "POS" ~TRUE,
      PCR_sympt_SALIVA_VIRUS_Result_Sars_CoV_1 == "NEG" ~FALSE,
      is.na(PCR_sympt_SALIVA_VIRUS_Result_Sars_CoV_1)| PCR_sympt_SALIVA_VIRUS_Result_Sars_CoV_1 == "NT" ~NA),
    
    # Create a binary result for stool samples collected during ARI follow-up.
    Stool_ARI = case_when(
      PCR_sympt_Stool_Result_Sars_CoV_1 == "POS"|
      PCR_sympt_Stool_Result_Sars_CoV_2 == "POS" ~TRUE,
      PCR_sympt_Stool_Result_Sars_CoV_1 == "NEG"|
      PCR_sympt_Stool_Result_Sars_CoV_2 == "NEG" ~FALSE,
      is.na(PCR_sympt_Stool_Result_Sars_CoV_1) &
      is.na(PCR_sympt_Stool_Result_Sars_CoV_2) ~NA),
    
    # Define seroconversion between enrollment and end of study.
    # Negative at baseline and positive at end of follow-up.
    # If either sample is missing, seroconversion is set to missing. 
    Sero_conversion = case_when(
      is.na(SERO_ENROLLMENT) | is.na(SERO_ENDSTUDY) ~NA,
      SERO_ENROLLMENT == "Negative"& SERO_ENDSTUDY == "Positive" ~TRUE, TRUE ~FALSE
    )
  ) |>
  rowwise() |>
  mutate(
    # Create one overall SARS-CoV-2 positivity variable.
    # A participant is positive if any available PCR or serology result is positive.
    # Participants with no available test results remain missing.
    Any_positivity = case_when(
      sum(!is.na(c_across(c(
        NTS_enrollment,
        Saliva_enrollment,
        Stool_enrollment,
        NTS_ARI,
        Saliva_ARI,
        Stool_ARI, 
        Sero_conversion
      )))) == 0 ~NA, 
      any(c_across(c(
        NTS_enrollment,
        Saliva_enrollment,
        Stool_enrollment,
        NTS_ARI, 
        Saliva_ARI,
        Stool_ARI,
        Sero_conversion
      )) == TRUE, na.rm = TRUE) ~ TRUE,
      TRUE ~ FALSE
    )) |> 
  ungroup() 

# Select the main participant and household variables.
# Keep one record per participant.
CT1_all <- CT1_all_raw |>
  select(
    ref_id,
    household_id,
    startDate,
    Index,
    Age,
    Seks,
    chronic_diseases, 
    vaccindata,
    SYMPT, 
    ARIFollowup, 
    N_Household,
    INDEX_DETAILS_Date_DIAG_refDay,
    PCR_enroll_Swab_Collection_date_1,
    PCR_enroll_Swab_Collection_date_2,
    PCR_enroll_Swab_CT_Sars_CoV_inhouse_1,
    PCR_enroll_Swab_CT_Sars_CoV_inhouse_2
  ) |>
  distinct(ref_id, .keep_all = TRUE)

# Select the MLPA variables needed for co-infection classification.
# Rename the IDs to match the main dataset before merging.
CT1_MLPA <- CT1_MLPA |>
  select(
    patinfo_ID,
    patinfo_householdID,
    lab_Samplemoment, 
    lab_sample_available,
    lab_SARS_CoV_2sample,
    lab_SARS_CoV,
    lab_adeno,
    lab_boca,
    lab_rhino,
    lab_Entero,
    lab_rhino_entero,
    lab_infl,
    lab_RSV,
    lab_hMPV,
    lab_MERS_CoV,
    lab_Parecho,
    lab_Pinfl1_4,
    lab_cor,
    lab_corNL63HKU1,
    lab_cor229E,
    lab_corOC43
  ) |>
  rename(
    `ref_id` = patinfo_ID,
    `household_id` = patinfo_householdID
  ) 

# Merge the participant, SARS-CoV-2, and MLPA datasets.
# This creates the main analysis file.
CT1_merged <- CT1_all |>
  left_join(CT1_results, by = c( "ref_id", "household_id")) |>
  left_join(CT1_MLPA, by = c("ref_id", "household_id")) |>
  mutate(
    # Add the cohort name.
    Cohort = "RECOVER",
    
    # Recode participant role.
    Index = fct_recode(
      Index,
      "Index" = "Index",
      "Household member" = "Household_member"
    ),
    
    # Recode sex into labelled categories.
    Sex = fct_recode(
      Seks,
      "Female" = "F",
      "Male" = "M"
    ),
    
    # Collapse chronic disease status into a binary comorbidity variable.
    Comorbidities = case_when(
      chronic_diseases == "No" ~ "No comorbidities",
      chronic_diseases == "Yes" ~ "Any comorbidities",
      TRUE ~ NA_character_
    ),
    
    # Recode symptom status into ARI versus no ARI.
    Symptom_status = case_when(
      SYMPT == "ARI" ~ "ARI",
      SYMPT %in% c("No symptoms", "Mild symptoms") ~ "No ARI",
      TRUE ~ NA_character_
    ),
    
    # Recode vaccination status.
    # In this script, missing vaccination data are grouped with "No".
    Vaccinated = case_when(
      vaccindata == "Yes" ~ "Yes",
      vaccindata == "No" ~ "No",
      is.na(vaccindata) ~ "No",
      TRUE ~ NA_character_
    ),
    
    # Categorise household size.
    Household_size_category = case_when(
      N_Household == 2 ~ "2",
      N_Household == 3 ~ "3",
      N_Household == 4 ~ "4",
      N_Household > 4 ~ "More than 4",
      TRUE ~ NA_character_
    ),
    
    # Create age groups for descriptive analyses.
    Age_group = case_when(
      Age < 12 ~"Below 12",
      Age >= 12 & Age <= 18 ~ "12-18",
      Age > 18 ~ "Above 18"
    ), 
    
    # Convert start date to Date format.
    startDate = as.Date(startDate),
    
    # Assign a SARS-CoV-2 variant period based on calendar time.
    Variant_period= case_when(
      startDate >= as.Date("2020-03-01") & startDate <= as.Date("2020-11-30") ~"Wildtype",
      startDate >= as.Date("2020-12-01") & startDate <= as.Date("2021-06-30") ~"Alpha",
      startDate >= as.Date("2021-07-01") & startDate <= as.Date("2021-12-31") ~"Delta",
      startDate >= as.Date("2022-01-01") & startDate <= as.Date("2024-04-21") ~"Omicron",
      TRUE ~ NA_character_
    ),
    
    # Create time variables for seasonal classification.
    year = year(startDate),
    month = month(startDate, label = TRUE, abbr = TRUE),
    month_num = month(startDate),
    
    # Classify the inclusion season.
    season = case_when(
      month_num %in% c(12,1,2) ~"Winter",
      month_num %in% c(3,4,5) ~"Spring",
      month_num %in% c(6,7,8) ~"Summer",
      month_num %in% c(9,10,11) ~"Autumn"
    ),
    
    # Create a more detailed season label including year.
    Inclusion_season = case_when(
      month_num == 12 ~paste0("Winter (Dec ", year, " - Feb ", year + 1, ")"),
      month_num %in% c(1,2) ~paste0("Winter (Dec ", year -1 ," - Feb ",year, ")"),
      month_num %in% c(3,4,5) ~paste0("Spring (Mar ", year," - May ",year, ")"),
      month_num %in% c(6,7,8) ~paste0("Summer (Jun ", year," - Aug ",year, ")"),
      month_num %in% c(9,10,11) ~paste0("Autumn (Sep ", year," - Nov ",year, ")")
    ),
    
    # Convert the index diagnosis date and enrollment swab date to Date format.
    # These dates are needed to define the co-infection time window.
    Index_date = as.Date(INDEX_DETAILS_Date_DIAG_refDay, format = "%Y-%m-%d"),
    Swab_date = as.Date(PCR_enroll_Swab_Collection_date_1, format = "%d-%m-%Y"),
    
    # Check whether the swab was collected within 0 to 2 days of the index date.
    # This matches the study definition of co-infection timing.
    Timeframe = (Swab_date - Index_date) >= 0 & (Swab_date - Index_date) <= 2,
    
    # Identify whether at least one additional virus was detected.
    Viruses_CT1 = as.numeric(if_any(all_of(virus_columns), ~.== 1)),
    
    # Define viral co-infection in index cases.
    # A co-infection is an additional virus detected within 2 days of SARS-CoV-2 infection.
    Viral_coinfection = case_when(
      Viruses_CT1 == 1 & Timeframe == TRUE ~ "Viral co-infection",
      TRUE ~ "No co-infection"
    )
  )

# Keep the variables needed for the cleaned analysis dataset.
CT1_merged_clean <- CT1_merged |>
  select(
    ref_id,
    household_id,
    startDate,
    Cohort,
    Index,
    Age,
    Age_group,
    Sex,
    Comorbidities,
    Vaccinated,
    Symptom_status,
    N_Household,
    Household_size_category,
    Variant_period,
    Inclusion_season,
    NTS_enrollment,
    Saliva_enrollment,
    Stool_enrollment, 
    NTS_ARI,
    Saliva_ARI, 
    Stool_ARI,
    Sero_conversion,
    Any_positivity,
    Viruses_CT1,
    Viral_coinfection,
    all_of(virus_columns),
    PCR_enroll_Swab_CT_Sars_CoV_inhouse_1,
    PCR_enroll_Swab_CT_Sars_CoV_inhouse_2
  )

# Identify household members with missing overall positivity.
CT1_missing <- CT1_merged_clean |> 
  filter(Index == "Household member") |> 
  filter(is.na(Any_positivity))

# Exclude participants with missing overall positivity.
# A defined SARS-CoV-2 outcome is needed for transmission analyses.
CT1_clean <- CT1_merged_clean |> 
  filter(!is.na(Any_positivity))

# Identify households with more than one index case.
# Determined by counting the number of unique participants classified as index within each household_id. 
multi_index_CT1 <- CT1_clean |> 
  filter(Index == "Index") %>%
  distinct(household_id, ref_id) |>
  count(household_id) |>
  filter(n > 1) |>
  pull(household_id)

# Identify households in which no participants other than the index case were included. 
# These households do not contain any participants with the status "Household member".
# Determined by checking whether each household_id contained at least one participant classified as household member. 
no_members_CT1 <- CT1_clean |>
  group_by(household_id, ref_id) |>
  summarise(has_member = any(Index== "Household member"), .groups = "drop") |>
  group_by(household_id) |>
  summarise(has_any_member = any(has_member), .groups = "drop") |>
  filter(!has_any_member) |>
  pull(household_id)

# Restrict to index cases with available MLPA results, because co-infection status
# can only be determined for participants with non-missing MLPA data.
index_MLPA_CT1 <- CT1_clean |> 
  filter(Index == "Index", !is.na(Viruses_CT1))

# Create the subset of viral co-infected index cases.
# Reshape the virus panel to identify which co-infecting virus was detected.
index_coinf_CT1 <- index_MLPA_CT1 |>
  filter(Viral_coinfection == "Viral co-infection") |> 
  mutate(`Coinfection status` = "Viral co-infected group") |>
  pivot_longer(
    cols = all_of(virus_columns),
    names_to = "Co-infecting virus",
    values_to = "Result"
  ) |>
  filter(Result == 1) |>
  mutate(
    `Co-infecting virus` = recode(`Co-infecting virus`, !!!virus_labels)
  ) |>
  select(-Result) |> 
  distinct(ref_id, .keep_all = TRUE)

# Create the subset of index cases without viral co-infection.
index_no_coinf_CT1 <- index_MLPA_CT1 |>
  filter(Viral_coinfection == "No co-infection") |> 
  mutate(`Coinfection status` = "Mono-infected group") 

# Summarise the virus findings for mono-infected index cases.
index_no_coinf_CT1 <- index_no_coinf_CT1 |>
  pivot_longer(all_of(virus_columns),
               names_to = "Virus", values_to = "Result") |>
  mutate(Virus = 
           if_else(
             Result == 1, recode(`Virus`, !!!virus_labels), NA_character_)) |> 
  group_by(ref_id) |>
  summarise(Virus = na.omit(Virus) |>
              unique() %>% paste(collapse = " "),.groups = "drop") |>
  right_join(index_no_coinf_CT1, by = "ref_id") |> 
  distinct(ref_id, .keep_all = TRUE)

# Select household members from households with a co-infected index case.
household_members_coinf_CT1 <- CT1_clean |>
  filter(
    Index == "Household member",
    household_id %in% index_coinf_CT1$household_id
  ) |>
  mutate(Group = "Viral co-infected group")

# Summarise the virus findings for household members in co-infected households.
household_members_coinf_CT1 <- household_members_coinf_CT1|>
  pivot_longer(all_of(virus_columns),
               names_to = "Virus", 
               values_to = "Result")|>
  mutate(`Virus` = 
           if_else(
             Result == 1, recode(`Virus`, !!!virus_labels), NA_character_)) |>
  group_by(ref_id) |> 
  summarise(`Virus` = na.omit( `Virus`) |> 
              unique() |>
              paste(collapse = " "),
            .groups = "drop") %>% 
  right_join(household_members_coinf_CT1, by = "ref_id") |>
  distinct(ref_id, .keep_all = TRUE)

# Select household members from households with a mono-infected index case.
household_members_no_coinf_CT1 <- CT1_clean |>
  filter(
    Index == "Household member",
    household_id %in% index_no_coinf_CT1$household_id
  ) |>
  mutate(Group = "Mono-infected group") 

# Summarise the virus findings for household members in mono-infected households.
household_members_no_coinf_CT1 <- household_members_no_coinf_CT1|>
  pivot_longer(all_of(virus_columns),
               names_to = "Virus", 
               values_to = "Result")|>
  mutate(`Virus` = 
           if_else(
             Result == 1, recode(`Virus`, !!!virus_labels), NA_character_)) |>
  group_by(ref_id) |> 
  summarise(`Virus` = na.omit( `Virus`) |> 
              unique() |>
              paste(collapse = " "),
            .groups = "drop") %>% 
  right_join(household_members_no_coinf_CT1, by = "ref_id") |>
  distinct(ref_id, .keep_all = TRUE)

# Save the cleaned datasets and analysis subsets.
saveRDS(CT1_clean, "E_ResearchData/Master files/CORONAthuis 1/CT1_clean.rds")
saveRDS(CT1_missing, "E_ResearchData/Master files/CORONAthuis 1/CT1_missing.rds")
saveRDS(index_coinf_CT1, "E_ResearchData/Master files/CORONAthuis 1/index_coinf_CT1.rds")
saveRDS(index_no_coinf_CT1, "E_ResearchData/Master files/CORONAthuis 1/index_no_coinf_CT1.rds")
saveRDS(household_members_coinf_CT1, "E_ResearchData/Master files/CORONAthuis 1/household_members_coinf_CT1.rds")
saveRDS(household_members_no_coinf_CT1, "E_ResearchData/Master files/CORONAthuis 1/household_members_no_coinf_CT1.rds")

#################### END  #################### 
