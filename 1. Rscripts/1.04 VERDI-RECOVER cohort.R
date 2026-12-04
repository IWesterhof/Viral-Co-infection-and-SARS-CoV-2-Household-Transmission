##########

## Goal: VERDI-RECOVER cohort 
## Started: 07-05-2026
## Last updated: 26-06-2026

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

# Import datasets.
CT2_participants_raw <- read.csv("C:/Users/Femke.Toekiran/Documents/studies_data/CT2/Participant_VERDI.csv")
CT2_samples <- read.csv("C:/Users/Femke.Toekiran/Documents/studies_data/CT2/Samples_VERDI.csv")
CT2_MLPA <- readxl::read_excel("C:/Users/Femke.Toekiran/Documents/studies_data/CT2/231220 Microarray index cases HHS2 and members final.xlsx")

# List the virus variables from the MLPA panel.
# These variables are used to identify additional viruses besides SARS-CoV-2.
virus_columns <- c(
  "SARS_CoV Interpretation",
  "AdV_1of2 Interpretation 1",
  "AdV_2of2 Interpretation 1",
  "HBoV Interpretation",
  "final interpretation HRV",
  "final interpretation influenza",
  "FluA H1 interpretation",
  "FluA H3 Interpretation",
  "FluB Interpretation",
  "RSV_A Interpretation",
  "RSV_B Interpretation",
  "CoV_HKU1 Interpretation",
  "CoV_NL63 Interpretation",
  "CoV_OC43 Interpretation",
  "CoV_229E Interpretation",
  "hMPV Interpretation",
  "PIV1 Interpretation",
  "PIV2 Interpretation",
  "PIV3 Interpretation",
  "PIV4 Interpretation",
  "MERS_CoV Interpretation",
  "HPeV Interpretation",
  "EV_pan Interpretation",
  "EV_D68 Interpretation")

# Add readable names for the virus variables.
virus_labels <- c(
  "SARS_CoV Interpretation" = "SARS-CoV",
  "AdV_1of2 Interpretation 1" = "Adenovirus",
  "AdV_2of2 Interpretation 1" = "Adenovirus",
  "HBoV Interpretation" = "Bocavirus",
  "final interpretation HRV" = "Rhinovirus",
  "final interpretation influenza" = "Influenza A&B",
  "FluA H1 interpretation" = "Influenza A H1",
  "FluA H3 Interpretation" = "Influenza A H3",
  "FluB Interpretation" = "Influenza B",
  "RSV_A Interpretation" = "RSV A",
  "RSV_B Interpretation" = "RSV B",
  "CoV_HKU1 Interpretation" = "Corona HKU1",
  "CoV_NL63 Interpretation" = "Corona NL63",
  "CoV_OC43 Interpretation" = "Corona OC43",
  "CoV_229E Interpretation" = "Corona 229E",
  "hMPV Interpretation" = "hMPV",
  "PIV1 Interpretation" = "Parainfluenza 1",
  "PIV2 Interpretation" = "Parainfluenza 2",
  "PIV3 Interpretation" = "Parainfluenza 3",
  "PIV4 Interpretation" = "Parainfluenza 4",
  "MERS_CoV Interpretation" = "MERS-CoV",
  "HPeV Interpretation" = "Parechovirus",
  "EV_pan Interpretation" = "Enterovirus",
  "EV_D68 Interpretation" = "Enterovirus D68")

# Select the sample variables needed for SARS-CoV-2 and MLPA results.
# Convert sample numbers to lower case to standardise the merge key.
CT2_samples <- CT2_samples |> 
  select(ref_id, start_date,collection_date,samplenumber, sample_type, moment, result, result_ct) |>
  mutate(samplenumber = tolower(samplenumber))

# Select the MLPA variables needed for co-infection classification.
# Convert sample numbers to lower case so they match the sample dataset.
CT2_MLPA <- CT2_MLPA |> 
  select(Serienumber,`final interpretation SARS-CoV-2`,
         `SARS_CoV Interpretation`,`AdV_1of2 Interpretation 1`,`AdV_2of2 Interpretation 1`,
         `HBoV Interpretation`,`final interpretation HRV`,`final interpretation influenza`,
         `FluA H1 interpretation`,`FluA H3 Interpretation`,`FluB Interpretation`,
         `RSV_A Interpretation`,`RSV_B Interpretation`,`CoV_HKU1 Interpretation`,
         `CoV_NL63 Interpretation`,`CoV_OC43 Interpretation`,`CoV_229E Interpretation`,
         `hMPV Interpretation`,`PIV1 Interpretation`,`PIV2 Interpretation`,
         `PIV3 Interpretation`,`PIV4 Interpretation`,`MERS_CoV Interpretation`,
         `HPeV Interpretation`,`EV_pan Interpretation`,`EV_D68 Interpretation`) |>
  mutate(Serienumber = tolower(Serienumber))

# Merge the sample dataset with the MLPA dataset.
# This links SARS-CoV-2 sample results with the respiratory virus panel.
CT2_results <- CT2_samples |> left_join(CT2_MLPA, by = c("samplenumber" = "Serienumber"))

# Select DBS samples at enrollment and end of study.
# These samples are used to define seroconversion.
DBS_samples <- CT2_results |>
  filter(sample_type == "dbs",moment %in% c("start", "end")) |>
  arrange(ref_id, moment) |>
  group_by(ref_id) |>
  summarise(
    DBS_enrollment = last(result[moment== "start"], na_rm = TRUE),
    DBS_end = last(result[moment== "end"], na_rm = TRUE),
    
    # Define seroconversion between enrollment and end of study.
    # Negative at baseline and positive at end of follow-up.
    Sero_conversion = case_when(
      DBS_enrollment == "Negatief" & DBS_end == "Positief" ~TRUE,
      DBS_enrollment %in% c("Positief", "Negatief") & DBS_end %in% c("Positief", "Negatief") ~FALSE, TRUE ~ NA),
    .groups = "drop")

# Select NTS samples across study moments.
# These results are used to track SARS-CoV-2 positivity over follow-up.
NTS_samples <- CT2_results |>
  filter(sample_type == "nts") |>
  group_by(ref_id) %>%
  summarise(
    NTS_enrollment = last(result[moment == "start"], na_rm = TRUE),
    NTS_ARI = last(result[moment == "ari"], na_rm = TRUE),
    NTS_D2 = last(result[moment == "d2"], na_rm = TRUE),
    NTS_D4 = last(result[moment == "d4"], na_rm = TRUE),
    NTS_D7 = last(result[moment == "d7"], na_rm = TRUE),
    NTS_D14 = last(result[moment == "d14"], na_rm = TRUE),
    .groups = "drop"
  )

# Recode NTS results into binary values.
NTS_samples <- NTS_samples |> 
  mutate(across(starts_with("NTS_"),~case_when(
    . == "Positief" ~TRUE,
    . == "Negatief" ~FALSE,
    TRUE ~ NA
  )))

# Select saliva samples across study moments.
# These provide an additional specimen type for SARS-CoV-2 detection.
Saliva_samples <- CT2_results |>
  filter(sample_type == "saliva") |>
  group_by(ref_id) |>
  summarise(
    Saliva_enrollment = last(result[moment == "start"], na_rm = TRUE),
    Saliva_ARI = last(result[moment == "ari"], na_rm = TRUE),
    Saliva_D2 = last(result[moment == "d2"], na_rm = TRUE),
    Saliva_D4 = last(result[moment == "d4"], na_rm = TRUE),
    Saliva_D7 = last(result[moment == "d7"], na_rm = TRUE),
    Saliva_D14 = last(result[moment == "d14"], na_rm = TRUE),
    .groups = "drop"
  )

# Recode saliva results into binary values.
Saliva_samples <- Saliva_samples |>
  mutate(across(starts_with("Saliva_"),~case_when(
    . == "Positief" ~TRUE,
    . == "Negatief" ~FALSE,
    TRUE ~ NA
  )))

# Combine the NTS, saliva, and serology results.
# This creates one file with all SARS-CoV-2 measures per participant.
Sample_results <- CT2_results |>
  left_join(NTS_samples, by = "ref_id") |>
  left_join(Saliva_samples, by = "ref_id") |>
  left_join(DBS_samples, by = "ref_id")

# Create one overall SARS-CoV-2 positivity variable.
# A participant is positive if any available PCR or serology result is positive.
# Participants with no available test results remain missing.
Sample_results <- Sample_results |>
  rowwise() |>
  mutate(Any_positivity = 
           case_when(
             sum(!is.na(c(NTS_enrollment, Saliva_enrollment, NTS_ARI, Saliva_ARI,
                          NTS_D2, NTS_D4, NTS_D7, NTS_D14,
                          Saliva_D2, Saliva_D4, Saliva_D7, Saliva_D14, Sero_conversion))) == 0 ~NA,
             any(c(NTS_enrollment, Saliva_enrollment, NTS_ARI, Saliva_ARI,
                   NTS_D2, NTS_D4, NTS_D7, NTS_D14,
                   Saliva_D2, Saliva_D4, Saliva_D7, Saliva_D14, Sero_conversion) == TRUE, na.rm = TRUE) ~TRUE, TRUE ~FALSE)) |>
  ungroup()

# Select the main participant and household variables.
CT2_participants <- CT2_participants_raw |>
  select(ref_id,
         household_id,
         Index,
         IndexPositive,
         StartDate,
         StartDate1,
         EndDate,
         Gender,
         Age,
         Age_group,
         VaccStatusBaseline,
         vaccines,
         vaccinated,
         infectedbefore,
         B_Chronicdisease_None,
         Sympt, 
         PCR,
         B_HH_n_householdmembers) 

# Merge the participant data with the laboratory results.
# This creates the main analysis dataset.
CT2_merged <- CT2_participants |> 
  left_join(Sample_results, by = "ref_id") |>
  mutate(
    # Add the cohort name.
    Cohort = "VERDI-RECOVER",
    
    # Recode participant role.
    Index = fct_recode(
      Index,
      "Index" = "index",
      "Household member" = "household member"
    ), 
    
    # Recode sex into labelled categories.
    Sex = fct_recode(
      Gender,
      "Female" = "f",
      "Male" = "m"
    ),
    
    # Collapse chronic disease status into a binary comorbidity variable.
    Comorbidities = case_when(
      B_Chronicdisease_None == "No" ~ "No comorbidities",
      B_Chronicdisease_None == "Yes" ~ "Any comorbidities",
      TRUE ~ NA_character_
    ),
    
    # Recode symptom status into ARI versus no ARI.
    Symptom_status = case_when(
      Sympt == "ARI" ~ "ARI",
      Sympt %in% c("Symptoms", "Asymptomatic") ~ "No ARI",
      TRUE ~ NA_character_
    ),
    
    # Recode vaccination status.
    # In this script, missing vaccination data are grouped with "No".
    Vaccinated = case_when(
      vaccinated == "Yes" ~ "Yes",
      vaccinated == "No" ~ "No",
      is.na(vaccinated) ~ "No",
      TRUE ~ NA_character_
    ),
    
    # Categorise household size.
    Household_size_category = case_when(
      B_HH_n_householdmembers == 2 ~ "2",
      B_HH_n_householdmembers == 3 ~ "3",
      B_HH_n_householdmembers == 4 ~ "4",
      B_HH_n_householdmembers > 4 ~ "More than 4",
      TRUE ~ NA_character_
    ),
    
    # Create age groups for descriptive analyses.
    Age_group = case_when(
      Age < 12 ~"Below 12",
      Age >= 12 & Age <= 18 ~ "12-18",
      Age > 18 ~ "Above 18"
    ), 
    
    # Convert start date to Date format.
    startDate = as.Date(StartDate),
    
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
    
    # Convert the index-positive date and sample collection date to Date format.
    # These dates are needed to define the co-infection time window.
    Index_date = as.Date(IndexPositive, format = "%Y-%m-%d"),
    Swab_date = as.Date(collection_date, format = "%Y-%m-%d"),
    
    # Check whether the sample was collected within 0 to 2 days of the index date.
    # This matches the study definition of co-infection timing.
    Timeframe = (Swab_date - Index_date) >= 0 & (Swab_date - Index_date) <= 2,
    
    # Identify whether at least one additional virus was detected.
    Viruses_CT2 = as.numeric(if_any(all_of(virus_columns), ~.== "POS")),
    
    # Define viral co-infection in index cases.
    # A co-infection is an additional virus detected within 2 days of SARS-CoV-2 infection.
    Viral_coinfection = case_when(
      Viruses_CT2 == 1 & Timeframe == TRUE ~ "Viral co-infection",
      TRUE ~ "No co-infection"
    ))

# Keep the variables needed for the cleaned analysis dataset.
CT2_merged_clean <- CT2_merged |>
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
    B_HH_n_householdmembers,
    Household_size_category,
    Variant_period,
    Inclusion_season,
    NTS_enrollment,
    NTS_ARI,
    NTS_D2,
    NTS_D4,
    NTS_D7,
    NTS_D14,
    Saliva_enrollment,
    Saliva_ARI,
    Saliva_D2,
    Saliva_D4,
    Saliva_D7,
    Saliva_D14,
    Sero_conversion,
    Any_positivity,
    Viruses_CT2,
    Viral_coinfection,
    all_of(virus_columns),
    result_ct
  ) 

# Identify household members with missing overall positivity.
CT2_missing <- CT2_merged_clean |> filter(Index == "Household member") |> filter(is.na(Any_positivity))

# Exclude participants with missing overall positivity.
# A defined SARS-CoV-2 outcome is needed for transmission analyses.
CT2_clean <- CT2_merged_clean |> filter(!is.na(Any_positivity))

# Identify households with more than one index case.
# Multiple index cases may make it difficult to attribute household transmission.
multi_index_CT2 <- CT2_clean |> filter(Index == "Index") %>%
  distinct(household_id, ref_id) |>
  count(household_id) |>
  filter(n > 1) |>
  pull(household_id)

# Exclude households with more than one index case.
CT2_clean <- CT2_clean %>% filter(!household_id %in% multi_index_CT2)

# Identify households without any household members.
# These households cannot contribute to household transmission analyses.
no_members_CT2 <- CT2_clean |>
  group_by(household_id, ref_id) |>
  summarise(has_member = any(Index== "Household member"), .groups = "drop") |>
  group_by(household_id) |>
  summarise(has_any_member = any(has_member), .groups = "drop") |>
  filter(!has_any_member) |>
  pull(household_id)

# Exclude households without household members.
CT2_clean <- CT2_clean %>% filter(!household_id %in% no_members_CT2)

# Create the index-case subset with available MLPA data.
# Co-infection status can only be assigned when MLPA results are available.
index_MLPA_CT2 <- CT2_clean |> filter(Index == "Index", !is.na(Viruses_CT2))

# Create the subset of viral co-infected index cases.
# Reshape the virus panel to identify which co-infecting virus was detected.
index_coinf_CT2 <- index_MLPA_CT2 |>
  filter(Viral_coinfection == "Viral co-infection") |> 
  mutate(`Coinfection status` = "Viral co-infected group") |>
  pivot_longer(
    cols = all_of(virus_columns),
    names_to = "Co-infecting virus",
    values_to = "Result"
  ) |>
  filter(Result == "POS") |>
  mutate(
    `Co-infecting virus` = recode(`Co-infecting virus`, !!!virus_labels)
  ) |>
  select(-Result) |> 
  distinct(ref_id, .keep_all = TRUE)

# Create the subset of index cases without viral co-infection.
index_no_coinf_CT2 <- index_MLPA_CT2 |>
  filter(Viral_coinfection == "No co-infection") |> 
  mutate(`Coinfection status` = "Mono-infected group") 

# Summarise the virus findings for mono-infected index cases.
index_no_coinf_CT2 <- index_no_coinf_CT2 |>
  pivot_longer(all_of(virus_columns),
               names_to = "Virus", values_to = "Result") |>
  mutate(Virus = 
           if_else(
             Result == "POS", recode(`Virus`, !!!virus_labels), NA_character_)) |> 
  group_by(ref_id) |>
  summarise(Virus = na.omit(Virus) |>
              unique() %>% paste(collapse = " "),.groups = "drop") |>
  right_join(index_no_coinf_CT2, by = "ref_id")|> 
  distinct(ref_id, .keep_all = TRUE)

# Select household members from households with a viral co-infected index case.
household_members_coinf_CT2 <- CT2_clean |>
  filter(
    Index == "Household member",
    household_id %in% index_coinf_CT2$household_id
  ) |>
  mutate(Group = "Viral co-infected group")

# Summarise the virus findings for household members in viral co-infected households.
household_members_coinf_CT2 <- household_members_coinf_CT2|>
  pivot_longer(all_of(virus_columns),
               names_to = "Virus", 
               values_to = "Result")|>
  mutate(`Virus` = 
           if_else(
             Result == "POS", recode(`Virus`, !!!virus_labels), NA_character_)) |>
  group_by(ref_id) |> 
  summarise(`Virus` = na.omit( `Virus`) |> 
              unique() |>
              paste(collapse = " "),
            .groups = "drop") %>% right_join(household_members_coinf_CT2, by = "ref_id") |>
  distinct(ref_id, .keep_all = TRUE)

# Select household members from households with a mono-infected index case.
household_members_no_coinf_CT2 <- CT2_clean |>
  filter(
    Index == "Household member",
    household_id %in% index_no_coinf_CT2$household_id
  ) |>
  mutate(Group = "Mono-infected group") 

# Summarise the virus findings for household members in mono-infected households.
household_members_no_coinf_CT2 <- household_members_no_coinf_CT2|>
  pivot_longer(all_of(virus_columns),
               names_to = "Virus", 
               values_to = "Result")|>
  mutate(`Virus` = 
           if_else(
             Result == "POS", recode(`Virus`, !!!virus_labels), NA_character_)) |>
  group_by(ref_id) |> 
  summarise(`Virus` = na.omit( `Virus`) |> 
              unique() |>
              paste(collapse = " "),
            .groups = "drop") %>% right_join(household_members_no_coinf_CT2, by = "ref_id") |>
  distinct(ref_id, .keep_all = TRUE)

# Save the cleaned datasets and analysis subsets.
saveRDS(CT2_clean, "E_ResearchData/Master files/CORONAthuis 2/CT2_clean.rds")
saveRDS(CT2_missing, "E_ResearchData/Master files/CORONAthuis 2/CT2_missing.rds")
saveRDS(index_coinf_CT2, "E_ResearchData/Master files/CORONAthuis 2/index_coinf_CT2.rds")
saveRDS(index_no_coinf_CT2, "E_ResearchData/Master files/CORONAthuis 2/index_no_coinf_CT2.rds")
saveRDS(household_members_coinf_CT2, "E_ResearchData/Master files/CORONAthuis 2/household_members_coinf_CT2.rds")
saveRDS(household_members_no_coinf_CT2, "E_ResearchData/Master files/CORONAthuis 2/household_members_no_coinf_CT2.rds")

#################### END  ####################



