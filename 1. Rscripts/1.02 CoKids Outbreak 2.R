##########

## Goal: CoKids Outbreak 1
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

# Import datasets.
CK_participants_raw <- read.csv("C:/Users/Femke.Toekiran/Documents/studies_data/Cokids/20220422 COKids Participant Final.csv")
CK_diaries <- read.csv("C:/Users/Femke.Toekiran/Documents/studies_data/Cokids/20220221 COKids Diaries Final.csv", sep = ";")
CK_MLPA <- readxl::read_excel("C:/Users/Femke.Toekiran/Documents/studies_data/Cokids/20240508 - additional sampling Cokids MLPA_final_mdh.xlsx")

# List the virus variables from the MLPA panel.
# These variables are used to identify additional viruses besides SARS-CoV-2.
virus_columns <- c(
  "outbreak_2_knw_start_uitslag_mlpa_adeno",
  "outbreak_2_knw_start_uitslag_mlpa_boca",
  "outbreak_2_knw_start_uitslag_mlpa_hmpv",
  "outbreak_2_knw_start_uitslag_mlpa_rhino" ,
  "outbreak_2_knw_start_uitslag_mlpa_corOC43",
  "outbreak_2_knw_start_uitslag_mlpa_corNL63HKU1",
  "outbreak_2_knw_start_uitslag_mlpa_cor229E",
  "outbreak_2_knw_start_uitslag_mlpa_flua",
  "outbreak_2_knw_start_uitslag_mlpa_flub",
  "outbreak_2_knw_start_uitslag_mlpa_fluaH1N1",
  "outbreak_2_knw_start_uitslag_mlpa_pflu1",
  "outbreak_2_knw_start_uitslag_mlpa_pflu2",
  "outbreak_2_knw_start_uitslag_mlpa_pflu3" ,
  "outbreak_2_knw_start_uitslag_mlpa_pflu4",
  "outbreak_2_knw_start_uitslag_mlpa_rsva",
  "outbreak_2_knw_start_uitslag_mlpa_rsvb")

# Add readable names for the virus variables.
virus_labels <- c(
  "outbreak_2_knw_start_uitslag_mlpa_adeno" = "Adenovirus",
  "outbreak_2_knw_start_uitslag_mlpa_boca" = "Bocavirus",
  "outbreak_2_knw_start_uitslag_mlpa_hmpv" = "hmpv",
  "outbreak_2_knw_start_uitslag_mlpa_rhino" = "Rhinovirus" ,
  "outbreak_2_knw_start_uitslag_mlpa_corOC43" = "Corona OC43",
  "outbreak_2_knw_start_uitslag_mlpa_corNL63HKU1" = "Corona NL63/HKU1",
  "outbreak_2_knw_start_uitslag_mlpa_cor229E" = "Corona 229E",
  "outbreak_2_knw_start_uitslag_mlpa_flua" = "Influenza A",
  "outbreak_2_knw_start_uitslag_mlpa_flub" = "Influenza B",
  "outbreak_2_knw_start_uitslag_mlpa_fluaH1N1" = "Influenza A H1N1",
  "outbreak_2_knw_start_uitslag_mlpa_pflu1" = "Parainfluenza 1",
  "outbreak_2_knw_start_uitslag_mlpa_pflu2" = "Parainfluenza 2",
  "outbreak_2_knw_start_uitslag_mlpa_pflu3" = "Parainfluenza 3" ,
  "outbreak_2_knw_start_uitslag_mlpa_pflu4" = "Parainfluenza 4",
  "outbreak_2_knw_start_uitslag_mlpa_rsva" = "RSV A",
  "outbreak_2_knw_start_uitslag_mlpa_rsvb" = "RSV B")

# Select the PCR and serology variables needed to define SARS-CoV-2 positivity.
CK2_results <- CK_participants_raw |> 
  select(ref_id, 
         outbreak_2_knw_start_uitslag, outbreak_2_speeksel_start_uitslag, outbreak_2_ontl_dag_0_uitslag,
         outbreak_2_knw_ARI_1_uitslag, outbreak_2_knw_ARI_2_uitslag, outbreak_2_knw_ARI_3_uitslag, 
         outbreak_2_speeksel_ARI_1_uitslag, outbreak_2_speeksel_ARI_2_uitslag, outbreak_2_speeksel_ARI_3_uitslag, 
         outbreak_2_speeksel_ARI_4_uitslag, outbreak_2_speeksel_dag_7_uitslag,outbreak_2_speeksel_dag_14_uitslag, 
         outbreak_2_speeksel_dag_21_uitslag, outbreak_2_speeksel_dag_28_uitslag, outbreak_2_ontl_dag_7_uitslag, 
         outbreak_2_ontl_dag_14_uitslag, outbreak_2_ontl_dag_21_uitslag, outbreak_2_ontl_dag_28_uitslag,
         outbreak_2_bloed_start_uitslag_1, outbreak_2_bloed_end_uitslag_1, outbreak_2_bloed_start_uitslag_2, outbreak_2_bloed_end_uitslag_2) |>
  rowwise() |>
  mutate(
    # Convert ARI NTS results to character format before combining them.
    # This ensures consistent comparison of repeated test values.
    across(starts_with("outbreak_2_knw_ARI_"), as.character),
    
    # Create a binary result for enrollment NTS samples.
    NTS_enrollment = case_when(
      outbreak_2_knw_start_uitslag == "p" ~TRUE,
      outbreak_2_knw_start_uitslag == "neg" ~FALSE, TRUE ~NA),
    
    # Create a binary result for enrollment saliva samples.
    # Values 1 and 2 are both considered positive.
    # 1 = one target positive, 2 = both targets positive (E gene and nCoV). 
    Saliva_enrollment = case_when(
      outbreak_2_speeksel_start_uitslag %in% c(1,2) ~TRUE,
      outbreak_2_speeksel_start_uitslag == 0 ~FALSE, TRUE ~NA),
    
    # Create a binary result for enrollment stool samples.
    # Values 1 and 2 are both considered positive.
    # 1 = one target positive, 2 = both targets positive (E gene and nCoV).
    Stool_enrollment = case_when(
      outbreak_2_ontl_dag_0_uitslag %in% c(1,2) ~TRUE,
      outbreak_2_ontl_dag_0_uitslag == 0 ~FALSE, TRUE ~NA),
    
    # Create a binary result for NTS samples collected during ARI follow-up.
    # This captures infections detected after enrollment.
    NTS_ARI = case_when(
      any(c_across(starts_with("outbreak_2_knw_ARI_")) == "p") ~TRUE,
      any(c_across(starts_with("outbreak_2_knw_ARI_")) == "neg") ~FALSE, TRUE ~ NA),
    
    # Create a binary result for saliva samples collected during ARI follow-up.
    # Values 1 and 2 are both considered positive.
    # 1 = one target positive, 2 = both targets positive (E gene and nCoV).
    Saliva_ARI = case_when(
      any(c_across(starts_with("outbreak_2_speeksel_ARI_")) %in% c(1,2)) ~TRUE,
      any(c_across(starts_with("outbreak_2_speeksel_ARI_")) == 0) ~FALSE, TRUE ~ NA),
    
    # Create binary results for saliva samples collected during follow-up.
    # Values 1 and 2 are both considered positive.
    # 1 = one target positive, 2 = both targets positive (E gene and nCoV).
    Saliva_D7 = case_when(
      outbreak_2_speeksel_dag_7_uitslag %in% c(1,2) ~TRUE,
      outbreak_2_speeksel_dag_7_uitslag == 0 ~FALSE, TRUE ~NA),
    Saliva_D14 = case_when(
      outbreak_2_speeksel_dag_14_uitslag %in% c(1,2) ~TRUE,
      outbreak_2_speeksel_dag_14_uitslag == 0 ~FALSE, TRUE ~NA),
    Saliva_D21 = case_when(
      outbreak_2_speeksel_dag_21_uitslag %in% c(1,2) ~TRUE,
      outbreak_2_speeksel_dag_21_uitslag == 0 ~FALSE, TRUE ~NA),
    Saliva_D28 = case_when(
      outbreak_2_speeksel_dag_28_uitslag %in% c(1,2) ~TRUE,
      outbreak_2_speeksel_dag_28_uitslag == 0 ~FALSE, TRUE ~NA),
    
    # Create binary results for stool samples collected during follow-up.
    # Values 1 and 2 are both considered positive.
    # 1 = one target positive, 2 = both targets positive (E gene and nCoV).
    Stool_D7 = case_when(
      outbreak_2_ontl_dag_7_uitslag %in% c(1,2) ~TRUE,
      outbreak_2_ontl_dag_7_uitslag == 0 ~FALSE, TRUE ~NA),
    Stool_D14 = case_when(
      outbreak_2_ontl_dag_14_uitslag %in% c(1,2) ~TRUE,
      outbreak_2_ontl_dag_14_uitslag == 0 ~FALSE, TRUE ~NA),
    Stool_D21 = case_when(
      outbreak_2_ontl_dag_21_uitslag %in% c(1,2) ~TRUE,
      outbreak_2_ontl_dag_21_uitslag == 0 ~FALSE, TRUE ~NA),
    Stool_D28 = case_when(
      outbreak_2_ontl_dag_28_uitslag %in% c(1,2) ~TRUE,
      outbreak_2_ontl_dag_28_uitslag == 0 ~FALSE, TRUE ~NA),
    
    # Define seroconversion based on paired blood samples:
    # Negative at baseline and positive at end of follow-up
    Sero_conversion = case_when(
      (is.na(outbreak_2_bloed_start_uitslag_1) & is.na(outbreak_2_bloed_start_uitslag_2)) |
        (is.na(outbreak_2_bloed_end_uitslag_1) & is.na(outbreak_2_bloed_end_uitslag_2)) ~NA, 
      (outbreak_2_bloed_start_uitslag_1 == "negative" | outbreak_2_bloed_start_uitslag_2 == "negative") &
        (outbreak_2_bloed_end_uitslag_1 == "positive" | outbreak_2_bloed_end_uitslag_2 == "positive") ~TRUE,
      outbreak_2_bloed_end_uitslag_1 == "negative" | outbreak_2_bloed_end_uitslag_2 == "negative" ~FALSE, TRUE ~ FALSE)
  )|>
  mutate(
    # Create one overall SARS-CoV-2 positivity variable.
    # A participant is positive if any available PCR or serology result is positive.
    # Participants with no available test results remain missing.
    Any_positivity = case_when(
      sum(!is.na(c_across(c(
        NTS_enrollment,
        NTS_ARI,
        Saliva_enrollment,
        Saliva_D7,
        Saliva_D14,
        Saliva_D21,
        Saliva_D28,
        Stool_enrollment,
        Stool_D7,
        Stool_D14,
        Stool_D21,
        Stool_D28,
        Sero_conversion
      )))) == 0 ~NA, 
      any(c_across(c(
        NTS_enrollment,
        NTS_ARI,
        Saliva_enrollment,
        Saliva_D7,
        Saliva_D14,
        Saliva_D21,
        Saliva_D28,
        Stool_enrollment,
        Stool_D7,
        Stool_D14,
        Stool_D21,
        Stool_D28,
        Sero_conversion
      )) == TRUE, na.rm = TRUE) ~ TRUE,
      TRUE ~ FALSE
    )) |> ungroup()

# Restrict to SARS-CoV-2 outbreak episodes and select the main participant variables.
CK2_participants <- CK_participants_raw |>
  filter(Outbreak_2_Type == "SARS-CoV-2") |>
  select(
    ref_id,
    household_id,
    Age,
    Seks,
    chronic_diseases,
    vaccine_type,
    HH_n_household,
    contains("outbreak_2")
  ) 

# Select the diary variable used to define symptom status.
CK_diaries <- CK_diaries |>
  filter(Outbreak == "Outbreak_2") |>
  select(
    ref_id,
    Outbreak_Episode_ARI
  ) |>
  distinct(ref_id, .keep_all = TRUE)

# Merge the data.
# This creates the main analysis dataset.
CK2_merged <- CK2_participants |> 
  left_join(CK_diaries, by = "ref_id") |>
  left_join(CK2_results, by = "ref_id") |> 
  mutate(
    # Add the cohort name.
    Cohort = "CoKids",
    
    # Recode participant role.
    Index = as.character(outbreak_2_index),
    Index = fct_recode(
      Index,
      "Index" = "TRUE",
      "Household member" = "FALSE"
    ),
    
    # Recode sex into labelled categories.
    Sex = fct_recode(
      Seks,
      "Female" = "F",
      "Male" = "M"
    ),
    
    # Collapse chronic disease status into a binary comorbidity variable.
    Comorbidities = case_when(
      chronic_diseases == "Nee" ~ "No comorbidities",
      chronic_diseases == "Ja" ~ "Any comorbidities",
      TRUE ~ NA_character_
    ),
    
    # Recode symptom status into ARI versus no ARI.
    Symptom_status = case_when(
      Outbreak_Episode_ARI == "ARI" ~ "ARI",
      Outbreak_Episode_ARI %in% c("Mild symptoms", "Asymptomatic") ~ "No ARI",
      TRUE ~ NA_character_
    ),
    
    # Recode vaccination status.
    # In this script, participants with a recorded vaccine type are classified as vaccinated.
    Vaccinated = if_else(!is.na(vaccine_type), "Yes", "No"),
    
    # Categorise household size.
    # Household size affects the opportunity for within-household transmission.
    Household_size_category = case_when(
      HH_n_household == 2 ~ "2",
      HH_n_household == 3 ~ "3",
      HH_n_household == 4 ~ "4",
      HH_n_household > 4 ~ "More than 4",
      TRUE ~ NA_character_
    ),
    
    # Create age groups for descriptive analyses.
    Age_group = case_when(
      Age < 12 ~"Below 12",
      Age >= 12 & Age <= 18 ~ "12-18",
      Age > 18 ~ "Above 18"
    ), 
    
    # Convert start date to Date format.
    startDate = as.Date(startDate_Outbreak_2, format = "%d-%m-%Y"),
    
    # Assign a SARS-CoV-2 variant period based on calendar time.
    Variant_period= case_when(
      startDate >= as.Date("2020-03-01") & startDate <= as.Date("2020-11-30") ~"Wildtype",
      startDate >= as.Date("2020-12-01") & startDate <= as.Date("2021-06-30") ~"Alpha",
      startDate >= as.Date("2021-07-01") & startDate <= as.Date("2021-12-31") ~"Delta",
      startDate >= as.Date("2022-01-01") & startDate <= as.Date("2024-04-21") ~"Omicron",
      TRUE ~ NA_character_
    ),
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
    
    # Identify whether at least one additional virus was detected.
    Viruses_CK2 = as.numeric(if_any(all_of(virus_columns), ~.== "p")),
    
    # Define viral co-infection in index cases.
    # A co-infection is based on detection of at least one additional virus.
    Viral_coinfection = case_when(
      Viruses_CK2 == 1 ~ "Viral co-infection",
      TRUE ~ "No co-infection"
    )
  )

# Keep the variables needed for the cleaned analysis dataset.
CK2_merged_clean <- CK2_merged |>
  select(
    ref_id,
    household_id,
    startDate,
    Cohort,
    Index,
    outbreak_2_index,
    Outbreak_2_index_2,
    Age,
    Age_group,
    Sex,
    Comorbidities,
    Vaccinated,
    Symptom_status,
    Outbreak_Episode_ARI,
    HH_n_household,
    Household_size_category,
    Variant_period,
    Inclusion_season,
    NTS_enrollment,
    NTS_ARI,
    Saliva_enrollment,
    Saliva_ARI,
    Saliva_D7,
    Saliva_D14,
    Saliva_D21,
    Saliva_D28,
    Stool_enrollment,
    Stool_D7,
    Stool_D14,
    Stool_D21,
    Stool_D28,
    Sero_conversion,
    Any_positivity,
    Viruses_CK2,
    Viral_coinfection,
    all_of(virus_columns),
    outbreak_2_knw_start_uitslag_cp
  )

# Identify household members with missing overall positivity.
CK2_missing <- CK2_merged_clean |> filter(Index == "Household member") |> filter(is.na(Any_positivity))

# Exclude participants with missing overall positivity.
# A defined SARS-CoV-2 outcome is needed for transmission analyses.
CK2_clean <- CK2_merged_clean |> filter(!is.na(Any_positivity))

# Identify households with more than one index case.
multi_index_CK2 <- CK2_clean |> filter(Index == "Index") %>%
  distinct(household_id, ref_id) |>
  count(household_id) |>
  filter(n > 1) |>
  pull(household_id)

# Identify households in which no participants other than the index case were included. 
# These households do not contain any participants with the status "Household member".
# And therefore cannot contribute to household transmission analyses. 
no_members_CK2 <- CK2_clean |>
  group_by(household_id, ref_id) |>
  summarise(has_member = any(Index== "Household member"), .groups = "drop") |>
  group_by(household_id) |>
  summarise(has_any_member = any(has_member), .groups = "drop") |>
  filter(!has_any_member) |>
  pull(household_id)

# Restrict to index cases with available MLPA results, because co-infection status
# can only be determined for participants with non-missing MLPA data.
index_MLPA_CK2 <- CK2_clean |> filter(Index == "Index", !is.na(Viruses_CK2)) |> 
  distinct(ref_id, .keep_all = TRUE)

# Create the subset of viral co-infected index cases.
index_coinf_CK2 <- index_MLPA_CK2 |>
  filter(Viral_coinfection == "Viral co-infection") |> 
  mutate(`Coinfection status` = "Viral co-infected group") |>
  pivot_longer(
    cols = all_of(virus_columns),
    names_to = "Co-infecting virus",
    values_to = "Result"
  ) |>
  filter(Result == "p") |>
  mutate(
    `Co-infecting virus` = recode(`Co-infecting virus`, !!!virus_labels)
  ) |>
  select(-Result) |> 
  distinct(ref_id, .keep_all = TRUE)

# Create the subset of index cases without viral co-infection.
index_no_coinf_CK2 <- index_MLPA_CK2 |>
  filter(Viral_coinfection == "No co-infection") |> 
  mutate(`Coinfection status` = "Mono-infected group") 

# Summarise the virus findings for mono-infected index cases.
index_no_coinf_CK2 <- index_no_coinf_CK2 |>
  pivot_longer(all_of(virus_columns),
               names_to = "Virus", values_to = "Result") |>
  mutate(Virus = 
           if_else(
             Result == "p", recode(`Virus`, !!!virus_labels), NA_character_)) |> 
  group_by(ref_id) |>
  summarise(Virus = na.omit(Virus) |>
              unique() %>% paste(collapse = " "),.groups = "drop") |>
  right_join(index_no_coinf_CK2, by = "ref_id")|> 
  distinct(ref_id, .keep_all = TRUE)

# Select household members from households with a viral co-infected index case.
household_members_coinf_CK2 <- CK2_clean |>
  filter(
    Index == "Household member",
    household_id %in% index_coinf_CK2$household_id
  ) |>
  mutate(Group = "Viral co-infected group")

# Summarise the virus findings for household members in viral co-infected households.
household_members_coinf_CK2 <- household_members_coinf_CK2|>
  pivot_longer(all_of(virus_columns),
               names_to = "Virus", 
               values_to = "Result")|>
  mutate(`Virus` = 
           if_else(
             Result == "p", recode(`Virus`, !!!virus_labels), NA_character_)) |>
  group_by(ref_id) |> 
  summarise(`Virus` = na.omit( `Virus`) |> 
              unique() |>
              paste(collapse = " "),
            .groups = "drop") %>% right_join(household_members_coinf_CK2, by = "ref_id") |>
  distinct(ref_id, .keep_all = TRUE)

# Select household members from households with a mono-infected index case.
household_members_no_coinf_CK2 <- CK2_clean |>
  filter(
    Index == "Household member",
    household_id %in% index_no_coinf_CK2$household_id
  ) |>
  mutate(Group = "Mono-infected group") 

# Summarise the virus findings for household members in mono-infected households.
household_members_no_coinf_CK2 <- household_members_no_coinf_CK2|>
  pivot_longer(all_of(virus_columns),
               names_to = "Virus", 
               values_to = "Result")|>
  mutate(`Virus` = 
           if_else(
             Result == "p", recode(`Virus`, !!!virus_labels), NA_character_)) |>
  group_by(ref_id) |> 
  summarise(`Virus` = na.omit( `Virus`) |> 
              unique() |>
              paste(collapse = " "),
            .groups = "drop") %>% right_join(household_members_no_coinf_CK2, by = "ref_id") |>
  distinct(ref_id, .keep_all = TRUE)

# Save the cleaned datasets and analysis subsets.
saveRDS(CK2_clean, "E_ResearchData/Master files/CoKids/CK2_clean.rds")
saveRDS(CK2_missing, "E_ResearchData/Master files/CoKids/CK2_missing.rds")
saveRDS(index_coinf_CK2, "E_ResearchData/Master files/CoKids/index_coinf_CK2.rds")
saveRDS(index_no_coinf_CK2, "E_ResearchData/Master files/CoKids/index_no_coinf_CK2.rds")
saveRDS(household_members_coinf_CK2, "E_ResearchData/Master files/CoKids/household_members_coinf_CK2.rds")
saveRDS(household_members_no_coinf_CK2, "E_ResearchData/Master files/CoKids/household_members_no_coinf_CK2.rds")

#################### END  #################### 


