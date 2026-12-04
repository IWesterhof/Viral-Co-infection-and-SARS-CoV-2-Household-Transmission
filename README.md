# Respiratory Viral Co-infection and SARS-CoV-2 Transmission within Households
Manuscript - Respiratory Viral Co-infection and SARS-CoV-2 Transmission within Households
To investigate whether the presence of viral co-infections in SARS-CoV-2 index cases influenced secondary transmission within households.

Author information
Femke Toekiran 1, Ilse Steffens-Westerhof 1*, Marieke de Hoog 1, Margareta Ieven 2, Christine Lammens 2, Janko van Beek 3, Ganna Rozhnova 1 4 5, Dirk Eggink 6, Sjoerd Euser 7, Joanne Wildenbeest 8, Liesbeth Duijts 9, Marlies van Houten 10 11, Herman Goossens 2, Carlo Giaquinto 12, Patricia Bruijning-Verhagen

1 Department of Epidemiology, Julius Centre for Health Sciences and Primary Care, University Medical Centre Utrecht, Utrecht, The Netherlands.  
2 Laboratory of Medical Microbiology, Vaccine & Infectious Disease Institute, University of Antwerp, Antwerp, Belgium.  
3 Department of Viroscience, Erasmus University Medical Center Rotterdam, Rotterdam, The Netherlands.  
4 BioISI—Biosystems & Integrative Sciences Institute, Faculdade de Ciências, Universidade de Lisboa, Lisboa, Portugal.  
5 Center for Complex Systems Studies (CCSS), Utrecht University, Utrecht, The Netherlands.  
6 World Health Organization COVID-19 Reference Laboratory, National Institute for Public Health and the Environment (RIVM), Bilthoven, The Netherlands.  
7 Department of Epidemiology, Streeklaboratorium voor de Volksgezondheid Kennemerland, Haarlem, The Netherlands.  
8 Department of Pediatric Infectious Diseases and Immunology, Wilhelmina Children's Hospital University Medical Center Utrecht, Utrecht, The Netherlands.  
9 Department of Pediatrics, Erasmus MC - Sophia Children's Hospital, Erasmus University Medical Center, Rotterdam, The Netherlands.  
10 Department of Pediatrics, Spaarne Gasthuis, Hoofddorp, The Netherlands.  
11 Spaarne Gasthuis Academy, Spaarne Gasthuis, Hoofddorp, The Netherlands.  
12 Department of Women and Child Health, University of Padova, Padova, Italy.  
* Corresponding author, (I. Westerhof) E-mail address: I.Westerhof-4@umcutrecht.nl  



R scripts

| Order | Script | Goal |
|---|---|---|
| 1.01 | CoKids Outbreak 1 | Data preparation |
| 1.02 | CoKids Outbreak 2 | Data preparation |
| 1.03 | RECOVER cohort | Data preparation |
| 1.04 | VERDI-RECOVER cohort | Data preparation |
| 2.01 | Prepare data for analyses | Merges the cohort datasets and prepares them for analysis. The output is used in scripts 3.01–3.03. |
| 3.01 | Baseline characteristics | Summarises the baseline characteristics of the study population. |
| 3.02 | Per-person analysis | Calculates the per-person secondary attack rate (SAR) and estimates the association between viral co-infection in the index case and transmission. |
| 3.03 | Household-level analysis | Calculates the household-level secondary attack rate (SAR) and estimates the association between viral co-infection in the index case and transmission. |
| 4.01 | Data visualisations | Creates the figures for the manuscript (Figs. 3–5). |

R version 4.4.3  

Required packages:   
| Package | Version |
|---|---|
| broom | 1.0.10 |
| complexUpset | 1.3.3 |
| dplyr | 1.2.0 |
| emmeans | 2.0.0 |
| forcats | 1.0.0 |
| geepack | 1.3.13 |
| ggplot2 | 3.5.2 |
| ggthemes | 5.2.0 |
| gtsummary | 2.5.0 |
| lubridate | 1.9.4 |
| patchwork | 1.3.2 |
| tidyr | 1.3.1 |
| tidyverse | 2.0.0 |
| viridisLite | 0.4.2 |
