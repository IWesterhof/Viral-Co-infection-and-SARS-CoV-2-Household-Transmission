##########

## Goal: Baseline characteristics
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

# Read data
index_all <- readRDS("E_ResearchData/Master files/index_all.rds")
household_members_all <- readRDS("E_ResearchData/Master files/household_members_all.rds")

# Table 1. Baseline characteristics mono-infected or co-infected SARS-CoV-2 index cases.
# The table compares index cases with and without viral co-infection.
index_all |> select(Viral_coinfection,Household_size_category,
                    Inclusion_season,Variant_period,Cohort,Age_group, Sex,Comorbidities, Vaccinated, Symptom_status) |>
  tbl_summary(by= Viral_coinfection,missing = "ifany", missing_text = "Unknown", statistic = all_categorical() ~"{n} ({p})",
              digits = all_categorical() ~ 1, 
              percent = "column") |>
  add_p() |> add_overall(last = FALSE)

# Table 2. Baseline characteristics of household members by SARS-CoV-2 index case infection status. 
# The table compares household members of viral co-infected and mono-infected index cases.
household_members_all |> select(Group, Age_group, Sex, Comorbidities, Vaccinated, Cohort, Other_virus) |>
  tbl_summary(by= Group, missing = "ifany", missing_text = "Unknown", statistic = all_categorical() ~"{n} ({p})",
              digits = all_categorical() ~ 1, 
              percent = "column") |>
  add_p() %>% add_overall(last= FALSE) 







## Fig. 2: Number of households by enrollment week and cohort across SARS-CoV-2 variant periods. 
# These start and end dates for each SARS-CoV-2 variant period are based on RIVM data describing when each variant became dominant. 
# They are used to correctly shade the background of Figure 2 according to the dominant variant. 
variant_df <- tibble(Variant_period = factor(c("Wild-type", "Alpha", "Delta", "Omicron"),
                                             levels = c("Wild-type", "Alpha", "Delta", "Omicron")),
                     xmin = as.Date(c("2020-03-01", "2021-01-04", "2021-07-05", "2021-12-20")),
                     xmax = as.Date(c("2021-01-04", "2021-07-05", "2021-12-20", "2022-04-01"))
) |> mutate(xmid = xmin + (xmax - xmin)/2)

plot_df <- index_all |> mutate(week = floor_date(startDate, unit = "week", week_start = 1)) |>
  count(week, Cohort, name = "n_inclusions")

ymax <- plot_df |> group_by(week) |> 
  summarise(t = sum(n_inclusions), .groups = "drop") |>
  pull(t)|> max()

# Create plot
p <- ggplot() +
  geom_rect(
    data = variant_df,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    fill = "grey89", 
    colour = "white",
    alpha = 0.7
  ) +
  geom_col(
    data = plot_df,
    aes(x= week, y = n_inclusions, fill = Cohort),
    linewidth = 0.25,
    width = 6
  ) +
  geom_text(
    data = variant_df,
    aes(x = xmid, y = 8, 
        label = Variant_period),
    y = Inf, size = 5, vjust = 1.6, fontface = "bold"
  ) +
  scale_fill_brewer(palette = "Dark2") +
  scale_x_date(
    date_breaks = "3 month",
    date_labels = "%b %Y"
  ) +
  labs(
    x = "Enrollment week",
    y = "Number of households enrolled",
    fill = "Cohort"
  ) +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 18, margin = margin(t=15)),
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14, color = "black"),
    axis.title.y = element_text(size = 18, margin = margin(r=15)),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 14),
    legend.position = "right",
  )

# Display the plot.
p

# Save the inclusion plot to file.
ggsave(
  filename = "G_Output/1_Publication/Coinfections/Figures/Figure X. Inclusions_by_cohort_variant.pdf", 
  plot = p,
  width = 30,
  height = 20,
  # units = "cm",
  # dpi = 300,
  # bg = "white"
)

#################### END  ####################
