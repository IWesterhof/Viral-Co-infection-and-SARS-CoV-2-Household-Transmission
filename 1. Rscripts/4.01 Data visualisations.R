##########

## Goal: Creates the figures for the manuscript (Figs. 3-5)
## Last updated: 06-11-2026
## Authors: F.L. Toekiran and I. Steffens-Westerhof
## R-version: R 4.4.3

##########

# Load packages
library(tidyverse)
library(ComplexUpset)
library(patchwork)

## Fig. 3: Combinations of respiratory viruses in co-infection with SARS-CoV-2 among index cases (n=38).

# Viral co-infection set
virus_sets <- c(
  "SARS-CoV-2",
  "Rhinovirus",
  "Parainfluenza",
  "Corona OC43",
  "Corona NL63/HKU1",
  "Adenovirus",
  "Bocavirus"
)

# Dataset

counts2 <- tribble(
  ~cohort, ~n, ~`SARS-CoV-2`, ~Rhinovirus, ~Parainfluenza,
  ~`Corona OC43`, ~`Corona NL63/HKU1`, ~Adenovirus, ~Bocavirus,
  
  "RECOVER",        13, 1, 1, 0, 0, 0, 0, 0,
  "CoKids",         12, 1, 1, 0, 0, 0, 0, 0,
  "VERDI-RECOVER",   3, 1, 1, 0, 0, 0, 0, 0,
  
  "CoKids",          3, 1, 0, 1, 0, 0, 0, 0,
  
  "VERDI-RECOVER",   1, 1, 0, 0, 1, 0, 0, 0,
  
  "CoKids",          1, 1, 0, 0, 0, 1, 0, 0,
  "VERDI-RECOVER",   2, 1, 0, 0, 0, 1, 0, 0,
  
  "CoKids",          1, 1, 0, 0, 0, 1, 1, 0,
  
  "CoKids",          1, 1, 0, 0, 0, 0, 0, 1,
  "VERDI-RECOVER",   1, 1, 0, 0, 0, 0, 0, 1
) |>
  uncount(n) |>
  mutate(
    across(all_of(virus_sets), as.logical),
    cohort = factor(
      cohort,
      levels = c("RECOVER", "CoKids", "VERDI-RECOVER")
    )
  )

# Plot

viral_coinfections_plot <- upset(
  data = counts2,
  intersect = virus_sets,
  min_degree = 2,
  set_sizes = FALSE,
  name = NULL,
  
  base_annotations = list(
    "Number of viral co-infections" =
      intersection_size(
        mapping = aes(fill = cohort),
        counts = TRUE,
        bar_number_threshold = 2,
        text_colors = c(
          on_background = "black",
          on_bar = "black"
        ),
        text = list(
          vjust = -0.19,
          size = 6
        )
      ) +
      labs(
        x = NULL,
        y = "Number of viral co-infections"
      ) +
      theme_classic() +
      theme(
        axis.title.y = element_text(size = 18),
        axis.text.y = element_text(size = 14),
        legend.title = element_text(size = 18),
        legend.text = element_text(size = 14)
      ) +
      scale_fill_brewer(
        palette = "Dark2",
        name = "Cohort"
      )
  ),
  
  themes = upset_modify_themes(
    list(
      intersections_matrix = theme(
        axis.title.y = element_blank(),
        axis.text.y = element_text(size = 14)
      )
    )
  )
)

# Final lay-out
viral_coinfections_plot <-
  viral_coinfections_plot +
  patchwork::plot_layout(guides = "collect") &
  theme(
    legend.position = "right",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

# Display
viral_coinfections_plot

# Save
ggsave(
  filename = "Fig 3. Viral_coinfections_among_index_cases.png",
  plot = viral_coinfections_plot,
  width = 30,
  height = 20,
  units = "cm",
  dpi = 400,
  bg = "white"
)

## Fig. 4. Adjusted odds ratios for per-person and household secondary attack rates by viral co-infection status of the SARS-CoV-2. 

# Dataset

or_data <- tribble(
  ~Analysis, ~Group, ~OR, ~LCL, ~UCL,
  
  "Primary analysis", "Per-person", 0.37, 0.19, 0.71,
  "Primary analysis", "Household",  0.38, 0.22, 0.64,
  
  "Sub-group analysis: HRV co-infection", "Per-person", 0.36, 0.16, 0.81,
  "Sub-group analysis: HRV co-infection", "Household",  0.44, 0.24, 0.79,
  
  "Sensitivity analysis", "Per-person", 0.40, 0.17, 0.93,
  "Sensitivity analysis", "Household",  0.44, 0.23, 0.79
) |>
  mutate(
    Group = factor(
      Group,
      levels = c("Per-person", "Household"),
      labels = c(
        "Per-person level analysis",
        "Household level analysis"
      )
    ),
    
    Analysis = factor(
      Analysis,
      levels = c(
        "Sensitivity analysis",
        "Sub-group analysis: HRV co-infection",
        "Primary analysis"
      )
    ),
    
    label = sprintf(
      "%.2f (%.2f–%.2f)",
      OR, LCL, UCL
    )
  )

# Plot
or_plot <- ggplot(
  or_data,
  aes(x = OR, y = Analysis)
) +
  
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "grey65",
    linewidth = 0.5
  ) +
  
  geom_errorbarh(
    aes(
      xmin = LCL,
      xmax = UCL,
      color = Analysis
    ),
    height = 0.16,
    linewidth = 0.8
  ) +
  
  geom_point(
    aes(
      color = Analysis,
      shape = Group
    ),
    size = 3.6
  ) +
  
  geom_text(
    aes(
      label = label,
      color = Analysis
    ),
    nudge_y = 0.18,
    hjust = -0.2,
    size = 6,
    fontface = "bold",
    show.legend = FALSE
  ) +
  
  facet_wrap(
    ~Group,
    nrow = 1
  ) +
  
  scale_x_log10(
    breaks = c(0.07, 0.2, 0.5, 1, 2),
    labels = c("0.07", "0.2", "0.5", "1", "2"),
    limits = c(0.07, 2.5)
  ) +
  
  scale_color_manual(
    values = c(
      "Primary analysis" = "#1f78b4",
      "Sub-group analysis: HRV co-infection" = "#E6820A",
      "Sensitivity analysis" = "#7570B3"
    )
  ) +
  
  scale_shape_manual(
    values = c(16, 17)
  ) +
  
  labs(
    x = "Adjusted odds ratio",
    y = NULL,
    color = "Analysis",
    shape = NULL
  ) +
  
  theme_classic() +
  
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(
      color = "grey88",
      linewidth = 0.4
    ),
    panel.grid.major.y = element_line(
      color = "grey88",
      linewidth = 0.35
    ),
    strip.text = element_text(
      face = "bold",
      size = 18
    ),
    axis.title.x = element_text(
      margin = margin(t = 16),
      size = 18
    ),
    axis.text.y = element_text(
      color = "black",
      size = 14,
      face = "bold"
    ),
    axis.text.x = element_text(
      color = "black",
      size = 14,
      face = "bold"
    ),
    panel.spacing.x = unit(2, "lines"),
    plot.margin = margin(5, 5, 5, 5)
  )

# Display plot
or_plot

# Save
ggsave(
  filename = "Fig 4. Adjusted_ORs.png",
  plot = or_plot,
  width = 40,
  height = 20,
  units = "cm",
  dpi = 400,
  bg = "white"
)


## Fig. 5: Sampling schedules and questionnaire procedures across the three household cohorts.

# Dataset
sampling_data <- tribble(
  ~study,          ~timepoint,   ~samples,
  
  "RECOVER",       "Enrollment", "NTS,Saliva,Faeces,DBS",
  "RECOVER",       "ARI onset",  "NTS,Saliva,Faeces",
  "RECOVER",       "End",        "DBS",
  
  "CoKids",        "Enrollment", "NTS,Saliva,Faeces,DBS",
  "CoKids",        "ARI onset",  "NTS,Saliva",
  "CoKids",        "D7",         "Saliva,Faeces",
  "CoKids",        "D14",        "Saliva,Faeces",
  "CoKids",        "D21",        "Saliva,Faeces",
  "CoKids",        "End",        "DBS",
  
  "VERDI-RECOVER", "Enrollment", "NTS,Saliva,Faeces,DBS",
  "VERDI-RECOVER", "ARI onset",  "NTS,Saliva",
  "VERDI-RECOVER", "D2",         "NTS,Saliva",
  "VERDI-RECOVER", "D4",         "NTS,Saliva",
  "VERDI-RECOVER", "D7",         "NTS,Saliva",
  "VERDI-RECOVER", "D14",        "NTS,Saliva",
  "VERDI-RECOVER", "D21",        "NTS,Saliva",
  "VERDI-RECOVER", "End",        "DBS"
) |>
  separate_rows(samples, sep = ",") |>
  rename(sample = samples)

# Plot
timepoint_levels <- c(
  "Enrollment",
  "ARI onset",
  "D2",
  "D4",
  "D7",
  "D14",
  "D21",
  "End"
)

sample_levels <- c(
  "NTS",
  "Saliva",
  "Faeces",
  "DBS"
)

sample_colours <- c(
  NTS    = "#1B9E77",
  Saliva = "#E6820A",
  Faeces = "#7570B3",
  DBS    = "#D81B8C"
)

spacing <- 0.05

study_y <- c(
  "RECOVER"       = 2.40,
  "CoKids"        = 2.40 - spacing,
  "VERDI-RECOVER" = 2.40 - 2 * spacing
)

y_base  <- 2.40 - 3 * spacing
y_diary <- 2.40 - 4 * spacing

point_offset <- 0.12

sampling_data <- sampling_data |>
  mutate(
    timepoint = factor(timepoint, levels = timepoint_levels),
    sample = factor(sample, levels = sample_levels)
  ) |>
  arrange(study, timepoint, sample) |>
  group_by(study, timepoint) |>
  mutate(
    n = n(),
    pos = row_number(),
    x = as.integer(timepoint) +
      (pos - (n + 1) / 2) * point_offset,
    y = study_y[study]
  ) |>
  ungroup()

x_enrol <- 1
x_end <- length(timepoint_levels)

sampling_plot <- ggplot(
  sampling_data,
  aes(x, y)
) +
  
  geom_point(
    aes(color = sample),
    shape = 16,
    size = 4,
    stroke = 1.1
  ) +
  
  annotate(
    "segment",
    x = x_enrol,
    xend = x_end,
    y = y_diary,
    yend = y_diary,
    colour = "black",
    linewidth = 0.80,
    lineend = "round"
  ) +
  
  annotate(
    "segment",
    x = x_end,
    xend = x_end + 0.18,
    y = y_diary,
    yend = y_diary,
    colour = "black",
    linewidth = 0.80,
    arrow = arrow(
      length = unit(0.14, "cm"),
      type = "closed"
    )
  ) +
  
  annotate(
    "point",
    x = x_enrol,
    y = y_base,
    shape = 16,
    size = 4,
    stroke = 1,
    colour = "black"
  ) +
  
  scale_color_manual(
    values = sample_colours,
    name = "Specimen",
    labels = c(
      "NTS",
      "Saliva",
      "Faeces",
      "DBS"
    )
  ) +
  
  scale_x_continuous(
    breaks = seq_along(timepoint_levels),
    labels = timepoint_levels,
    expand = expansion(add = 0.7)
  ) +
  
  scale_y_continuous(
    breaks = c(study_y, y_base, y_diary),
    labels = c(
      "RECOVER",
      "CoKids",
      "VERDI-RECOVER",
      "Baseline questionnaire",
      "Daily symptom diary"
    )
  ) +
  
  labs(
    x = NULL,
    y = NULL
  ) +
  
  theme_classic() +
  
  theme(
    panel.grid = element_blank(),
    axis.ticks = element_blank(),
    
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14),
    
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 14),
    legend.position = "right"
  )

# Display plot

sampling_plot

# Save
ggsave(
  filename = "Fig 5. Samling schedule.png",
  plot = sampling_plot,
  width = 30,
  height = 7,
  units = "cm",
  dpi = 400,
  bg = "white"
)

#################### END  ####################
