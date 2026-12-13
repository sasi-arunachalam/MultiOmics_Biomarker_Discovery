
# ============================================================
# Day 5: Systematic Comparison of MOFA+ and DIABLO Biomarkers
# Project: MultiOmics Biomarker Discovery
# Author: Sasi Arunachalam
#
# Objectives:
# 1. Compare MOFA+ Factor 1 with DIABLO Component 1
# 2. Compare MOFA+ Factor 6 with DIABLO Component 2
# 3. Quantify molecular feature overlap across omics layers
# 4. Identify shared candidate biomarkers
# 5. Compare loading directions after sign alignment
#
# Training dataset only: 150 samples
# No model retraining or held-out sample analysis
# ============================================================


# ============================================================
# 1. Setup
# ============================================================

library(tidyverse)

setwd("~/Projects/MultiOmics_Biomarker_Discovery/")

mofa_dir <- "results/03_MOFA_analysis"
diablo_dir <- "results/04_DIABLO_analysis"

results_dir <- "results/05_MOFA_DIABLO_comparison"
figures_dir <- "figures/05_MOFA_DIABLO_comparison"

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# 2. Load Day 3 and Day 4 results
# ============================================================

mofa_weights <- read_csv(
  file.path(mofa_dir, "all_feature_weights.csv"),
  show_col_types = FALSE
)

diablo_features <- read_csv(
  file.path(diablo_dir, "selected_features.csv"),
  show_col_types = FALSE
)

print(colnames(mofa_weights))
print(colnames(diablo_features))


# ============================================================
# 3. Select top 10 MOFA+ features per factor and omics layer
# ============================================================

mofa_top <- mofa_weights %>%
  filter(factor %in% c("Factor1", "Factor6")) %>%
  mutate(abs_weight = abs(weight)) %>%
  group_by(factor, view) %>%
  arrange(desc(abs_weight), feature, .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  mutate(mofa_rank = row_number()) %>%
  ungroup() %>%
  mutate(
    comparison = case_when(
      factor == "Factor1" ~ "Factor 1 vs Component 1",
      factor == "Factor6" ~ "Factor 6 vs Component 2"
    )
  ) %>%
  dplyr::select(
    comparison,
    view,
    feature,
    mofa_rank,
    mofa_weight = weight
  )

print(
  mofa_top %>%
    count(comparison, view),
  n = Inf
)

stopifnot(nrow(mofa_top) == 60)


# ============================================================
# 4. Prepare DIABLO selected features
# ============================================================

# Standardize column names from Day 4.

diablo_features <- diablo_features %>%
  rename_with(tolower) %>%
  rename_with(~ str_replace_all(.x, "[ .-]+", "_"))

# Standardize the omics column.

if ("block" %in% names(diablo_features)) {
  diablo_features <- diablo_features %>%
    rename(view = block)
}

if ("omics" %in% names(diablo_features)) {
  diablo_features <- diablo_features %>%
    rename(view = omics)
}

# Standardize the loading column.

if ("loading" %in% names(diablo_features)) {
  diablo_features <- diablo_features %>%
    rename(diablo_loading = loading)
} else if ("weight" %in% names(diablo_features)) {
  diablo_features <- diablo_features %>%
    rename(diablo_loading = weight)
} else if ("value" %in% names(diablo_features)) {
  diablo_features <- diablo_features %>%
    rename(diablo_loading = value)
}

# Standardize the component column.

if ("comp" %in% names(diablo_features)) {
  diablo_features <- diablo_features %>%
    rename(component = comp)
}

# Confirm required columns are present.

stopifnot(
  all(
    c("view", "feature", "component", "diablo_loading") %in%
      names(diablo_features)
  )
)

diablo_selected <- diablo_features %>%
  mutate(
    component = parse_number(as.character(component)),
    view = case_when(
      str_to_lower(view) == "mrna" ~ "mRNA",
      str_to_lower(view) == "mirna" ~ "miRNA",
      str_to_lower(view) %in% c("protein", "proteomics") ~
        "Proteomics",
      TRUE ~ view
    )
  ) %>%
  filter(
    component %in% c(1, 2),
    !is.na(diablo_loading),
    diablo_loading != 0
  ) %>%
  mutate(
    comparison = case_when(
      component == 1 ~ "Factor 1 vs Component 1",
      component == 2 ~ "Factor 6 vs Component 2"
    )
  ) %>%
  group_by(comparison, view) %>%
  arrange(
    desc(abs(diablo_loading)),
    feature,
    .by_group = TRUE
  ) %>%
  mutate(diablo_rank = row_number()) %>%
  ungroup() %>%
  dplyr::select(
    comparison,
    view,
    feature,
    diablo_rank,
    diablo_loading
  )

print(
  diablo_selected %>%
    count(comparison, view),
  n = Inf
)

# Number of unique DIABLO molecular features.

diablo_selected %>%
  distinct(view, feature) %>%
  summarise(unique_features = n()) %>%
  print()


# ============================================================
# 5. Compare MOFA+ and DIABLO selected features
# ============================================================

# Match features by:
#   Comparison
#   Omics layer
#   Molecular feature name

# Confirm that each matching key is unique.

stopifnot(
  !anyDuplicated(
    mofa_top[c("comparison", "view", "feature")]
  ),
  !anyDuplicated(
    diablo_selected[c("comparison", "view", "feature")]
  )
)

comparison_results <- full_join(
  mofa_top,
  diablo_selected,
  by = c("comparison", "view", "feature")
) %>%
  mutate(
    selected_mofa = !is.na(mofa_weight),
    selected_diablo = !is.na(diablo_loading),
    selection = case_when(
      selected_mofa & selected_diablo ~ "Shared",
      selected_mofa ~ "MOFA+ only",
      selected_diablo ~ "DIABLO only"
    )
  )

shared_features <- comparison_results %>%
  filter(selection == "Shared")

print(
  shared_features %>%
    dplyr::select(
      comparison,
      view,
      feature,
      mofa_weight,
      diablo_loading
    ),
  n = Inf
)


# ============================================================
# 6. Align arbitrary factor and component signs
# ============================================================

# MOFA+ factors and DIABLO components can have arbitrary signs.
#
# For each factor-component pair, choose one global orientation
# that maximizes loading-direction agreement among shared features.
#
# Apply the same orientation across all three omics layers.
# Do not flip individual features or individual omics layers.
#
# Sign alignment is descriptive, not independent validation.

sign_alignment <- shared_features %>%
  group_by(comparison) %>%
  summarise(
    n_shared = n(),
    same_sign = sum(
      sign(mofa_weight) == sign(diablo_loading)
    ),
    opposite_sign = sum(
      sign(mofa_weight) != sign(diablo_loading)
    ),
    .groups = "drop"
  ) %>%
  mutate(
    sign_multiplier = case_when(
      same_sign > opposite_sign ~ 1,
      opposite_sign > same_sign ~ -1,
      TRUE ~ NA_real_
    )
  )

print(sign_alignment)

comparison_results <- comparison_results %>%
  left_join(
    sign_alignment %>%
      dplyr::select(comparison, sign_multiplier),
    by = "comparison"
  ) %>%
  mutate(
    aligned_diablo_loading =
      diablo_loading * sign_multiplier,
    
    direction_agreement = case_when(
      selection != "Shared" ~ NA_character_,
      is.na(sign_multiplier) ~ "Undetermined",
      sign(mofa_weight) == sign(aligned_diablo_loading) ~
        "Concordant",
      TRUE ~ "Discordant"
    )
  )


# ============================================================
# 7. Quantify biomarker overlap
# ============================================================

overlap_summary <- comparison_results %>%
  group_by(comparison, view) %>%
  summarise(
    n_mofa = sum(selected_mofa),
    n_diablo = sum(selected_diablo),
    n_shared = sum(selection == "Shared"),
    n_mofa_only = sum(selection == "MOFA+ only"),
    n_diablo_only = sum(selection == "DIABLO only"),
    n_concordant = sum(
      direction_agreement == "Concordant",
      na.rm = TRUE
    ),
    n_discordant = sum(
      direction_agreement == "Discordant",
      na.rm = TRUE
    ),
    n_undetermined = sum(
      direction_agreement == "Undetermined",
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  mutate(
    mofa_overlap_percent = round(
      100 * n_shared / n_mofa, 1
    ),
    diablo_overlap_percent = round(
      100 * n_shared / n_diablo, 1
    ),
    jaccard_index = round(
      n_shared / (n_mofa + n_diablo - n_shared), 3
    ),
    direction_agreement_percent = if_else(
      n_concordant + n_discordant > 0,
      round(
        100 * n_concordant /
          (n_concordant + n_discordant), 1
      ),
      NA_real_
    )
  )

print(overlap_summary, n = Inf, width = Inf)


# ============================================================
# 8. Identify shared candidate biomarkers
# ============================================================

shared_biomarkers <- comparison_results %>%
  filter(selection == "Shared") %>%
  arrange(comparison, view, mofa_rank) %>%
  dplyr::select(
    comparison,
    view,
    feature,
    mofa_rank,
    diablo_rank,
    mofa_weight,
    diablo_loading,
    aligned_diablo_loading,
    direction_agreement
  )

print(shared_biomarkers, n = Inf, width = Inf)

# Overall overlap for each factor-component comparison.

overall_summary <- overlap_summary %>%
  group_by(comparison) %>%
  summarise(
    n_mofa = sum(n_mofa),
    n_diablo = sum(n_diablo),
    n_shared = sum(n_shared),
    n_concordant = sum(n_concordant),
    n_discordant = sum(n_discordant),
    n_undetermined = sum(n_undetermined),
    .groups = "drop"
  ) %>%
  mutate(
    mofa_overlap_percent = round(
      100 * n_shared / n_mofa, 1
    ),
    diablo_overlap_percent = round(
      100 * n_shared / n_diablo, 1
    ),
    jaccard_index = round(
      n_shared / (n_mofa + n_diablo - n_shared), 3
    )
  )

print(overall_summary, n = Inf, width = Inf)


# ============================================================
# 9. Save one comprehensive CSV results table
# ============================================================

# Include all selected features, loading directions,
# feature ranks and omics-level overlap statistics.

final_results <- comparison_results %>%
  left_join(
    overlap_summary,
    by = c("comparison", "view")
  ) %>%
  mutate(
    selection = factor(
      selection,
      levels = c("Shared", "MOFA+ only", "DIABLO only")
    )
  ) %>%
  arrange(
    comparison,
    view,
    selection,
    mofa_rank,
    diablo_rank
  )

write_csv(
  final_results,
  file.path(results_dir, "biomarker_overlap.csv")
)


# ============================================================
# 10. Generate summary PDF figure
# ============================================================

plot_data <- overlap_summary %>%
  dplyr::select(
    comparison,
    view,
    `MOFA+ only` = n_mofa_only,
    Shared = n_shared,
    `DIABLO only` = n_diablo_only
  ) %>%
  pivot_longer(
    cols = c(`MOFA+ only`, Shared, `DIABLO only`),
    names_to = "selection",
    values_to = "n_features"
  ) %>%
  mutate(
    selection = factor(
      selection,
      levels = c("MOFA+ only", "Shared", "DIABLO only")
    ),
    view = factor(
      view,
      levels = c("mRNA", "miRNA", "Proteomics")
    )
  )

p_overlap <- ggplot(
  plot_data,
  aes(
    x = view,
    y = n_features,
    fill = selection
  )
) +
  geom_col(
    width = 0.65,
    color = "white",
    position = position_stack(reverse = TRUE)
  ) +
  geom_text(
    aes(
      label = if_else(
        n_features > 0,
        as.character(n_features),
        ""
      )
    ),
    position = position_stack(
      vjust = 0.5,
      reverse = TRUE
    ),
    color = "white",
    size = 4
  ) +
  facet_wrap(~ comparison, nrow = 1) +
  scale_fill_manual(
    values = c(
      "MOFA+ only" = "#4477AA",
      "Shared" = "#228833",
      "DIABLO only" = "#CC6677"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    title = "Comparison of MOFA+ and DIABLO biomarkers",
    subtitle = paste(
      "Top 10 MOFA+ features per omics layer",
      "versus DIABLO-selected features"
    ),
    x = NULL,
    y = "Number of molecular features",
    fill = NULL,
    caption = "Training cohort: 150 breast cancer samples"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(
      fill = "grey95"
    ),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

print(p_overlap)

ggsave(
  filename = file.path(
    figures_dir,
    "01_MOFA_DIABLO_biomarker_overlap.pdf"
  ),
  plot = p_overlap,
  width = 10,
  height = 5.5
)


# ============================================================
# 11. Final results
# ============================================================

cat("\n============================================\n")
cat("Day 5: MOFA+ and DIABLO comparison complete\n")
cat("============================================\n")

cat("\nOverall biomarker overlap:\n")
print(overall_summary, n = Inf, width = Inf)

cat("\nOverlap by omics layer:\n")
print(overlap_summary, n = Inf, width = Inf)

cat("\nShared candidate biomarkers:\n")
print(shared_biomarkers, n = Inf, width = Inf)

cat("\nResults saved to:\n")
cat(results_dir, "\n")

cat("\nFigure saved to:\n")
cat(figures_dir, "\n")

cat("\nNo held-out samples were used.\n")
cat("No models were retrained.\n")
cat("README update pending biological interpretation.\n")
