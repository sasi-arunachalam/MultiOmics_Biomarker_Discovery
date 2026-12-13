
# ============================================================
# Day 4: DIABLO - Supervised Multi-Omics Integration
# Project: MultiOmics Biomarker Discovery
# Dataset: mixOmics::breast.TCGA
# ============================================================

library(tidyverse)
library(mixOmics)

set.seed(123)

setwd("~/Projects/MultiOmics_Biomarker_Discovery/")

dir.create("results/04_DIABLO_analysis",
           recursive = TRUE, showWarnings = FALSE)

dir.create("figures/04_DIABLO_analysis",
           recursive = TRUE, showWarnings = FALSE)


# ============================================================
# 1. Load training data
# ============================================================

diablo_input <- readRDS("data/diablo_input.rds")

X <- diablo_input$X_train
Y <- factor(diablo_input$Y_train,
            levels = c("Basal", "Her2", "LumA"))


subtype_colors <- c(
  Basal = "#D55E00",
  Her2 = "#0072B2",
  LumA = "#009E73"
)

print(subtype_colors)

print(lapply(X, dim))
print(table(Y))
print(subtype_colors)

# Confirm training dimensions and sample alignment
stopifnot(
  length(Y) == 150,
  all(!is.na(Y)),
  identical(names(X), c("mRNA", "miRNA", "Proteomics")),
  all(sapply(X, nrow) == length(Y)),
  identical(rownames(X$mRNA), rownames(X$miRNA)),
  identical(rownames(X$mRNA), rownames(X$Proteomics))
)

# Held-out test data are not used in this script.
print(lapply(X, dim))
print(table(Y))
print(subtype_colors)

# ============================================================
# 2. Create DIABLO design matrix
# ============================================================

# Moderate connections between all omics layers
design <- matrix(
  0.1,
  nrow = length(X),
  ncol = length(X),
  dimnames = list(names(X), names(X))
)

diag(design) <- 0

print(design)

write.csv(
  design,
  "results/04_DIABLO_analysis/design_matrix.csv"
)


# ============================================================
# 3. Train initial DIABLO model
# ============================================================

# Initial model without sparse feature selection
# Evaluate up to three components

diablo_initial <- block.splsda(
  X = X,
  Y = Y,
  ncomp = 3,
  design = design,
  scale = TRUE
)

print(diablo_initial)
print(diablo_initial$design)

# ============================================================
# 4. Tune number of components
# ============================================================

set.seed(123)

initial_perf <- perf(
  diablo_initial,
  validation = "Mfold",
  folds = 5,
  nrepeat = 3,
  dist = "centroids.dist",
  progressBar = TRUE,
  cpus = 1
)

print(initial_perf$choice.ncomp)

pdf(
  "figures/04_DIABLO_analysis/01_component_tuning.pdf",
  width = 8,
  height = 6
)

plot(initial_perf)

dev.off()

# Select components using weighted-vote balanced error rate
ncomp <- as.integer(
  initial_perf$choice.ncomp$WeightedVote[
    "Overall.BER", "centroids.dist"
  ]
)

print(ncomp)

stopifnot(length(ncomp) == 1, ncomp %in% 1:3)


# ============================================================
# 5. Tune number of selected features (keepX)
# ============================================================

# Small candidate grid to keep computation manageable
test_keepX <- list(
  mRNA = c(5, 10, 20),
  miRNA = c(5, 10, 20),
  Proteomics = c(5, 10, 20)
)

set.seed(123)

diablo_tune <- tune.block.splsda(
  X = X,
  Y = Y,
  ncomp = ncomp,
  test.keepX = test_keepX,
  design = design,
  validation = "Mfold",
  folds = 5,
  nrepeat = 3,
  dist = "centroids.dist",
  measure = "BER",
  scale = TRUE,
  progressBar = TRUE,
  BPPARAM = BiocParallel::SerialParam()
)

keepX <- diablo_tune$choice.keepX

print(keepX)

keepX_table <- as_tibble(keepX) %>%
  mutate(component = row_number(), .before = 1)

print(keepX_table)

write_csv(
  keepX_table,
  "results/04_DIABLO_analysis/selected_keepX.csv"
)


# ============================================================
# 6. Train final DIABLO model
# ============================================================

diablo_final <- block.splsda(
  X = X,
  Y = Y,
  ncomp = ncomp,
  keepX = keepX,
  design = design,
  scale = TRUE
)

print(diablo_final)

saveRDS(
  diablo_final,
  "results/04_DIABLO_analysis/diablo_final.rds"
)
# ============================================================
# 7. Visualize breast cancer subtype separation
# ============================================================

# Sample scores from each omics layer
sample_scores <- bind_rows(
  as_tibble(diablo_final$variates$mRNA,
            rownames = "sample") %>%
    mutate(view = "mRNA", subtype = Y),
  
  as_tibble(diablo_final$variates$miRNA,
            rownames = "sample") %>%
    mutate(view = "miRNA", subtype = Y),
  
  as_tibble(diablo_final$variates$Proteomics,
            rownames = "sample") %>%
    mutate(view = "Proteomics", subtype = Y)
)

if (ncomp >= 2) {
  
  p_samples <- ggplot(
    sample_scores,
    aes(x = comp1, y = comp2, color = subtype)
  ) +
    geom_point(size = 2.5, alpha = 0.8) +
    facet_wrap(~view, scales = "free") +
    scale_color_manual(values = subtype_colors) +
    labs(
      title = "DIABLO: Breast cancer subtype separation",
      x = "Component 1",
      y = "Component 2",
      color = "Subtype"
    ) +
    theme_bw()
  
} else {
  
  p_samples <- ggplot(
    sample_scores,
    aes(x = subtype, y = comp1, color = subtype)
  ) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, alpha = 0.7) +
    facet_wrap(~view, scales = "free_y") +
    scale_color_manual(values = subtype_colors) +
    labs(
      title = "DIABLO: Breast cancer subtype separation",
      x = "Subtype",
      y = "Component 1"
    ) +
    theme_bw()
}

print(p_samples)

ggsave(
  "figures/04_DIABLO_analysis/02_subtype_separation.pdf",
  p_samples,
  width = 10,
  height = 4.5
)


# ============================================================
# 8. Visualize agreement between omics layers
# ============================================================

pdf(
  "figures/04_DIABLO_analysis/03_omics_agreement.pdf",
  width = 9,
  height = 9
)

plotDiablo(
  diablo_final,
  ncomp = 1,
  col.per.group = unname(subtype_colors[levels(Y)])
)

dev.off()


# ============================================================
# 9. Extract selected molecular features
# ============================================================

# Non-zero loadings represent selected features.

selected_features <- bind_rows(
  as_tibble(diablo_final$loadings$mRNA,
            rownames = "feature") %>%
    mutate(view = "mRNA"),
  
  as_tibble(diablo_final$loadings$miRNA,
            rownames = "feature") %>%
    mutate(view = "miRNA"),
  
  as_tibble(diablo_final$loadings$Proteomics,
            rownames = "feature") %>%
    mutate(view = "Proteomics")
) %>%
  pivot_longer(
    cols = starts_with("comp"),
    names_to = "component",
    values_to = "loading"
  ) %>%
  filter(loading != 0) %>%
  mutate(abs_loading = abs(loading)) %>%
  dplyr::select(view, component, feature, loading, abs_loading) %>%
  arrange(component, view, desc(abs_loading))

print(selected_features, n = Inf)

write_csv(
  selected_features,
  "results/04_DIABLO_analysis/selected_features.csv"
)


# ============================================================
# 10. Visualize leading selected features
# ============================================================

top_features <- selected_features %>%
  filter(component == "comp1") %>%
  group_by(view) %>%
  slice_max(abs_loading, n = 10, with_ties = FALSE) %>%
  ungroup()

p_loadings <- ggplot(
  top_features,
  aes(
    x = reorder(feature, loading),
    y = loading,
    fill = loading > 0
  )
) +
  geom_col() +
  coord_flip() +
  facet_wrap(~view, scales = "free_y") +
  scale_fill_manual(
    values = c("TRUE" = "#D55E00", "FALSE" = "#0072B2"),
    guide = "none"
  ) +
  labs(
    title = "Leading DIABLO biomarkers: Component 1",
    x = NULL,
    y = "Loading"
  ) +
  theme_bw()

print(p_loadings)

ggsave(
  "figures/04_DIABLO_analysis/04_selected_features.pdf",
  p_loadings,
  width = 11,
  height = 5
)


# ============================================================
# 11. Biological interpretation
# ============================================================

# Calculate mean molecular abundance by breast cancer subtype
# for the selected features.

feature_profiles <- bind_rows(
  as_tibble(X$mRNA) %>%
    mutate(subtype = Y) %>%
    pivot_longer(
      -subtype,
      names_to = "feature",
      values_to = "abundance"
    ) %>%
    mutate(view = "mRNA"),
  
  as_tibble(X$miRNA) %>%
    mutate(subtype = Y) %>%
    pivot_longer(
      -subtype,
      names_to = "feature",
      values_to = "abundance"
    ) %>%
    mutate(view = "miRNA"),
  
  as_tibble(X$Proteomics) %>%
    mutate(subtype = Y) %>%
    pivot_longer(
      -subtype,
      names_to = "feature",
      values_to = "abundance"
    ) %>%
    mutate(view = "Proteomics")
) %>%
  semi_join(
    selected_features,
    by = c("view", "feature")
  ) %>%
  group_by(view, feature, subtype) %>%
  summarise(
    mean_abundance = mean(abundance),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = subtype,
    values_from = mean_abundance
  )

biomarker_summary <- selected_features %>%
  left_join(
    feature_profiles,
    by = c("view", "feature")
  )

print(biomarker_summary, n = Inf)

write_csv(
  biomarker_summary,
  "results/04_DIABLO_analysis/biomarker_summary.csv"
)


# ============================================================
# 12. Save final model and tuning results
# ============================================================

saveRDS(
  diablo_final,
  "results/04_DIABLO_analysis/diablo_final.rds"
)

saveRDS(
  list(
    design = design,
    ncomp = ncomp,
    keepX = keepX,
    initial_performance = initial_perf,
    feature_tuning = diablo_tune
  ),
  "results/04_DIABLO_analysis/diablo_tuning.rds"
)

writeLines(
  capture.output(sessionInfo()),
  "results/04_DIABLO_analysis/sessionInfo.txt"
)

message("Day 4 DIABLO analysis completed.")
