
# ==============================================================================
# Project: Multi-omics Integration for Biomarker Discovery
#          and Patient Stratification in Breast Cancer
#
# Script: 01_data_exploration.R
#
# Objective:
#   1. Load TCGA breast cancer multi-omics data
#   2. Examine data structure and clinical subtype distribution
#   3. Perform basic quality control
#   4. Explore molecular feature distributions
#   5. Perform PCA independently for each omics dataset
#   6. Save data and results for downstream integration
#
# Dataset: breast.TCGA from mixOmics
# ==============================================================================


# ==============================================================================
# 1. Load required libraries
# ==============================================================================

library(mixOmics)
library(tidyverse)
library(patchwork)
library(tidyverse)

set.seed(123)


# ==============================================================================
# 2. Set up project directories
# ==============================================================================

# Run this script from the project root directory.
# In RStudio, set the working directory to the project root.

project_dir <- getwd()

data_dir <- file.path(project_dir, "data")
results_dir <- file.path(project_dir, "results", "01_data_exploration")
figures_dir <- file.path(project_dir, "figures", "01_data_exploration")

dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

cat("Project directory:", project_dir, "\n")


# ==============================================================================
# 3. Load TCGA breast cancer multi-omics dataset
# ==============================================================================

data("breast.TCGA", package = "mixOmics")

# Examine the available dataset components

names(breast.TCGA)

str(breast.TCGA, max.level = 2)

names(breast.TCGA$data.train)
names(breast.TCGA$data.test)


# ==============================================================================
# 4. Extract training and testing datasets
# ==============================================================================

# Each matrix contains:
# Rows    = patient samples
# Columns = molecular features

X_train <- list(
  mRNA = as.matrix(breast.TCGA$data.train$mrna),
  miRNA = as.matrix(breast.TCGA$data.train$mirna),
  Proteomics = as.matrix(breast.TCGA$data.train$protein)
)

Y_train <- factor(breast.TCGA$data.train$subtype)


X_test <- list(
  mRNA = as.matrix(breast.TCGA$data.test$mrna),
  miRNA = as.matrix(breast.TCGA$data.test$mirna)
  )

Y_test <- factor(
  breast.TCGA$data.test$subtype,
  levels = levels(Y_train)
)
# Identify molecular layers shared between datasets.

shared_omics <- intersect(
  names(X_train),
  names(X_test)
)

print(shared_omics)
# The test dataset will be reserved for downstream model evaluation.
# Exploratory analysis will primarily use the training dataset.


# ==============================================================================
# 5. Examine dataset dimensions
# ==============================================================================

cat("\nTraining dataset dimensions:\n")
print(lapply(X_train, dim))

cat("\nTesting dataset dimensions:\n")
print(lapply(X_test, dim))


dimension_summary <- bind_rows(
  
  imap_dfr(X_train, function(x, omics) {
    tibble(
      Dataset = "Training",
      Omics = omics,
      Samples = nrow(x),
      Features = ncol(x)
    )
  }),
  
  imap_dfr(X_test, function(x, omics) {
    tibble(
      Dataset = "Testing",
      Omics = omics,
      Samples = nrow(x),
      Features = ncol(x)
    )
  })
)

print(dimension_summary)

write_csv(
  dimension_summary,
  file.path(results_dir, "dataset_dimensions.csv")
)


# ==============================================================================
# 6. Examine molecular features and patient identifiers
# ==============================================================================

cat("\nExample mRNA features:\n")
print(head(colnames(X_train$mRNA), 10))

cat("\nExample miRNA features:\n")
print(head(colnames(X_train$miRNA), 10))

cat("\nExample protein features:\n")
print(head(colnames(X_train$Proteomics), 10))

cat("\nExample patient identifiers:\n")
print(head(rownames(X_train$mRNA)))

cat("\nExample mRNA expression values:\n")
print(X_train$mRNA[1:5, 1:5])
cat("\nExample miRNA expression values:\n")
print(X_train$miRNA[1:5, 1:5])

cat("\nExample protein expression values:\n")
print(X_train$Proteomics[1:5, 1:5])

cat("\nMolecular data summary:\n")

lapply(X_train, function(x) {
  summary(as.vector(x))
})
cat("\nFeature-level standard deviation summary:\n")

lapply(X_train, function(x) {
  summary(apply(x, 2, sd, na.rm = TRUE))
})

# ==============================================================================
# 7. Check sample and feature matching
# ==============================================================================

# Multi-omics integration requires molecular measurements
# to correspond to the same patients.

check_alignment <- function(X, Y) {
  
  reference_ids <- rownames(X[[1]])
  
  stopifnot(
    !is.null(reference_ids),
    !anyNA(reference_ids),
    all(nzchar(reference_ids)),
    !anyDuplicated(reference_ids),
    length(Y) == nrow(X[[1]]),
    !anyNA(Y)
  )
  
  for (omics in names(X)) {
    
    stopifnot(
      nrow(X[[omics]]) == length(Y),
      identical(reference_ids, rownames(X[[omics]]))
    )
  }
  
  # Check outcome alignment when named labels are available.
  
  if (!is.null(names(Y))) {
    stopifnot(identical(reference_ids, names(Y)))
  } else {
    message("Outcome labels are unnamed; assuming original sample order.")
  }
  
  return(TRUE)
}

cat("\nTraining sample alignment:\n")
print(check_alignment(X_train, Y_train))

cat("\nTesting sample alignment:\n")
print(check_alignment(X_test, Y_test))


# Check that training and testing samples do not overlap.

overlapping_samples <- intersect(
  rownames(X_train$mRNA),
  rownames(X_test$mRNA)
)

cat(
  "\nOverlapping training and testing samples:",
  length(overlapping_samples),
  "\n"
)

stopifnot(length(overlapping_samples) == 0)


# Check feature matching for shared omics layers only.

feature_matching <- map_lgl(
  shared_omics,
  function(omics) {
    identical(
      colnames(X_train[[omics]]),
      colnames(X_test[[omics]])
    )
  }
)

names(feature_matching) <- shared_omics

cat("\nFeature matching between training and testing:\n")

print(feature_matching)

stopifnot(all(feature_matching))
# ==============================================================================
# 8. Basic quality control
# ==============================================================================

# Examine:
#   Missing values
#   Infinite values
#   Duplicate sample identifiers
#   Duplicate feature identifiers
#   Missing feature identifiers
#   Zero-variance features
#   Near-zero-variance features
#   Undefined variance features

perform_qc <- function(X) {
  
  imap_dfr(X, function(x, omics) {
    
    feature_sd <- apply(x, 2, sd, na.rm = TRUE)
    
    tibble(
      Omics = omics,
      Samples = nrow(x),
      Features = ncol(x),
      
      Missing_values = sum(is.na(x)),
      Missing_percent = 100 * mean(is.na(x)),
      
      Infinite_values = sum(is.infinite(x)),
      
      Duplicate_samples = anyDuplicated(rownames(x)) > 0,
      Duplicate_features = anyDuplicated(colnames(x)) > 0,
      
      Missing_feature_IDs = if (is.null(colnames(x))) {
        ncol(x)
      } else {
        sum(is.na(colnames(x)) | !nzchar(colnames(x)))
      },
      
      Zero_variance_features = sum(
        feature_sd == 0,
        na.rm = TRUE
      ),
      
      Near_zero_variance_features = sum(
        feature_sd > 0 & feature_sd < 1e-6,
        na.rm = TRUE
      ),
      
      Undefined_variance_features = sum(
        !is.finite(feature_sd)
      )
    )
  })
}


# Training dataset quality control

qc_summary <- perform_qc(X_train)

cat("\nTraining dataset quality control:\n")
print(qc_summary, width = Inf)


# Testing dataset quality control

qc_test_summary <- perform_qc(X_test)

cat("\nTesting dataset quality control:\n")
print(qc_test_summary, width = Inf)


# Save training QC results

write_csv(
  qc_summary,
  file.path(results_dir, "quality_control_summary.csv")
)


# Save testing QC results

write_csv(
  qc_test_summary,
  file.path(results_dir, "quality_control_test_summary.csv")
)

# ==============================================================================
# 9. Examine breast cancer subtype distribution
# ==============================================================================

cat("\nTraining subtype distribution:\n")
print(table(Y_train))

cat("\nTesting subtype distribution:\n")
print(table(Y_test))


# Create sample-level metadata.

clinical_train <- tibble(
  Sample_ID = rownames(X_train$mRNA),
  Subtype = Y_train,
  Dataset = "Training"
)

clinical_test <- tibble(
  Sample_ID = rownames(X_test$mRNA),
  Subtype = Y_test,
  Dataset = "Testing"
)

clinical_metadata <- bind_rows(
  clinical_train,
  clinical_test
)


# Summarize subtype distribution.

subtype_summary <- clinical_metadata %>%
  count(Dataset, Subtype, name = "Patients", .drop = FALSE) %>%
  group_by(Dataset) %>%
  mutate(
    Percentage = 100 * Patients / sum(Patients)
  ) %>%
  ungroup()

print(subtype_summary)


# Save subtype distribution.

write_csv(
  subtype_summary,
  file.path(results_dir, "subtype_distribution.csv")
)


# Save sample-level metadata.

write_csv(
  clinical_metadata,
  file.path(data_dir, "clinical_metadata.csv")
)


# Define consistent subtype colors for all figures.

subtype_colors <- c(
  "Basal" = "#D55E00",
  "Her2"  = "#CC79A7",
  "LumA"  = "#0072B2",
  "LumB"  = "#009E73"
)


# Use default colors if the dataset uses different subtype names.

if (!all(levels(Y_train) %in% names(subtype_colors))) {
  
  subtype_colors <- setNames(
    scales::hue_pal()(nlevels(Y_train)),
    levels(Y_train)
  )
}

# Retain colors only for subtypes present in the dataset.

subtype_colors <- subtype_colors[levels(Y_train)]

print(subtype_colors)
# ==============================================================================
# 10. Plot breast cancer subtype distribution
# ==============================================================================

p_subtype <- ggplot(
  subtype_summary,
  aes(x = Subtype, y = Patients, fill = Subtype)
) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = Patients),
    vjust = -0.4,
    size = 4
  ) +
  facet_wrap(~ Dataset) +
  scale_fill_manual(values = subtype_colors) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  theme_classic(base_size = 13) +
  labs(
    title = "Breast cancer subtype distribution",
    x = "Molecular subtype",
    y = "Number of patients"
  ) +
  theme(legend.position = "none")

print(p_subtype)

ggsave(
  file.path(figures_dir, "01_subtype_distribution.pdf"),
  plot = p_subtype,
  width = 8,
  height = 5
)


# ==============================================================================
# 11. Examine molecular data distributions
# ==============================================================================

distribution_summary <- imap_dfr(X_train, function(x, omics) {
  
  values <- as.vector(x)
  values <- values[is.finite(values)]
  
  tibble(
    Omics = omics,
    Minimum = min(values),
    Q1 = quantile(values, 0.25),
    Median = median(values),
    Mean = mean(values),
    Q3 = quantile(values, 0.75),
    Maximum = max(values),
    SD = sd(values)
  )
})

print(distribution_summary)

write_csv(
  distribution_summary,
  file.path(results_dir, "molecular_distribution_summary.csv")
)


# Convert matrices into long format for visualization.

expression_long <- imap_dfr(X_train, function(x, omics) {
  
  tibble(
    Omics = omics,
    Value = as.vector(x)
  )
}) %>%
  filter(is.finite(Value))


p_distribution <- ggplot(
  expression_long,
  aes(x = Value, fill = Omics)
) +
  geom_histogram(
    bins = 50,
    color = "white",
    alpha = 0.8
  ) +
  facet_wrap(
    ~ Omics,
    scales = "free",
    ncol = 1
  ) +
  theme_classic(base_size = 13) +
  labs(
    title = "Molecular feature distributions",
    x = "Molecular measurement",
    y = "Frequency"
  ) +
  theme(legend.position = "none")

print(p_distribution)

ggsave(
  file.path(figures_dir, "02_molecular_distributions.pdf"),
  plot = p_distribution,
  width = 8,
  height = 9
)


# ==============================================================================
# 12. Examine feature variability
# ==============================================================================

# Low-variance features may provide limited information
# for distinguishing biological subgroups.

feature_variance <- imap_dfr(X_train, function(x, omics) {
  
  tibble(
    Omics = omics,
    Feature = colnames(x),
    Mean = colMeans(x, na.rm = TRUE),
    SD = apply(x, 2, sd, na.rm = TRUE),
    Variance = apply(x, 2, var, na.rm = TRUE)
  )
})

write_csv(
  feature_variance,
  file.path(results_dir, "feature_variance.csv")
)


p_variance <- feature_variance %>%
  filter(is.finite(Variance)) %>%
  ggplot(aes(x = Omics, y = Variance, fill = Omics)) +
  geom_boxplot(
    width = 0.55,
    outlier.alpha = 0.4
  ) +
  theme_classic(base_size = 13) +
  labs(
    title = "Molecular feature variability",
    x = "Omics layer",
    y = "Feature variance"
  ) +
  theme(legend.position = "none")

print(p_variance)

ggsave(
  file.path(figures_dir, "03_feature_variance.pdf"),
  plot = p_variance,
  width = 9,
  height = 5
)


# ==============================================================================
# 13. Principal Component Analysis
# ==============================================================================

# Scientific objective:
# Determine whether individual molecular datasets capture
# biological variation associated with breast cancer subtypes.
#
# PCA is an unsupervised dimensionality reduction method.
# Subtype labels are used only for visualization.
#
# Each omics dataset is analyzed independently.
# This provides a baseline before multi-omics integration.


run_pca <- function(x, omics_name, subtype) {
  
  # Identify features with finite measurements
  # and non-zero variance.
  
  feature_sd <- apply(x, 2, sd, na.rm = TRUE)
  
  finite_features <- apply(
    x, 2,
    function(z) all(is.finite(z))
  )
  
  keep <- finite_features &
    is.finite(feature_sd) &
    feature_sd > 0
  
  x_pca <- x[, keep, drop = FALSE]
  
  stopifnot(ncol(x_pca) >= 2)
  
  # Center and scale features for exploratory PCA.
  # This does not modify the original molecular matrices.
  
  pca <- prcomp(
    x_pca,
    center = TRUE,
    scale. = TRUE
  )
  
  variance_explained <- 100 *
    pca$sdev^2 / sum(pca$sdev^2)
  
  scores <- as_tibble(
    pca$x,
    rownames = "Sample_ID"
  ) %>%
    mutate(
      Subtype = subtype,
      Omics = omics_name
    )
  
  variance_table <- tibble(
    Omics = omics_name,
    PC = seq_along(variance_explained),
    Variance_explained = variance_explained,
    Cumulative_variance = cumsum(variance_explained)
  )
  
  loadings <- as_tibble(
    pca$rotation,
    rownames = "Feature"
  )
  
  return(list(
    model = pca,
    scores = scores,
    variance = variance_table,
    loadings = loadings,
    retained_features = colnames(x_pca)
  ))
}


# Run PCA independently for each omics layer.

pca_results <- imap(
  X_train,
  function(x, omics) {
    run_pca(x, omics, Y_train)
  }
)


# ==============================================================================
# 14. Plot PCA results
# ==============================================================================

plot_pca <- function(pca_result, omics_name) {
  
  variance <- pca_result$variance
  
  ggplot(
    pca_result$scores,
    aes(
      x = PC1,
      y = PC2,
      color = Subtype
    )
  ) +
    geom_point(
      size = 2.8,
      alpha = 0.8
    ) +
    scale_color_manual(values = subtype_colors) +
    theme_classic(base_size = 13) +
    labs(
      title = paste("PCA:", omics_name),
      x = sprintf(
        "PC1 (%.1f%%)",
        variance$Variance_explained[1]
      ),
      y = sprintf(
        "PC2 (%.1f%%)",
        variance$Variance_explained[2]
      ),
      color = "Subtype"
    )
}


pca_plots <- imap(
  pca_results,
  function(result, omics) {
    plot_pca(result, omics)
  }
)

pca_combined <- wrap_plots(
  pca_plots,
  ncol = 3,
  guides = "collect"
) +
  plot_annotation(
    title = "Single-omics principal component analysis"
  ) &
  theme(legend.position = "bottom")

print(pca_combined)

ggsave(
  file.path(figures_dir, "04_single_omics_PCA.pdf"),
  plot = pca_combined,
  width = 14,
  height = 5
)


# Save individual PCA scores and feature loadings.

iwalk(pca_results, function(result, omics) {
  
  write_csv(
    result$scores,
    file.path(
      results_dir,
      paste0("PCA_scores_", omics, ".csv")
    )
  )
  
  write_csv(
    result$loadings,
    file.path(
      results_dir,
      paste0("PCA_loadings_", omics, ".csv")
    )
  )
})


# ==============================================================================
# 15. PCA variance explained and scree plots
# ==============================================================================

pca_variance <- map_dfr(
  pca_results,
  "variance"
)

write_csv(
  pca_variance,
  file.path(results_dir, "PCA_variance_explained.csv")
)

p_scree <- pca_variance %>%
  filter(PC <= 10) %>%
  ggplot(
    aes(
      x = PC,
      y = Variance_explained,
      color = Omics
    )
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  scale_x_continuous(breaks = 1:10) +
  theme_classic(base_size = 13) +
  labs(
    title = "PCA scree plot",
    x = "Principal component",
    y = "Variance explained (%)"
  )

print(p_scree)

ggsave(
  file.path(figures_dir, "05_PCA_scree_plot.pdf"),
  plot = p_scree,
  width = 8,
  height = 5
)


# Summarize variance explained by the first two PCs.

pca_summary <- pca_variance %>%
  filter(PC <= 2) %>%
  select(Omics, PC, Variance_explained) %>%
  pivot_wider(
    names_from = PC,
    values_from = Variance_explained,
    names_prefix = "PC"
  ) %>%
  mutate(
    Total_PC1_PC2 = PC1 + PC2
  )

print(pca_summary)

write_csv(
  pca_summary,
  file.path(results_dir, "PCA_summary.csv")
)


# ==============================================================================
# 16. Save data for downstream analysis
# ==============================================================================

# Preserve the supplied molecular matrices without additional
# normalization, imputation or feature filtering.
#
# Preprocessing decisions will be made in Day 2.

multiomics_data <- list(
  X_train = X_train,
  Y_train = Y_train,
  X_test = X_test,
  Y_test = Y_test,
  clinical_train = clinical_train,
  clinical_test = clinical_test
)

saveRDS(
  multiomics_data,
  file.path(data_dir, "breast_TCGA_multiomics.rds")
)

saveRDS(
  pca_results,
  file.path(results_dir, "single_omics_PCA.rds")
)


# ==============================================================================
# 17. Record R session information
# ==============================================================================

capture.output(
  sessionInfo(),
  file = file.path(results_dir, "session_info.txt")
)


# ==============================================================================
# 18. Final summary
# ==============================================================================

cat("\n====================================================\n")
cat("DAY 1: DATA EXPLORATION COMPLETED\n")
cat("====================================================\n")

cat("\nDataset dimensions:\n")
print(dimension_summary)

cat("\nQuality control summary:\n")
print(qc_summary)

cat("\nPCA variance explained:\n")
print(pca_summary)

cat("\nData saved to:", data_dir, "\n")
cat("Results saved to:", results_dir, "\n")
cat("Figures saved to:", figures_dir, "\n")

cat("\nNext step: 02_preprocessing.R\n")
cat("====================================================\n")

