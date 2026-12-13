# ==============================================================================
# Day 6: DIABLO Held-Out Test-Set Evaluation
# Multi-Omics Biomarker Discovery
#
# Objective:
# Evaluate the trained DIABLO model using 70 held-out breast cancer samples
# with mRNA and miRNA measurements but no proteomics.
# ==============================================================================

library(tidyverse)
library(mixOmics)

setwd("~/Projects/MultiOmics_Biomarker_Discovery")

# ==============================================================================
# 1. Set up output directories
# ==============================================================================

results_dir <- "results/06_DIABLO_test_evaluation"
figures_dir <- "figures/06_DIABLO_test_evaluation"

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 2. Load existing Day 2 and Day 4 objects
# ==============================================================================

input_file <- "data/diablo_input.rds"
model_file <- "results/04_DIABLO_analysis/diablo_final.rds"
labels_file <- "data/day2_heldout_labels.rds"

stopifnot(
  file.exists(input_file),
  file.exists(model_file),
  file.exists(labels_file)
)

diablo_input <- readRDS(input_file)
diablo_final <- readRDS(model_file)

# Inspect the saved objects and installed mixOmics version.

print(packageVersion("mixOmics"))
print(names(diablo_input))
print(class(diablo_final))
print(diablo_final$ncomp)

stopifnot(
  inherits(diablo_final, "block.splsda"),
  all(diablo_final$ncomp == 2),
  isTRUE(diablo_final$scale)
)

# ==============================================================================
# 3. Prepare held-out test data
# ==============================================================================

# Use the original normalized matrices from Day 2.
# Do not manually Z-score the test data.
# The trained DIABLO model applies its training-derived scaling
# parameters internally during prediction.

X_train <- diablo_input$X_train
X_test <- diablo_input$X_test
Y_train <- diablo_input$Y_train

subtypes <- c("Basal", "Her2", "LumA")
observed_blocks <- c("mRNA", "miRNA")

# Retain only the measured test-set blocks.
# Proteomics is completely absent and is not imputed.

stopifnot(
  setequal(names(X_test), observed_blocks),
  setequal(names(X_train), c("mRNA", "miRNA", "Proteomics"))
)

X_test <- X_test[observed_blocks]

print(lapply(X_train, dim))
print(lapply(X_test, dim))

# Confirm training and testing dimensions.

stopifnot(
  nrow(X_train$mRNA) == 150,
  nrow(X_test$mRNA) == 70,
  nrow(X_test$miRNA) == 70,
  ncol(X_test$mRNA) == 200,
  ncol(X_test$miRNA) == 184,
  identical(rownames(X_test$mRNA), rownames(X_test$miRNA)),
  length(intersect(
    rownames(X_train$mRNA),
    rownames(X_test$mRNA)
  )) == 0
)

# Verify that the test features match the trained model.

stopifnot(
  setequal(
    colnames(X_test$mRNA),
    colnames(diablo_final$X$mRNA)
  ),
  setequal(
    colnames(X_test$miRNA),
    colnames(diablo_final$X$miRNA)
  )
)

# Arrange test features in the same order as the trained model.

X_test$mRNA <- X_test$mRNA[
  , colnames(diablo_final$X$mRNA), drop = FALSE
]

X_test$miRNA <- X_test$miRNA[
  , colnames(diablo_final$X$miRNA), drop = FALSE
]

stopifnot(
  all(is.finite(X_test$mRNA)),
  all(is.finite(X_test$miRNA))
)

message("Test data verified: 70 samples, two observed omics blocks.")

# ==============================================================================
# 4. Predict breast cancer subtypes
# ==============================================================================

# Use the locked Day 4 model.
# mixOmics supports prediction with missing omics blocks.
# No retraining, feature selection or parameter tuning is performed.

prediction_distance <- "centroids.dist"
ncomp_final <- 2

diablo_prediction <- stats::predict(
  diablo_final,
  newdata = X_test,
  dist = prediction_distance
)

# Verify the prediction output structure.

print(names(diablo_prediction))
print(names(diablo_prediction$WeightedVote))

stopifnot(
  !is.null(diablo_prediction$WeightedVote[[prediction_distance]])
)

# Extract weighted-vote predictions using both components.

predicted_class <- diablo_prediction$WeightedVote[[prediction_distance]][, ncomp_final]

predicted_class <- as.character(predicted_class)

print(table(predicted_class, useNA = "ifany"))

stopifnot(
  length(predicted_class) == 70,
  all(is.na(predicted_class) | predicted_class %in% subtypes)
)

# Retain samples without a consensus prediction.
# They must not be excluded from performance calculations.

predicted_class[is.na(predicted_class)] <- "Unclassified"

sample_ids <- rownames(X_test$mRNA)

predictions <- tibble(
  sample = sample_ids,
  model = "Three-omics DIABLO",
  predicted = predicted_class
)

print(table(predictions$predicted))

# ==============================================================================
# 5. Check whether a trained two-omics benchmark already exists
# ==============================================================================

# Day 2 saved two-omics input matrices.
# These matrices alone are not a trained benchmark model.
# Search existing Day 4 RDS files without assuming a benchmark filename.

day4_files <- list.files(
  "results/04_DIABLO_analysis",
  pattern = "\\.rds$",
  full.names = TRUE
)

saved_objects <- purrr::set_names(
  purrr::map(day4_files, readRDS),
  day4_files
)

# Identify saved DIABLO models containing only mRNA and miRNA.

benchmark_models <- purrr::keep(
  saved_objects,
  ~ inherits(.x, "block.splsda") &&
    setequal(names(.x$X), observed_blocks)
)

if (length(benchmark_models) == 1) {
  
  benchmark_model <- benchmark_models[[1]]
  
  message(
    "Existing two-omics benchmark found: ",
    names(benchmark_models)[1]
  )
  
  stopifnot(
    isTRUE(benchmark_model$scale),
    all(benchmark_model$ncomp == 2),
    nrow(benchmark_model$X$mRNA) == 150,
    identical(
      rownames(benchmark_model$X$mRNA),
      rownames(X_train$mRNA)
    ),
    setequal(
      colnames(X_test$mRNA),
      colnames(benchmark_model$X$mRNA)
    ),
    setequal(
      colnames(X_test$miRNA),
      colnames(benchmark_model$X$miRNA)
    )
  )
  
  # Match feature order to the benchmark model.
  
  X_test_benchmark <- list(
    mRNA = X_test$mRNA[
      , colnames(benchmark_model$X$mRNA), drop = FALSE
    ],
    miRNA = X_test$miRNA[
      , colnames(benchmark_model$X$miRNA), drop = FALSE
    ]
  )
  
  benchmark_prediction <- predict(
    benchmark_model,
    newdata = X_test_benchmark,
    dist = prediction_distance
  )
  
  benchmark_class <- as.character(
    benchmark_prediction$WeightedVote[[prediction_distance]][, ncomp_final]
  )
  
  stopifnot(
    length(benchmark_class) == 70,
    all(is.na(benchmark_class) | benchmark_class %in% subtypes)
  )
  
  benchmark_class[is.na(benchmark_class)] <- "Unclassified"
  
  predictions <- bind_rows(
    predictions,
    tibble(
      sample = sample_ids,
      model = "Two-omics DIABLO",
      predicted = benchmark_class
    )
  )
  
} else if (length(benchmark_models) == 0) {
  
  message(
    "No saved two-omics benchmark model found in Day 4 results. ",
    "Benchmark comparison skipped. No model retraining performed."
  )
  
} else {
  
  message(
    "Multiple two-omics models found. ",
    "Benchmark comparison skipped to avoid arbitrary model selection."
  )
  
  print(names(benchmark_models))
}
print(day4_files)
print(names(benchmark_models))
# ==============================================================================
# 6. Load true held-out subtypes
# ==============================================================================

# Test labels are loaded only after predictions have been generated.
# They are used exclusively for performance evaluation.

Y_test <- readRDS(labels_file)

stopifnot(
  length(Y_test) == 70,
  !is.null(names(Y_test)),
  !anyDuplicated(names(Y_test)),
  setequal(names(Y_test), sample_ids)
)

# Align true subtypes with sample IDs.

Y_test <- Y_test[sample_ids]

stopifnot(
  !anyNA(Y_test),
  setequal(as.character(Y_test), subtypes)
)

true_labels <- tibble(
  sample = sample_ids,
  observed = as.character(Y_test)
)

predictions <- predictions %>%
  left_join(true_labels, by = "sample") %>%
  dplyr::select(sample, model, observed, predicted) %>%
  mutate(correct = observed == predicted)

print(table(Y_test))
print(predictions, n = 10)

# ==============================================================================
# 7. Calculate overall accuracy
# ==============================================================================

# Accuracy = correctly classified samples / all test samples.
# Unclassified samples are counted as incorrect predictions.

overall_metrics <- predictions %>%
  group_by(model) %>%
  summarise(
    n_test = n(),
    n_correct = sum(correct),
    n_incorrect = sum(!correct),
    n_unclassified = sum(predicted == "Unclassified"),
    accuracy = mean(correct),
    .groups = "drop"
  )

# ==============================================================================
# 8. Calculate subtype-specific sensitivity and specificity
# ==============================================================================

# Each subtype is evaluated against the other two subtypes.
#
# Sensitivity = TP / (TP + FN)
# Specificity = TN / (TN + FP)
#
# TP: correctly predicted as the target subtype
# FN: target subtype missed by the model
# FP: another subtype incorrectly predicted as the target
# TN: another subtype not predicted as the target

subtype_metrics <- predictions %>%
  cross_join(tibble(subtype = subtypes)) %>%
  group_by(model, subtype) %>%
  summarise(
    n_subtype = sum(observed == subtype),
    TP = sum(observed == subtype & predicted == subtype),
    FN = sum(observed == subtype & predicted != subtype),
    FP = sum(observed != subtype & predicted == subtype),
    TN = sum(observed != subtype & predicted != subtype),
    .groups = "drop"
  ) %>%
  mutate(
    sensitivity = TP / (TP + FN),
    specificity = TN / (TN + FP),
    error_rate = 1 - sensitivity
  )

# ==============================================================================
# 9. Calculate balanced error rate
# ==============================================================================

# BER is the average error rate across Basal, Her2 and LumA.
# Each subtype receives equal weight regardless of sample size.
# Lower BER indicates better classification performance.

ber_metrics <- subtype_metrics %>%
  group_by(model) %>%
  summarise(
    BER = mean(error_rate),
    balanced_accuracy = mean(sensitivity),
    .groups = "drop"
  )

overall_metrics <- overall_metrics %>%
  left_join(ber_metrics, by = "model")

# Print final performance metrics.

cat("\nOverall predictive performance:\n")
print(overall_metrics, width = Inf)

cat("\nSubtype-specific predictive performance:\n")
print(subtype_metrics, n = Inf, width = Inf)

# ==============================================================================
# 10. Generate confusion matrix
# ==============================================================================

# Rows represent true subtypes.
# Columns represent predicted subtypes.
# Diagonal cells represent correctly classified samples.

predicted_levels <- subtypes

if (any(predictions$predicted == "Unclassified")) {
  predicted_levels <- c(subtypes, "Unclassified")
}

confusion_matrix <- predictions %>%
  mutate(
    observed = factor(observed, levels = subtypes),
    predicted = factor(predicted, levels = predicted_levels)
  ) %>%
  count(model, observed, predicted, .drop = FALSE) %>%
  group_by(model, observed) %>%
  mutate(
    proportion = n / sum(n)
  ) %>%
  ungroup()

cat("\nConfusion matrix:\n")

print(
  xtabs(
    n ~ observed + predicted + model,
    data = confusion_matrix
  )
)

# ==============================================================================
# 11. Generate one summary PDF figure
# ==============================================================================

# Display classification counts and percentages within each true subtype.
# Include overall accuracy and BER above each confusion matrix.

model_labels <- overall_metrics %>%
  mutate(
    model_label = paste0(
      model,
      "\nAccuracy: ", sprintf("%.1f%%", accuracy * 100),
      " | BER: ", sprintf("%.1f%%", BER * 100)
    )
  ) %>%
  dplyr::select(model, model_label)

plot_data <- confusion_matrix %>%
  left_join(model_labels, by = "model") %>%
  mutate(
    cell_label = paste0(
      n, "\n(",
      sprintf("%.1f%%", proportion * 100),
      ")"
    )
  )

p1 <- ggplot(
  plot_data,
  aes(x = predicted, y = observed, fill = proportion)
) +
  geom_tile(
    colour = "white",
    linewidth = 1
  ) +
  geom_text(
    aes(label = cell_label, colour = proportion > 0.5),
    size = 4.5
  ) +
  scale_colour_manual(
    values = c("FALSE" = "black", "TRUE" = "white"),
    guide = "none"
  ) +
  scale_fill_gradient(
    low = "white",
    high = "#2166AC",
    limits = c(0, 1),
    labels = scales::label_percent()
  ) +
  scale_y_discrete(limits = rev(subtypes)) +
  facet_wrap(~ model_label, nrow = 1) +
  coord_equal() +
  labs(
    title = "DIABLO held-out test-set evaluation",
    subtitle = "70 breast cancer samples | mRNA and miRNA available",
    x = "Predicted subtype",
    y = "Observed subtype",
    fill = "Proportion",
    caption = "Two components; centroid distance; weighted voting."
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold", size = 10),
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "right"
  )

print(p1)

ggsave(
  filename = file.path(
    figures_dir,
    "01_DIABLO_test_performance.pdf"
  ),
  plot = p1,
  width = ifelse(nrow(overall_metrics) > 1, 12, 7),
  height = 6
)

# ==============================================================================
# 12. Save one CSV results table
# ==============================================================================

# Combine overall metrics, subtype-specific metrics and confusion matrix
# counts into one tidy results table.

overall_results <- overall_metrics %>%
  pivot_longer(
    cols = -model,
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    category = "Overall performance",
    subtype = "All"
  )

subtype_results <- subtype_metrics %>%
  pivot_longer(
    cols = -c(model, subtype),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(category = "Subtype performance")

confusion_results <- confusion_matrix %>%
  transmute(
    model,
    category = "Confusion matrix",
    subtype = as.character(observed),
    metric = paste0("Predicted_", predicted),
    value = as.numeric(n)
  )

final_results <- bind_rows(
  overall_results,
  subtype_results,
  confusion_results
) %>%
  dplyr::select(
    model,
    category,
    subtype,
    metric,
    value
  ) %>%
  mutate(value = round(value, 6))

write_csv(
  final_results,
  file.path(results_dir, "diablo_test_performance.csv")
)

# ==============================================================================
# 13. Final summary
# ==============================================================================

cat("\n========================================\n")
cat("Day 6: DIABLO test evaluation complete\n")
cat("========================================\n")

print(overall_metrics, width = Inf)

print(
  subtype_metrics %>%
    dplyr::select(
      model,
      subtype,
      n_subtype,
      sensitivity,
      specificity
    ),
  n = Inf,
  width = Inf
)

cat("\nResults saved to:\n")
cat(results_dir, "\n")
cat(figures_dir, "\n")

cat("\nNo test-set tuning or model retraining performed.\n")

# ==============================================================================
# End of Day 6
# ==============================================================================
