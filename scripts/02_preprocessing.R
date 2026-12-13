# ==============================================================================
# Multi-Omics Biomarker Discovery | Day 2: Preprocessing
# Sasi Arunachalam | breast.TCGA | Run sections sequentially in RStudio
# ==============================================================================
# Day 1 input: data/breast_TCGA_multiomics.rds (never overwritten).
# No model fitting, feature selection by PCA, or test-set tuning today.
# All model-development decisions use the discovery/training cohort only.
# ==============================================================================

# 01. Setup --------------------------------------------------------------------
library(tidyverse)

set.seed(2026)
project_dir <- path.expand("~/Projects/MultiOmics_Biomarker_Discovery")
if (!dir.exists(project_dir)) stop("Project directory not found: ", project_dir)
setwd(project_dir)

results_dir <- "results/02_preprocessing"
figures_dir <- "figures/02_preprocessing"
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

subtype_levels <- c("Basal", "Her2", "LumA")
block_names <- c("mRNA", "miRNA", "Proteomics")
shared_blocks <- c("mRNA", "miRNA")

# Reuse a named Day 1 subtype palette if it exists in the R session.
# Otherwise try a literal c(...) assignment in the Day 1 script, without
# sourcing or executing Day 1. Default to ggplot2's three-class hue palette.
find_day1_palette <- function() {
  candidates <- c("subtype_colors", "subtype_colours", "subtype_cols",
                  "subtype_palette", "colors_subtype", "cols_subtype")
  valid <- function(x) is.character(x) && length(x) == 3 &&
    setequal(names(x), subtype_levels) &&
    all(vapply(x, function(z) !inherits(try(grDevices::col2rgb(z),
                                             silent = TRUE), "try-error"), logical(1)))
  for (nm in candidates) {
    x <- get0(nm, envir = .GlobalEnv, inherits = FALSE)
    if (valid(x)) return(x[subtype_levels])
  }
  path <- "scripts/01_data_exploration.R"
  if (file.exists(path)) {
    expressions <- tryCatch(parse(path), error = function(e) expression())
    for (e in expressions) {
      if (!is.call(e) || length(e) != 3 ||
          !as.character(e[[1]])[1] %in% c("<-", "=")) next
      rhs <- e[[3]]
      if (!is.call(rhs) || !identical(rhs[[1]], as.name("c"))) next
      args <- as.list(rhs)[-1]
      if (length(args) == 3 && all(vapply(args, is.character, logical(1)))) {
        x <- unlist(args)
        if (valid(x)) return(x[subtype_levels])
      }
    }
  }
  message("Day 1 palette not recovered; using default hues. Edit subtype_colors if needed.")
  setNames(scales::hue_pal()(3), subtype_levels)
}
subtype_colors <- find_day1_palette()
plot_theme <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey94", colour = NA),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold"),
        legend.position = "bottom")
save_plot <- function(p, filename, width = 10, height = 6) {
  ggsave(file.path(figures_dir, paste0(filename, ".pdf")), p,
         width = width, height = height, units = "in", bg = "white")
  ggsave(file.path(figures_dir, paste0(filename, ".png")), p,
         width = width, height = height, units = "in", dpi = 300, bg = "white")
}
save_table <- function(x, filename) {
  write_csv(x, file.path(results_dir, paste0(filename, ".csv")))
}

# 02. Load Day 1 object and verify alignment ------------------------------------
input_path <- "data/breast_TCGA_multiomics.rds"
if (!file.exists(input_path)) stop("Missing Day 1 input: ", input_path)
day1 <- readRDS(input_path)
print(names(day1))
str(day1, max.level = 1)

# Accept the common Day 1 list layout (X_train, X_test, Y_train, Y_test)
# or the original mixOmics-style data.train / data.test nested layout.
pick <- function(x, keys) {
  for (k in keys) if (!is.null(x[[k]])) return(x[[k]])
  NULL
}
raw_train <- pick(day1, c("X_train", "X.train", "train", "data.train", "data_train"))
raw_test  <- pick(day1, c("X_test", "X.test", "test", "data.test", "data_test"))
if (is.null(raw_train) || is.null(raw_test))
  stop("Unexpected Day 1 RDS structure. Inspect names(day1) and str(day1, max.level=2).")

Y_train_saved <- pick(day1, c("Y_train", "Y.train", "y_train", "subtype_train"))
Y_test_saved  <- pick(day1, c("Y_test", "Y.test", "y_test", "subtype_test"))
if (is.null(Y_train_saved)) Y_train_saved <- pick(raw_train, c("subtype", "Y", "y"))
if (is.null(Y_test_saved)) Y_test_saved <- pick(raw_test, c("subtype", "Y", "y"))
if (!is.null(raw_train$X)) raw_train <- raw_train$X
if (!is.null(raw_test$X)) raw_test <- raw_test$X

standardize_blocks <- function(x, blocks) {
  aliases <- list(mRNA = c("mrna"), miRNA = c("mirna"),
                  Proteomics = c("protein", "proteomics", "proteome"))
  out <- setNames(lapply(blocks, function(b) {
    idx <- which(tolower(names(x)) %in% aliases[[b]])
    if (length(idx) != 1) stop("Missing or ambiguous omics block: ", b)
    m <- as.matrix(x[[idx]])
    if (!is.numeric(m)) stop("Non-numeric matrix: ", b)
    if (any(!is.finite(m))) stop("Non-finite values: ", b)
    if (is.null(rownames(m)) || is.null(colnames(m)) ||
        anyNA(rownames(m)) || anyNA(colnames(m)) ||
        any(!nzchar(rownames(m))) || any(!nzchar(colnames(m))) ||
        anyDuplicated(rownames(m)) || anyDuplicated(colnames(m)))
      stop("Invalid sample/feature identifiers in ", b)
    m
  }), blocks)
  ids <- rownames(out[[1]])
  for (b in blocks) {
    if (!setequal(rownames(out[[b]]), ids)) stop("Sample mismatch: ", b)
    out[[b]] <- out[[b]][ids, , drop = FALSE]
  }
  out
}
# Unnamed labels follow the original mRNA row order (Day 1 assumption).
X_train <- standardize_blocks(raw_train, block_names)
X_test <- standardize_blocks(raw_test, shared_blocks)

align_labels <- function(y, ids) {
  if (is.null(y) || length(y) != length(ids)) stop("Missing/mismatched labels.")
  if (!is.null(names(y))) {
    if (anyDuplicated(names(y)) || !setequal(names(y), ids))
      stop("Named labels do not match sample IDs.")
    y <- y[ids]
  } else message("Unnamed labels: assuming Day 1 mRNA sample order.")
  y <- factor(as.character(y), levels = subtype_levels)
  if (anyNA(y)) stop("Unknown or missing subtype.")
  names(y) <- ids
  y
}
Y_train <- align_labels(Y_train_saved, rownames(X_train$mRNA))
Y_test <- align_labels(Y_test_saved, rownames(X_test$mRNA))

stopifnot(nrow(X_train$mRNA) == 150, nrow(X_test$mRNA) == 70,
          identical(unname(vapply(X_train, ncol, integer(1))), c(200L,184L,142L)),
          length(intersect(names(Y_train), names(Y_test))) == 0)
for (b in shared_blocks) {
  if (!setequal(colnames(X_train[[b]]), colnames(X_test[[b]])))
    stop("Train/test feature mismatch: ", b)
  X_test[[b]] <- X_test[[b]][, colnames(X_train[[b]]), drop = FALSE]
}
print(lapply(X_train, dim))
print(lapply(X_test, dim))
print(table(Y_train))
# Y_test is stored separately for final evaluation; not used in preprocessing.

# 03. Document source normalization and inspect original feature scales ---------
# The mixOmics breast.TCGA manual confirms normalization, preprocessing
# and substantial filtering were already performed upstream.
# Exact assays' transformations, normalization parameters, and filtering fit
# populations are not specified in that help page. Do not infer them from
# distribution shape, log-transform again, or apply count-based normalization.
# Upstream discovery/test leakage cannot be ruled out from this package dataset.
# References:
# https://bioconductor.org/packages/release/bioc/html/mixOmics.html
# https://mixomics.org/mixdiablo/diablo-tcga-case-study/
# https://rdrr.io/bioc/MOFA2/f/vignettes/getting_started_R.Rmd

provenance <- tibble(
  block = block_names, features = vapply(X_train, ncol, integer(1)),
  upstream_normalized = TRUE, upstream_filtered = TRUE,
  exact_upstream_method = "Not specified in dataset help",
  day2_extra_log_transform = FALSE, day2_imputation = FALSE,
  filtering_policy = "Retain every eligible supplied feature"
)
save_table(provenance, "preprocessing_provenance")

summarize_features <- function(X, stage, cohort = "Training") {
  imap_dfr(X, function(m, b) tibble(
    block = b, feature = colnames(m), stage = stage, cohort = cohort,
    mean = colMeans(m), sd = apply(m, 2, sd),
    median = apply(m, 2, median), min = apply(m, 2, min),
    max = apply(m, 2, max), negative_fraction = colMeans(m < 0),
    zero_fraction = colMeans(m == 0)
  ))
}
original_stats <- summarize_features(X_train, "Original")
stopifnot(all(is.finite(original_stats$sd)), all(original_stats$sd > 0))
save_table(original_stats, "original_feature_statistics")
original_summary <- original_stats %>% group_by(block) %>%
  summarize(n_features = n(), median_feature_mean = median(mean),
            median_feature_sd = median(sd), min_feature_sd = min(sd),
            max_feature_sd = max(sd),
            approximately_centered = sum(abs(mean) < 1e-6),
            approximately_unit_sd = sum(abs(sd - 1) < 1e-6),
            near_constant = sum(sd < 1e-6), .groups = "drop")
print(original_summary)
save_table(original_summary, "original_scale_summary")

# 04. Sample-level QC: distribution and candidate outliers ----------------------
# Outlier flags are exploratory. They are NOT automatic exclusion criteria.
# A genuine biological subtype may be extreme in a molecular block.
# Assess within training only; no threshold is learned from held-out samples.
# Robust z scores use median and MAD (normal-consistent scale).
robust_z <- function(v) {
  s <- mad(v, constant = 1.4826)
  if (!is.finite(s) || s <= .Machine$double.eps) return(rep(NA_real_, length(v)))
  (v - median(v)) / s
}
sample_qc <- imap_dfr(X_train, function(m, b) {
  tibble(block = b, sample_id = rownames(m),
         subtype = unname(Y_train[rownames(m)]),
         sample_median = apply(m, 1, median),
         sample_iqr = apply(m, 1, IQR),
         sample_mean = rowMeans(m), sample_sd = apply(m, 1, sd)) %>%
    mutate(median_robust_z = robust_z(sample_median),
           iqr_robust_z = robust_z(sample_iqr),
           distribution_flag = coalesce(abs(median_robust_z) > 3.5, FALSE) |
                               coalesce(abs(iqr_robust_z) > 3.5, FALSE))
})

# PCA distance is a complementary training-only diagnostic, not a formal test.
# Use up to five PCs, scale scores by each PC SD, then calculate distance.
# Flag unusually high distances relative to the median/MAD of distances.
pca_qc <- imap_dfr(X_train, function(m, b) {
  fit <- prcomp(m, center = TRUE, scale. = TRUE, rank. = 5)
  usable <- which(fit$sdev[seq_len(ncol(fit$x))] > 1e-10)
  scores <- sweep(fit$x[, usable, drop = FALSE], 2, fit$sdev[usable], "/")
  distance <- sqrt(rowSums(scores^2))
  distance_z <- robust_z(distance)
  tibble(block = b, sample_id = rownames(m), PC1 = fit$x[,1], PC2 = fit$x[,2],
         pca_distance = distance, pca_distance_robust_z = distance_z,
         pca_flag = coalesce(distance_z > 3.5, FALSE))
})
sample_qc <- left_join(sample_qc, pca_qc, by = c("block", "sample_id")) %>%
  mutate(outlier_flag = distribution_flag | pca_flag)
flagged <- filter(sample_qc, outlier_flag)
save_table(sample_qc, "training_sample_qc")
save_table(flagged, "candidate_outliers")
outlier_summary <- sample_qc %>% group_by(block) %>%
  summarize(samples = n(), distribution_flags = sum(distribution_flag),
            pca_flags = sum(pca_flag), any_flag = sum(outlier_flag),
            .groups = "drop")
print(outlier_summary)
print(flagged %>% select(block, sample_id, subtype, distribution_flag, pca_flag))
save_table(outlier_summary, "outlier_summary")

# Sorted sample-level median and IQR; gray outline identifies candidates.
qc_long <- sample_qc %>% select(block, sample_id, subtype, outlier_flag,
                               sample_median, sample_iqr) %>%
  pivot_longer(c(sample_median, sample_iqr), names_to = "metric", values_to = "value") %>%
  group_by(block, metric) %>% arrange(value, .by_group = TRUE) %>%
  mutate(sample_rank = row_number()) %>% ungroup()
qc_long$metric <- recode(qc_long$metric, sample_median = "Median", sample_iqr = "IQR")
# Separate y scales per block and metric via facet_wrap.
p1 <- ggplot(qc_long, aes(sample_rank, value, colour = subtype)) +
  geom_point(size = 1.7, alpha = .85) +
  geom_point(data = filter(qc_long, outlier_flag), shape = 1, colour = "black", size = 3) +
  facet_wrap(vars(metric, block), scales = "free_y", ncol = 3) +
  scale_colour_manual(values = subtype_colors) + plot_theme +
  labs(title = "Sample-level distribution diagnostics", x = "Sample rank within block",
       y = "Original measurement scale", colour = "Subtype",
       caption = "Circled points are review candidates, not exclusions.")
save_plot(p1, "01_sample_distributions", 11, 6.5)

p2 <- ggplot(sample_qc, aes(PC1, PC2, colour = subtype)) +
  geom_point(size = 2, alpha = .8) +
  geom_point(data = flagged, shape = 1, colour = "black", size = 3.5) +
  facet_wrap(~block, scales = "free") + scale_colour_manual(values = subtype_colors) +
  plot_theme + labs(title = "Training PCA and candidate outliers",
                    x = "PC1 score", y = "PC2 score", colour = "Subtype",
                    caption = "Flags include distribution and five-PC distance diagnostics.")
save_plot(p2, "02_pca_outlier_diagnostics", 11, 4.5)

print(outlier_summary, width = Inf)

print(flagged, width = Inf)
flagged %>%
  count(sample_id, subtype, name = "n_flagged_blocks") %>%
  arrange(desc(n_flagged_blocks))

# 05. Feature-level centering and scaling ---------------------------------------
# Fit means and SDs ONLY on the analysis/training rows supplied to this function.
# Z_ij = (X_ij - training_mean_j) / training_SD_j
# Constant features are not silently dropped; a fold with constant features
# stops for explicit handling (a future fold-local zero-variance filter).
# Do not use globally scaled training matrices for internal CV.
fit_preprocessing <- function(X, method = c("zscore", "center", "equal_energy")) {
  method <- match.arg(method)
  imap(X, function(m, b) {
    mu <- colMeans(m)
    s <- apply(m, 2, sd)
    if (any(!is.finite(s) | s <= 0)) stop("Zero/nonfinite feature SD in ", b,
      ". Handle within this analysis fold before fitting.")
    divisor <- if (method == "center") setNames(rep(1, ncol(m)), colnames(m)) else s
    # After z-scoring, sum of sample variances in a block equals p.
    # Dividing by sqrt(p) equalizes the sum across views to 1.
    block_divisor <- if (method == "equal_energy") sqrt(ncol(m)) else 1
    list(features = colnames(m), center = mu, scale = divisor,
         block_divisor = block_divisor, method = method)
  })
}
apply_preprocessing <- function(X, pars) {
  if (!all(names(X) %in% names(pars))) stop("Unknown block.")
  imap(X, function(m, b) {
    p <- pars[[b]]
    if (!setequal(colnames(m), p$features)) stop("Feature mismatch: ", b)
    m <- m[, p$features, drop = FALSE]
    z <- sweep(sweep(m, 2, p$center, "-"), 2, p$scale, "/") / p$block_divisor
    stopifnot(all(is.finite(z)))
    z
  })
}
params_z <- fit_preprocessing(X_train, "zscore")
params_center <- fit_preprocessing(X_train, "center")
params_equal <- fit_preprocessing(X_train, "equal_energy")
X_train_z <- apply_preprocessing(X_train, params_z)
X_test_z <- apply_preprocessing(X_test, params_z)
X_train_center <- apply_preprocessing(X_train, params_center)
X_train_equal <- apply_preprocessing(X_train, params_equal)
stopifnot(all(vapply(X_train_z, function(m)
  max(abs(colMeans(m))) < 1e-8 && max(abs(apply(m, 2, sd) - 1)) < 1e-8,
  logical(1))))

feature_stats <- bind_rows(original_stats,
                           summarize_features(X_train_center, "Centered"),
                           summarize_features(X_train_z, "Z-scored"),
                           summarize_features(X_train_equal, "Equal energy"))
save_table(feature_stats, "training_feature_scaling_statistics")
scale_audit <- bind_rows(
  summarize_features(X_train_z, "Training-derived z-score", "Training"),
  summarize_features(X_test_z, "Training-derived z-score", "Testing")
)
# Test means/SD need not equal 0/1; this is correct. The test rows are never
# independently centered or standardized. This audit uses no test labels.
save_table(scale_audit, "train_test_scaling_audit")
params_table <- imap_dfr(params_z, function(p, b) tibble(
  block = b, feature = p$features, training_mean = unname(p$center),
  training_sd = unname(p$scale)))
save_table(params_table, "training_scaling_parameters")
saveRDS(params_z, "data/day2_scaling_parameters.rds")

stage_levels <- c("Original", "Centered", "Z-scored", "Equal energy")
feature_plot_data <- feature_stats %>%
  mutate(stage = factor(stage, levels = stage_levels)) %>%
  select(block, feature, stage, mean, sd) %>%
  pivot_longer(c(mean, sd), names_to = "metric", values_to = "value")
p3 <- ggplot(feature_plot_data, aes(stage, value, fill = stage)) +
  geom_boxplot(width = .65, outlier.size = .65) +
  facet_wrap(vars(metric, block), scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c("Original" = "#9C9C9C", "Centered" = "#7FB3C9",
                                "Z-scored" = "#2978A0", "Equal energy" = "#D6A45D")) +
  plot_theme + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1)) +
  labs(title = "Feature-level centering and scaling", x = NULL, y = "Feature statistic")
save_plot(p3, "03_feature_centering_scaling", 11, 7)

feature_stats %>%
  group_by(block, stage) %>%
  summarise(
    median_feature_mean = median(mean),
    median_feature_sd = median(sd),
    .groups = "drop"
  ) %>%
  print(n = Inf)

# 06. Block-level scaling: compare methods, do not select using test results -----
# Feature z-scoring: individual features have comparable variance.
# Block/view scaling: one scalar applied to all measurements of a view.
# Equal-energy scaling shown here is a DEMONSTRATION (not default DIABLO/MOFA).
# MOFA2 scale_views is variance-based view scaling, not identical to sqrt(p).
# Equal feature variance does not imply equal influence of correlated blocks.
block_summary <- feature_stats %>%
  group_by(block, stage) %>%
  summarize(features = n(), mean_feature_variance = mean(sd^2),
            total_feature_variance = sum(sd^2), .groups = "drop") %>%
  group_by(stage) %>%
  mutate(variance_share = total_feature_variance / sum(total_feature_variance)) %>%
  ungroup() %>% mutate(stage = factor(stage, levels = stage_levels))
print(block_summary)
save_table(block_summary, "block_scaling_comparison")
p4 <- ggplot(block_summary, aes(stage, variance_share, fill = block)) +
  geom_col(width = .68) + scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c(mRNA = "#4477AA", miRNA = "#228833", Proteomics = "#CC6677")) +
  plot_theme + labs(title = "Relative contribution to total feature variance",
                    x = NULL, y = "Share of summed training variance", fill = "Omics",
                    caption = "Variance share is descriptive; it is not model importance.")
save_plot(p4, "04_block_scaling_comparison", 8, 5)
print(block_summary, n = Inf, width = Inf)
# 07. Stratified cross-validation design ----------------------------------------
# Fixed stratified outer folds, training only. Each sample is held out once.
# For nested CV, generate new inner folds INSIDE the outer analysis subset.
# Do not estimate preprocessing, select biomarkers, tune keepX/ncomp/design,
# or train a latent model using outer assessment rows or the external test.
make_stratified_folds <- function(y, k = 5, seed = 2026) {
  stopifnot(k >= 2, !anyNA(y), all(table(y) >= k))
  set.seed(seed)
  fold_id <- integer(length(y))
  for (lev in levels(y)) {
    idx <- which(y == lev)
    fold_id[sample(idx)] <- rep(seq_len(k), length.out = length(idx))
  }
  setNames(lapply(seq_len(k), function(i) which(fold_id == i)), paste0("Fold", seq_len(k)))
}
cv_folds <- make_stratified_folds(Y_train, k = 5)
fold_assignments <- imap_dfr(cv_folds, function(idx, fold)
  tibble(fold = fold, sample_id = names(Y_train)[idx], subtype = unname(Y_train[idx])))
stopifnot(nrow(fold_assignments) == nrow(X_train$mRNA),
          !anyDuplicated(fold_assignments$sample_id))
print(table(fold_assignments$fold, fold_assignments$subtype))
save_table(fold_assignments, "stratified_cv_folds")

# For externally standardized methods such as a future MOFA factor workflow:
# This example verifies preprocessing can be fit inside each CV analysis fold.
# Model fitting is deliberately deferred; no fold outcomes are estimated.
fold_scaling_audit <- imap_dfr(cv_folds, function(assessment_idx, fold) {
  analysis_idx <- setdiff(seq_along(Y_train), assessment_idx)
  analysis <- map(X_train, ~ .x[analysis_idx, , drop = FALSE])
  assessment <- map(X_train, ~ .x[assessment_idx, , drop = FALSE])
  pars <- fit_preprocessing(analysis, "zscore")
  z_analysis <- apply_preprocessing(analysis, pars)
  z_assessment <- apply_preprocessing(assessment, pars)
  imap_dfr(z_analysis, function(m, b) tibble(
    fold = fold, block = b, analysis_n = nrow(m),
    assessment_n = nrow(z_assessment[[b]]),
    features = ncol(m), max_abs_analysis_mean = max(abs(colMeans(m))),
    max_abs_analysis_sd_minus_1 = max(abs(apply(m, 2, sd) - 1)),
    max_abs_assessment_mean = max(abs(colMeans(z_assessment[[b]])))
  ))
})
save_table(fold_scaling_audit, "cv_scaling_audit")

table(fold_assignments$fold, fold_assignments$subtype)
print(fold_scaling_audit, n = Inf, width = Inf)
# 08. Missing proteomics and method-specific inputs -----------------------------
# DIABLO: use original continuous matrices (samples x features) and
# block.splsda(..., scale = TRUE) so each fit performs its own standardization.
# For CV use only these original matrices and fit anew within each fold.
# Three-view training model: predict with only named available blocks
# if supported by the installed mixOmics predict method. Compare performance
# to a two-view model trained and tested on the same two measured modalities.
# Never create fake zero-valued proteins or impute them from test labels.
diablo_input <- list(
  X_train = X_train, X_test = X_test, Y_train = Y_train,
  X_train_2view = X_train[shared_blocks], X_test_2view = X_test,
  cv_folds = cv_folds, scale = TRUE
)
saveRDS(diablo_input, "data/diablo_input.rds")

# MOFA+: unsupervised latent factor discovery, training only.
# Use z-scored features as this project's initial convention, then examine
# centered-only data as a sensitivity analysis if needed (not test-tuned).
# MOFA2 takes matrices with FEATURES in rows and SAMPLES in columns.
# Use one group; subtype is metadata for interpretation, not a grouping variable.
# Use Gaussian likelihoods, scale_views = FALSE for these already z-scored inputs.
# To prevent leakage, a model for CV must be refit within each analysis fold;
# factors from all 150 patients cannot be used in CV as if they were fixed.
# Test matrices are stored separately for later training-model projection only.
# Do not append test samples to a MOFA discovery fit; do not fit an independent
# test MOFA and compare its factor coordinates as if aligned with training.
# A future dedicated projection method must support missing views and reuse
# the training weights/likelihood and transformations; not implemented today.
mofa_train <- map(X_train_z, t)
mofa_test <- map(X_test_z, t)
mofa_input <- list(
  X_train = mofa_train, X_test_observed = mofa_test,
  X_train_centered = map(X_train_center, t),
  sample_metadata = tibble(sample = names(Y_train), subtype = unname(Y_train),
                           group = "Training"),
  preprocessing = params_z, scale_views = FALSE,
  likelihoods = setNames(rep("gaussian", length(block_names)), block_names)
)
saveRDS(mofa_input, "data/mofa_input.rds")

# Keep held-out outcomes separate from the model-fitting inputs.
saveRDS(Y_test, "data/day2_heldout_labels.rds")
coverage <- expand_grid(cohort = c("Training", "Testing"), block = block_names) %>%
  mutate(n_samples = if_else(cohort == "Training", 150L, 70L),
         available = cohort == "Training" | block %in% shared_blocks,
         feature_count = unname(vapply(X_train, ncol, integer(1))[block]),
         observed_features = if_else(available, feature_count, 0L))
save_table(coverage, "omics_availability")
p5 <- ggplot(coverage, aes(block, cohort, fill = available)) +
  geom_tile(colour = "white", linewidth = 1.5) +
  geom_text(aes(label = if_else(available, paste(n_samples, "x", feature_count),
                                "Not measured")), size = 4) +
  scale_fill_manual(values = c("TRUE" = "#8EC5AF", "FALSE" = "#E8E8E8")) +
  plot_theme + theme(panel.grid = element_blank(), legend.position = "none") +
  labs(title = "Omics availability by cohort", x = NULL, y = NULL)
save_plot(p5, "05_omics_availability", 7, 3.5)

lapply(mofa_input$X_train, dim)

lapply(mofa_input$X_test_observed, dim)

lapply(diablo_input$X_train, dim)

lapply(diablo_input$X_test, dim)

print(coverage)


# 09. Final integrity checks and save reproducibility information ----------------
stopifnot(sum(vapply(X_train, ncol, integer(1))) == 526L,
          sum(vapply(X_test, ncol, integer(1))) == 384L,
          identical(names(diablo_input$X_test), shared_blocks),
          all(vapply(mofa_train, function(m) identical(colnames(m), names(Y_train)), logical(1))),
          all(vapply(mofa_test, function(m) identical(colnames(m), names(Y_test)), logical(1))))
for (b in block_names) {
  stopifnot(identical(rownames(mofa_train[[b]]), colnames(X_train[[b]])),
            all(is.finite(mofa_train[[b]])))
}
# Save complete preprocessing bundle without test outcomes, for reproducibility.
saveRDS(list(X_train = X_train, X_test = X_test, Y_train = Y_train,
             X_train_z = X_train_z, X_test_z = X_test_z,
             parameters = list(zscore = params_z, center = params_center,
                               equal_energy = params_equal),
             folds = cv_folds, sample_qc = sample_qc,
             subtype_colors = subtype_colors),
        "data/breast_TCGA_preprocessed.rds")
manifest <- tibble(
  method = c("DIABLO", "DIABLO two-view benchmark", "MOFA+"),
  training_views = c(3L, 2L, 3L), test_observed_views = 2L,
  training_features = c(526L, 384L, 526L), test_observed_features = 384L,
  orientation = c("samples x features", "samples x features", "features x samples"),
  scaling = c("Internal scale=TRUE", "Internal scale=TRUE",
              "Training feature z-score; scale_views=FALSE")
)
save_table(manifest, "model_input_manifest")
writeLines(capture.output(sessionInfo()), file.path(results_dir, "session_info.txt"))
print(manifest)

print(manifest, width = Inf)
list.files("data", pattern = "\\.rds$")

list.files("results/02_preprocessing")

list.files("figures/02_preprocessing")

message("Day 2 preprocessing complete. All 526 training features retained.")
message("Review QC flags and figures before any modeling; no samples removed.")
message("README: update the existing file AFTER reviewing real Day 2 results.")
# ==============================================================================
