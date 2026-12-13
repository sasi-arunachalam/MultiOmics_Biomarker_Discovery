# ==============================================================================
# Day 3: MOFA+ | Multi-Omics Biomarker Discovery | Sasi Arunachalam
# Run sections sequentially in RStudio. Discovery cohort only.
# ==============================================================================

# 01. Install packages and configure Python -----------------------------------

# Install packages if needed
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

if (!requireNamespace("MOFA2", quietly = TRUE))
  BiocManager::install("MOFA2", ask = FALSE, update = FALSE)

if (!requireNamespace("reticulate", quietly = TRUE))
  install.packages("reticulate")

# Configure Python and limit computational threads
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  RETICULATE_PYTHON = "managed"
)

# Load packages
library(MOFA2)
library(tidyverse)
library(reticulate)

# Configure MOFA+ Python backend
py_require("mofapy2", python_version = "3.11")

# Verify Python dependency
stopifnot(py_module_available("mofapy2"))
# Basilisk provides the Python backend on the first run_mofa() call.
# No manual Python or conda installation is needed for this approach.

# 02. Load Day 2 inputs -------------------------------------------------------
set.seed(2026)
setwd(path.expand("~/Projects/MultiOmics_Biomarker_Discovery"))
results_dir <- "results/03_MOFA_analysis"
figures_dir <- "figures/03_MOFA_analysis"
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

input <- readRDS("data/mofa_input.rds")
X <- input$X_train
metadata <- input$sample_metadata %>% select(sample, subtype)
subtype_colors <- readRDS("data/breast_TCGA_preprocessed.rds")$subtype_colors
metadata$subtype <- factor(metadata$subtype, levels = names(subtype_colors))

# Already features x samples: no additional scaling or transposing.
print(map(X, dim))
print(table(metadata$subtype))
stopifnot(length(X) == 3, all(map_int(X, ncol) == 150),
          sum(map_int(X, nrow)) == 526,
          !anyDuplicated(metadata$sample),
          all(map_lgl(X, ~ identical(colnames(.x), metadata$sample))))

# 03. Create and prepare the unsupervised model -------------------------------
# View-specific IDs prevent collisions across omics; preserve original names.
feature_map <- imap_dfr(X, ~ tibble(view = .y, feature = rownames(.x),
                                   model_feature = paste(.y, rownames(.x), sep = "::")))
X <- imap(X, ~ { rownames(.x) <- paste(.y, rownames(.x), sep = "::"); .x })
mofa <- create_mofa(X)  # One group; no subtype labels used for fitting.
data_opts <- get_default_data_options(mofa)
data_opts$scale_views <- FALSE

model_opts <- get_default_model_options(mofa)
model_opts$num_factors <- 10
model_opts$likelihoods <- input$likelihoods[names(X)]

train_opts <- get_default_training_options(mofa)
train_opts$seed <- 2026
train_opts$maxiter <- 1000
train_opts$convergence_mode <- "medium"

mofa <- prepare_mofa(mofa, data_options = data_opts,
                     model_options = model_opts,
                     training_options = train_opts)

# 04. Train model -------------------------------------------------------------

mofa <- run_mofa(
  mofa,
  outfile = file.path(results_dir, "mofa_model.hdf5"),
  use_basilisk = FALSE
)

saveRDS(mofa, file.path(results_dir, "mofa_model.rds"))

print(mofa)

# 05. Variance explained and shared vs view-specific factors ------------------
# MOFA reports R2 in percentage points (not fractions).
r2 <- get_variance_explained(mofa)
variance <- r2$r2_per_factor[[1]] %>%
  as.data.frame() %>% rownames_to_column("factor") %>%
  pivot_longer(-factor, names_to = "view", values_to = "r2_percent")
total_variance <- enframe(r2$r2_total[[1]], name = "view",
                          value = "r2_percent")
print(total_variance)

# Descriptive rule: active in a view if it explains at least 5% of variance.
# This is an interpretation threshold, not a significance test.
factor_summary <- variance %>%
  group_by(factor) %>%
  summarize(mean_r2 = mean(r2_percent),
            active_views = sum(r2_percent >= 5),
            strongest_view = view[which.max(r2_percent)],
            classification = case_when(
              active_views >= 2 ~ "Shared",
              active_views == 1 ~ "View-specific",
              TRUE ~ "Low variance"),
            .groups = "drop") %>%
  arrange(desc(mean_r2))
print(factor_summary, n = Inf)
total_variance <- total_variance %>%
  mutate(r2_percent = as.numeric(r2_percent))

print(total_variance)

write_csv(
  total_variance,
  file.path(results_dir, "total_variance_explained.csv")
)
write_csv(variance, file.path(results_dir, "variance_explained.csv"))
#write_csv(total_variance, file.path(results_dir, "total_variance_explained.csv"))
write_csv(factor_summary, file.path(results_dir, "factor_summary.csv"))

p1 <- plot_variance_explained(mofa, x = "view", y = "factor")
ggsave(file.path(figures_dir, "01_variance_explained.pdf"), p1, width = 7, height = 6)

# 06. Factor scores and subtype associations ---------------------------------
# Subtype labels are introduced only now, after unsupervised training.
scores <- get_factors(mofa, as.data.frame = TRUE) %>%
  as_tibble() %>% select(sample, factor, value) %>%
  rename(score = value) %>% left_join(metadata, by = "sample")
stopifnot(!anyNA(scores$subtype))
write_csv(scores, file.path(results_dir, "factor_scores.csv"))

# Exploratory associations in discovery patients; BH corrects across factors.
subtype_associations <- scores %>%
  group_by(factor) %>%
  summarize(p_value = kruskal.test(score ~ subtype)$p.value,
            .groups = "drop") %>%
  mutate(FDR = p.adjust(p_value, method = "BH")) %>%
  arrange(FDR)
print(subtype_associations, n = Inf)
write_csv(subtype_associations, file.path(results_dir, "subtype_associations.csv"))

p2 <- ggplot(scores, aes(subtype, score, fill = subtype)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.5) +
  facet_wrap(~factor, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = subtype_colors) +
  theme_bw() + theme(legend.position = "none") +
  labs(x = NULL, y = "Factor score", title = "MOFA+ factors by breast cancer subtype")
ggsave(file.path(figures_dir, "02_factors_by_subtype.pdf"), p2, width = 10, height = 9)

# Scatterplot of the two factors with highest mean R2 across views.
leading_factors <- head(factor_summary$factor, 2)
if (length(leading_factors) == 2) {
  score_wide <- scores %>% select(sample, subtype, factor, score) %>%
    pivot_wider(names_from = factor, values_from = score)
  p3 <- ggplot(score_wide, aes(x = .data[[leading_factors[1]]],
                               y = .data[[leading_factors[2]]], color = subtype)) +
    geom_point(size = 2.5, alpha = 0.8) +
    scale_color_manual(values = subtype_colors) + theme_bw() +
    labs(x = leading_factors[1], y = leading_factors[2], color = "Subtype")
  ggsave(file.path(figures_dir, "03_factor_scatter.pdf"), p3, width = 7, height = 5)
}
# Factor 1 versus Factor 6
p3b <- scores %>%
  filter(factor %in% c("Factor1", "Factor6")) %>%
  pivot_wider(names_from = factor, values_from = score) %>%
  ggplot(aes(Factor1, Factor6, color = subtype)) +
  geom_point(size = 2.5, alpha = 0.8) +
  scale_color_manual(values = subtype_colors) +
  theme_bw() +
  labs(color = "Subtype")

print(p3b)

ggsave(
  file.path(figures_dir, "04_factor1_factor6.pdf"),
  p3b, width = 7, height = 6
)
# 07. Feature weights: candidate biomarkers -----------------------------------
# Rank weights by magnitude, preserving signs and original feature identifiers.
weights <- get_weights(mofa, as.data.frame = TRUE) %>%
  as_tibble() %>% rename(model_feature = feature, weight = value) %>%
  left_join(feature_map, by = c("view", "model_feature")) %>%
  select(view, factor, feature, weight) %>%
  mutate(abs_weight = abs(weight))
stopifnot(!anyNA(weights$feature))
top_weights <- weights %>% group_by(factor, view) %>%
  slice_max(abs_weight, n = 10, with_ties = FALSE) %>% ungroup()
write_csv(weights, file.path(results_dir, "all_feature_weights.csv"))
write_csv(top_weights, file.path(results_dir, "top_feature_weights.csv"))

# Inspect the leading factor and the most subtype-associated factor.
key_factors <- c("Factor1", "Factor6")
print(top_weights %>% filter(factor %in% key_factors) %>%
        left_join(variance, by = c("factor", "view")), n = Inf)

# Visualize each key factor's top features across the three assays.
for (f in key_factors) {
  p4 <- top_weights %>% filter(factor == f) %>%
    ggplot(aes(weight, reorder(feature, weight), fill = weight > 0)) +
    geom_col() + facet_wrap(~view, scales = "free", ncol = 3) +
    scale_fill_manual(values = c("TRUE" = "#2978A0", "FALSE" = "#C66B4E")) +
    theme_bw() + theme(legend.position = "none") +
    labs(x = "Signed factor weight", y = NULL, title = paste(f, "top features"))
  ggsave(file.path(figures_dir, paste0("04_top_weights_", f, ".pdf")),
         p4, width = 11, height = 6)
}

# 08. Reproducibility ---------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(results_dir, "session_info.txt"))
# Interpret factor_summary, subtype_associations and top_feature_weights together.
# High weights identify candidate contributors, not validated biomarkers.
# Update README only after reviewing the actual model results.
message("Day 3 complete. Review the variance, subtype and weight results.")

