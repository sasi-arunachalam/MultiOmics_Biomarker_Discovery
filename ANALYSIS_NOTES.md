# Multi-omics biomarker discovery --- breast cancer TCGA

## Objective

Explore and integrate mRNA, miRNA and proteomics for molecular subtype
classification using mixOmics breast.TCGA. MOFA+ discovery, DIABLO
supervised integration and cross-method biomarker comparison are complete.
Held-out predictive evaluation is complete: DIABLO correctly classified
68 of 70 patients (97.14% accuracy) using available mRNA and miRNA.
No biomarker has been independently validated.

## Day 1: Data exploration

### Dataset

150 training samples (200 mRNA, 184 miRNA, 142 protein features); 70
held-out samples (200 mRNA, 184 miRNA; protein unavailable).
Basal/Her2/LumA counts: training 45/30/75, testing 21/14/35. Both
cohorts have 30/20/50% subtype proportions. Labels are unnamed and their
original ordering is assumed. Clinical metadata contains sample ID,
subtype and cohort only.

### QC

All available matrices had no missing or infinite values, duplicate
sample or feature identifiers, missing feature IDs, zero or undefined
feature variance, or feature SD between zero and 1e-6. The latter
threshold is a numerical diagnostic, not a universal biological filter.
Matrix sample order and shared feature order matched; no train/test
sample ID overlap. Batch effects and outliers have not been formally
assessed.

### Molecular distributions

  Layer          Pooled median   Pooled SD   Median feature variance
  ------------ --------------- ----------- -------------------------
  mRNA                   5.172       1.780                     1.091
  miRNA                  7.737       3.372                     0.949
  Proteomics             0.000       0.643                     0.178

The supplied continuous values have different scales. Exact original
normalization is not established from distributions. No additional
transformation, imputation or filtering was applied to saved matrices.

### Independent PCA

Training-only PCA used prcomp(center=TRUE, scale.=TRUE). Subtype labels
were used for visualization, not fitting.

  Layer          PC1 (%)   PC2 (%)   First two (%)   First ten (%)
  ------------ --------- --------- --------------- ---------------
  mRNA             18.92     13.12           32.03           58.57
  miRNA            22.13      9.97           32.10           63.03
  Proteomics       15.33     13.07           28.40           60.28

mRNA showed the clearest visual Basal--LumA separation along PC1; miRNA
showed overlapping subtype distributions with a similar PC1 trend;
proteomics showed subtype-associated separation primarily along PC2.
Her2 overlapped other groups. These are qualitative observations, not
predictive performance estimates.

### Exploratory biological hypotheses

-   mRNA PC1: CCNA2 (+0.1224), E2F1 (+0.1101), ASPM (+0.1070), KDM4B
    (-0.1253), LRIG1 (-0.1221); consistent with proliferation and
    luminal differentiation.
-   mRNA PC2: APBB1IP, FLI1, NCF4 and CSF1R suggest possible
    immune/stromal variation.
-   miRNA PC1: hsa-mir-17 (+0.1291); PC2 includes miR-199 family and
    negative miR-200c loadings. Regulatory relationships remain
    untested.
-   Protein PC2: Chk2_pT68 (+0.1903), CDK1 (+0.1713), Chk1_pS345
    (+0.1705), ER-alpha (-0.1696), GATA3 (-0.1661); consistent with
    checkpoint/proliferation versus luminal programs.

Loading signs are arbitrary; large absolute loadings indicate
contributions to a component, not validated subtype biomarkers. No
pathway enrichment, direct cross-omics correlation, or differential
expression testing has been performed.

## Reproduce Day 1

From the project root in R, install mixOmics (via BiocManager if
needed), tidyverse and patchwork, then run:

``` r
library(mixOmics)
library(tidyverse)
library(patchwork)
source("scripts/01_data_exploration.R")
```

Expected outputs: data/breast_TCGA_multiomics.rds,
data/clinical_metadata.csv; results/01_data_exploration/ (QC,
dimensions, distributions, feature variance, PCA
scores/loadings/variance, PCA RDS, session_info.txt);
figures/01_data_exploration/ (01_subtype_distribution.pdf through
05_PCA_scree_plot.pdf). The script and saved R objects were not
independently executed or inspected for this README; results are based
on supplied outputs.

## Day 2: Multi-omics preprocessing

### Dataset integrity and preprocessing provenance

The Day 1 RDS was reloaded and sample and feature alignment verified.
All 150 discovery patients and 526 supplied features (200 mRNA,
184 miRNA, 142 protein) were retained. The 70 held-out patients have
384 observed features (mRNA and miRNA only). No train/test sample
overlap was detected; shared feature identities and ordering matched.
Unnamed subtype labels were assigned sample IDs using the original
mRNA row order, as in Day 1.

The mixOmics breast.TCGA documentation confirms upstream normalization,
preprocessing and filtering, but does not specify all assay-specific
transformations or the populations used to estimate those parameters.
No additional log transformation, count normalization, imputation or
PCA-based feature selection was performed. Upstream leakage cannot be
ruled out from the supplied dataset.

| Layer | Median feature mean | Median feature SD | Minimum SD | Maximum SD |
| --- | ---: | ---: | ---: | ---: |
| mRNA | 5.164 | 1.044 | 0.729 | 2.541 |
| miRNA | 7.804 | 0.974 | 0.525 | 2.419 |
| Proteomics | 0.026 | 0.422 | 0.183 | 2.284 |

No features met the strict approximate zero-mean, unit-SD or
near-constant thresholds (1e-6). Proteomics sample medians were
approximately zero (within floating-point precision), consistent with
prior sample-level median centering, not proof of the original
normalization method.

### Sample-level QC and candidate outliers

Within each training block, robust Z-scores of sample medians and IQRs
were calculated using median absolute deviation (MAD, scaled by
1.4826). Multivariate distance was computed from the first five
standardized PCA scores (each divided by its component SD), then
assessed with a robust Z-score. Distribution flags used absolute Z > 3.5;
PCA distance flags used Z > 3.5. The protein median diagnostic returned
NA because its MAD was numerically negligible.

| Layer | Distribution flags | PCA flags | Unique flagged patients |
| --- | ---: | ---: | ---: |
| mRNA | 0 | 1 | 1 |
| miRNA | 1 | 0 | 1 |
| Proteomics | 2 | 4 | 5 |
| Total | 3 | 5 | 7 |

Seven of 150 patients (4.67%) were flagged; none was flagged in more than
one omics layer.

| ID | Subtype | Layer | Diagnostic |
| --- | --- | --- | --- |
| A133 | LumA | mRNA | PCA distance Z = 4.28 |
| A14P | Her2 | miRNA | IQR Z = -3.55 |
| A0I2 | Basal | Proteomics | IQR Z = 4.43 |
| A131 | Basal | Proteomics | PCA distance Z = 4.38 |
| A0RX | Basal | Proteomics | IQR Z = 4.40; PCA distance Z = 3.69 |
| A1AU | LumA | Proteomics | PCA distance Z = 3.92 |
| A0BP | LumA | Proteomics | PCA distance Z = 4.03 |

No patients were removed. Flags are exploratory, not evidence of assay
failure. Batch, sequencing quality and other independent technical
metadata were unavailable for investigation. The flagged profiles may
reflect biological heterogeneity or assay-specific technical variation;
sensitivity analysis is planned.

### Feature and block scaling

Compared original values, mean-centered features, feature-wise
Z-scores, and equal-energy block scaling. Centering preserved feature
SD; Z-scoring gave training feature means approximately zero and SDs
equal to one. Equal-energy scaling divided each Z-scored block by
sqrt(p), where p is the feature count, giving summed sample variance
of one per block.

| Layer | Original median SD | Centered | Z-scored | Equal energy |
| --- | ---: | ---: | ---: | ---: |
| mRNA | 1.044 | 1.044 | 1 | 0.0707 |
| miRNA | 0.974 | 0.974 | 1 | 0.0737 |
| Proteomics | 0.422 | 0.422 | 1 | 0.0839 |

| Layer | Original variance share | Centered | Z-scored | Equal energy |
| --- | ---: | ---: | ---: | ---: |
| mRNA | 47.7% | 47.7% | 38.0% | 33.3% |
| miRNA | 41.7% | 41.7% | 35.0% | 33.3% |
| Proteomics | 10.6% | 10.6% | 27.0% | 33.3% |

Proteomics' share of summed variance increased after standardization.
These shares describe the input data, not model importance, biological
relevance or explained variance from a fitted model. Feature-level
Z-scoring is the initial approach; centered-only and equal-energy
scaling are optional sensitivity analyses.

### Leakage-safe cross-validation

Five stratified outer folds were generated with seed 2026. Each
assessment fold contains 30 patients: 9 Basal, 6 Her2, 15 LumA.
Each analysis subset contains 120 patients. Feature scaling parameters
were estimated separately from each analysis subset and applied unchanged
to its assessment subset. All 15 fold-block combinations retained all
features. Maximum absolute analysis feature mean was 1.75e-14 and
maximum absolute deviation from unit SD was 8.88e-16. Maximum absolute
assessment feature means ranged from 0.470 to 0.767, as expected.

The full-training standardized data must not be used as a fixed input
for predictive cross-validation. Future model-specific preprocessing,
feature selection, factor estimation and hyperparameter optimization
must occur within the appropriate analysis/inner folds. Nested tuning
and performance estimation have not yet been performed. The external
test cohort remains separate and must not be used for tuning.

### Model-specific input manifest

| Method | Training views/features | Test observed views/features | Matrix orientation | Scaling |
| --- | --- | --- | --- | --- |
| MOFA+ | 3 / 526 | 2 / 384 | Features x samples | Training Z-scores; scale_views=FALSE |
| DIABLO | 3 / 526 | 2 / 384 | Samples x features | Original normalized matrices; internal scale=TRUE |
| DIABLO two-view benchmark | 2 / 384 | 2 / 384 | Samples x features | Original normalized matrices; internal scale=TRUE |

MOFA+ discovery is fitted on training data only, with Gaussian
likelihoods and one group; subtype is metadata for interpretation.
Projection of held-out patients into the fitted factor space requires
a validated missing-view projection approach and has not been performed.
For DIABLO, compare three-view training with supported missing-block
prediction against a two-view matched-platform model. Evaluate the
deployment-like missing-proteomics setting during cross-validation as
well. Protein measurements are absent, not zero.

### Reproduce Day 2

Run from the project root after Day 1:

```r
library(tidyverse)
source("scripts/02_preprocessing.R")
```

Verified output file listings from the completed RStudio run:

- data/breast_TCGA_preprocessed.rds (preprocessing bundle)
- data/day2_scaling_parameters.rds (training feature means/SDs)
- data/day2_heldout_labels.rds (test outcomes, separately stored)
- data/mofa_input.rds (MOFA+ inputs)
- data/diablo_input.rds (DIABLO inputs and folds)
- results/02_preprocessing/: 14 CSVs covering preprocessing provenance,
  feature statistics, QC/outlier flags, scaling parameters, block
  variance, cohort scaling audits, CV assignments, model inputs and
  omics availability; session_info.txt.
- figures/02_preprocessing/: five plots in PDF and 300 DPI PNG:
  01_sample_distributions, 02_pca_outlier_diagnostics,
  03_feature_centering_scaling, 04_block_scaling_comparison,
  05_omics_availability.

Results are based on reported RStudio outputs and reviewed figures;
saved RDS contents were not independently reloaded here. No integrated model had been fitted at the end of Day 2.

## Day 3: Unsupervised multi-omics integration with MOFA+

### Model and setup

MOFA+ was fitted on all 150 discovery patients and 526 standardized
features, using three Gaussian views, one sample group, 10 initial
factors, scale_views=FALSE, seed 2026, a maximum of 1,000 iterations,
and medium convergence mode. Subtype labels were not used during
training. All 10 factors were retained; the 70 held-out patients were
not included.

The working environment used MOFA2 1.16.0, reticulate 1.43.0, Python
3.11.13 and mofapy2 0.7.5. Basilisk initially failed; the successful
run used reticulate's managed environment with use_basilisk=FALSE
and single-thread settings. MOFA2 warned of its older expected
mofapy2 version (0.7.0); training and downstream extraction completed.
Factors 2 and 4 were flagged for correlation with the number of expressed
features. This warrants caution, not automatic removal, especially
because the inputs are standardized continuous measurements.

### Variance explained

| View | Total variance explained |
| --- | ---: |
| mRNA | 47.30% |
| miRNA | 51.41% |
| Proteomics | 41.76% |

| Factor | mRNA (%) | miRNA (%) | Proteomics (%) | Classification |
| --- | ---: | ---: | ---: | --- |
| 1 | 17.95 | 14.50 | 10.16 | Shared (3 views) |
| 2 | 12.57 | 6.04 | 1.96 | Shared (2 views) |
| 3 | 0.20 | 0.75 | 14.81 | Proteomics-specific |
| 4 | 0.19 | 14.65 | 0.02 | miRNA-specific |
| 5 | 5.47 | 3.32 | 1.62 | Predominantly mRNA |
| 6 | 3.51 | 3.33 | 2.57 | Low variance |
| 7 | 0.03 | 0.00 | 8.99 | Proteomics-specific |
| 8 | 0.02 | 8.07 | 0.02 | miRNA-specific |
| 9 | 4.59 | 1.60 | 1.85 | Low variance |
| 10 | 2.88 | 2.99 | 0.61 | Low variance |

The 5% per-view threshold is an exploratory classification convention,
not a MOFA+ requirement. A low-variance factor can still be biologically
informative.

### Associations with breast cancer subtypes

Kruskal-Wallis tests followed by Benjamini-Hochberg correction across
10 factors identified five subtype-associated factors (FDR < 0.05).

| Factor | FDR |
| --- | ---: |
| 1 | 1.81e-26 |
| 6 | 5.99e-12 |
| 4 | 0.00235 |
| 5 | 0.00235 |
| 9 | 0.00390 |

Factor 1 separated Basal (median 1.36), Her2 (0.23) and LumA (-0.88).
Factor 6 showed higher scores in Her2 (1.23) than Basal (-0.48)
or LumA (-0.32). The Factor 1 versus Factor 6 scatter plot shows
three partially overlapping subtype-associated groups. Factor 2
was not significantly associated with subtype (FDR 0.927), despite
explaining more mean variance than Factor 6. These are exploratory
associations in the discovery cohort, not classification performance.

### Biological interpretation and candidate molecular features

- Factor 1: shared proliferation versus hormone receptor-associated
  differentiation. Positive contributors include CCNA2, ASPM, Cyclin B1,
  Cyclin E1, CDK1, miR-17, miR-20a and miR-106b. Negative contributors
  include ER-alpha, GATA3, PR, KDM4B and LRIG1. The direction aligns with
  higher Basal and lower LumA factor scores.
- Factor 6: a Her2-associated pattern, supported by positive weights
  for HER2_pY1248 (0.399), HER2 (0.372), EGFR_pY1068 (0.304),
  HER3_pY1289 (0.270) and S6_pS240_S244 (0.236). It explains relatively
  modest variance across the three views yet has a strong subtype
  association.

Factor scores describe patients; signed feature weights describe
molecular contributions. Signs can be reversed jointly without changing
the fitted model. High absolute weights are candidate contributors, not
statistical tests of differential expression or validated biomarkers.
Neither causal miRNA-target regulation nor pathway enrichment was
established. Factors 1 and 6 were selected for interpretation after
reviewing discovery-cohort associations.

### Reproduce Day 3

Use the locally corrected script from the project root after Day 2.
Run in a fresh R session; configure reticulate before initializing Python.
The working script uses py_require("mofapy2", python_version="3.11"),
RETICULATE_PYTHON="managed" and use_basilisk=FALSE.

```r
source("scripts/03_MOFA_analysis.R")
```

Key outputs:

- results/03_MOFA_analysis/: mofa_model.hdf5, mofa_model.rds,
  variance_explained.csv, total_variance_explained.csv,
  factor_summary.csv, factor_scores.csv, subtype_associations.csv,
  all_feature_weights.csv, session_info.txt.
- figures/03_MOFA_analysis/: 01_variance_explained.pdf,
  02_factors_by_subtype.pdf, 03_factor_scatter.pdf,
  04_factor1_factor6.pdf, 04_top_weights_Factor1.pdf,
  04_top_weights_Factor6.pdf.

These results reflect the reported completed RStudio run and supplied
CSV/figure outputs; the model was not independently retrained here.

## Next steps after Day 3 (historical plan)

Fit DIABLO as a supervised complement to MOFA+, tune within training
folds, compare single-omics and integrated models using stratified
cross-validation and balanced error rate, and evaluate the locked model
on the held-out cohort with missing proteomics. Compare a two-view
benchmark and a supported missing-block prediction strategy. Assess
stability and sensitivity to QC flags. Do not tune on held-out samples.
Subtype classification is not treatment response or survival prediction;
external clinical validation is not established.


## Day 4: Supervised multi-omics integration with DIABLO

### Model and tuning

DIABLO (mixOmics 6.30.0) was fitted on the 150 discovery patients using
all three original normalized matrices and internal feature scaling
(scale=TRUE). The 70 held-out patients were not used. The inter-block
design matrix had off-diagonal values of 0.1 and diagonal values of zero;
mixOmics automatically connected each block to the subtype outcome.

An initial model with three components was evaluated using five-fold
cross-validation with three repeats (seed 123). All four prediction
aggregation methods recommended two components under both overall error
rate and balanced error rate (BER). Feature counts were subsequently
tuned using centroid distance, BER and candidate keepX values of 5, 10
and 20 per block. Tuning used BiocParallel::SerialParam(). These were
model-specific CV runs, not the fixed outer folds generated on Day 2.

| View | Input features | Component 1 | Component 2 | Unique selected features |
| --- | ---: | ---: | ---: | ---: |
| mRNA | 200 | 20 | 20 | 39 |
| miRNA | 184 | 10 | 5 | 15 |
| Proteomics | 142 | 10 | 5 | 15 |
| Total | 526 | 40 | 30 | 69 |

The final sparse model retained 70 feature-component selections,
representing 69 unique view-feature pairs (STC2 was selected in both
components). This is an 86.9% reduction relative to the supplied feature
set. mRNA reached the upper tuning-grid boundary in both components.

### Subtype separation and cross-omics agreement

Component 1 primarily separated Basal (positive scores) from LumA
(negative scores), with Her2 generally intermediate. Component 2 showed
higher Her2 scores, particularly in mRNA and proteomics. miRNA showed
more visual overlap. These are qualitative training-cohort observations,
not independent classification performance estimates.

| Component 1 view pair | Score correlation |
| --- | ---: |
| mRNA–proteomics | 0.92 |
| mRNA–miRNA | 0.85 |
| miRNA–proteomics | 0.76 |

The correlations describe agreement between patient-level component
scores, not individual molecular interactions or classification accuracy.
Shared subtype differences may contribute to these correlations.

### Biological interpretation and candidate molecular features

Nonzero loadings were extracted from the final model and joined to mean
abundance by subtype on the original input data scale. Representative
features are shown below.

| Component | View | Feature | Loading | Basal | Her2 | LumA |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| 1 | Proteomics | ER-alpha | -0.563 | -3.10 | -2.17 | 1.02 |
| 1 | Proteomics | GATA3 | -0.514 | -1.47 | -0.561 | 0.658 |
| 1 | Proteomics | Cyclin_B1 | 0.290 | 0.803 | 0.326 | -0.746 |
| 1 | mRNA | CCNA2 | 0.316 | 5.74 | 4.97 | 3.72 |
| 1 | mRNA | KDM4B | -0.387 | 5.39 | 5.97 | 7.41 |
| 1 | miRNA | hsa-mir-17 | 0.545 | 10.7 | 8.91 | 8.26 |
| 2 | Proteomics | HER2 | 0.689 | -0.432 | 1.80 | -0.0112 |
| 2 | Proteomics | HER2_pY1248 | 0.642 | -0.102 | 1.49 | -0.0132 |
| 2 | Proteomics | EGFR_pY1068 | 0.322 | 0.238 | 1.46 | 0.0758 |
| 2 | mRNA | TP53INP2 | 0.563 | 5.33 | 6.65 | 5.55 |
| 2 | mRNA | CDK18 | -0.511 | 4.87 | 2.70 | 3.85 |
| 2 | miRNA | hsa-mir-30a | -0.922 | 15.3 | 14.2 | 16.1 |

- Component 1: proliferation versus hormone receptor-associated luminal
  differentiation. Basal-associated features include CCNA2, ASPM, E2F1,
  Cyclin_B1, Cyclin_E1, CDK1 and miR-17/20a/106a/106b. LumA-associated
  features include ER-alpha, GATA3, PR, KDM4B and LRIG1.
- Component 2: Her2-associated molecular signaling, supported by HER2,
  HER2_pY1248, EGFR_pY1068 and HER3_pY1289, alongside complementary
  transcript and miRNA patterns. Receptor phosphorylation abundance is
  consistent with ERBB signaling but does not establish downstream
  pathway activation or direct regulatory relationships.

### Preliminary concordance with MOFA+

MOFA+ Factor 1 and DIABLO Component 1 recover similar proliferation and
luminal differentiation patterns, including ER-alpha, GATA3, CCNA2,
Cyclin_B1, KDM4B and miR-17. MOFA+ Factor 6 and DIABLO Component 2 share
HER2 and receptor phosphorylation markers. Systematic overlap analysis
was subsequently completed on Day 5. This is cross-method concordance within the same
cohort, not independent validation.

### Reproduce Day 4

Run the locally corrected script from the project root after Day 2:

```r
library(mixOmics)
library(tidyverse)
source("scripts/04_DIABLO_analysis.R")
```

The corrected script uses BPPARAM=BiocParallel::SerialParam() for
feature tuning, extracts the component count using the Overall.BER row
and centroids.dist column, and uses dplyr::select() to avoid MASS masking.

Key outputs:

- results/04_DIABLO_analysis/: design_matrix.csv, selected_keepX.csv,
  selected_features.csv, biomarker_summary.csv, diablo_final.rds,
  diablo_tuning.rds, sessionInfo.txt.
- figures/04_DIABLO_analysis/: 01_component_tuning.pdf,
  02_subtype_separation.pdf, 03_omics_agreement.pdf,
  04_selected_features.pdf.

Results reflect the reported completed RStudio run and supplied outputs;
the model was not independently retrained here.

### Limitations and next steps after Day 4

The tuning grid was restricted and nested performance estimation has not
been completed. Training separation and cross-omics correlations do not
establish generalization. Selected features are candidate biomarkers,
not validated biomarkers or differential expression results. No causal
miRNA-target relationships or formal pathway enrichment were established.

MOFA+/DIABLO feature overlap was subsequently quantified on Day 5.
Held-out predictive performance was subsequently assessed on Day 6
using the locked model and supported missing-block prediction. Feature
stability and a matched two-view benchmark remain unassessed.
Proteomics is unavailable in the held-out cohort; do not substitute zeros
or tune on held-out outcomes.


## Day 5: Systematic comparison of MOFA+ and DIABLO biomarkers

### Comparison strategy

The Day 3 MOFA+ feature weights and Day 4 DIABLO nonzero loadings were
compared using the 150 discovery patients' fitted models. Factor 1 was
paired with Component 1 and Factor 6 with Component 2, based on their
previously observed subtype-associated biological patterns. The top 10
MOFA+ features by absolute weight were retained per factor and view.
DIABLO retained its optimized component-specific selections. Features
were matched by comparison, omics layer and molecular identifier.
No model was retrained and no held-out samples were used.

### Molecular feature overlap

| Comparison | View | MOFA+ | DIABLO | Shared | MOFA+ recovery | DIABLO recovery | Jaccard index |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Factor 1 vs Component 1 | Proteomics | 10 | 10 | 10 | 100.0% | 100.0% | 1.000 |
| Factor 1 vs Component 1 | mRNA | 10 | 20 | 10 | 100.0% | 50.0% | 0.500 |
| Factor 1 vs Component 1 | miRNA | 10 | 10 | 6 | 60.0% | 60.0% | 0.429 |
| Factor 6 vs Component 2 | Proteomics | 10 | 5 | 5 | 50.0% | 100.0% | 0.500 |
| Factor 6 vs Component 2 | mRNA | 10 | 20 | 5 | 50.0% | 25.0% | 0.200 |
| Factor 6 vs Component 2 | miRNA | 10 | 5 | 1 | 10.0% | 20.0% | 0.071 |

| Comparison | MOFA+ entries | DIABLO entries | Shared | MOFA+ only | DIABLO only | MOFA+ recovery | Jaccard index |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Factor 1 vs Component 1 | 30 | 40 | 26 | 4 | 14 | 86.7% | 0.591 |
| Factor 6 vs Component 2 | 30 | 30 | 11 | 19 | 19 | 36.7% | 0.224 |
| Total | 60 | 70 | 37 | 23 | 33 | 61.7% | 0.398 |

Recovery is the shared count divided by the corresponding method's
selected count. Jaccard similarity is the intersection divided by the
union. Counts are comparison-specific feature entries. Factor 1 and
Component 1 shared all ten top MOFA+ mRNA and protein features and six
miRNAs. Factor 6 and Component 2 shared five mRNAs, one miRNA and five
protein features. Across both comparisons, all 15 DIABLO proteomic
selections were recovered among the corresponding MOFA+ top features.
Proteomics had the highest pooled Jaccard similarity (0.750), followed
by mRNA (0.333) and miRNA (0.250).

### Loading direction agreement

One global sign multiplier per factor-component pair was chosen to
maximize sign agreement among shared features across all views. Both
multipliers were +1: no reversal was required. All 26 shared entries
in the first comparison and all 11 in the second had concordant original
loading signs. No discordant or undetermined entries were observed.
The sign alignment is descriptive and agreement is not an independent
validation statistic. Weight and loading magnitudes are not directly
comparable across methods.

### Biological interpretation and candidate biomarkers

Representative shared features (rounded weights and loadings):

| Comparison | View | Feature | MOFA+ weight | DIABLO loading |
| --- | --- | --- | ---: | ---: |
| Factor 1 vs Component 1 | Proteomics | ER-alpha | -0.790 | -0.563 |
| Factor 1 vs Component 1 | Proteomics | GATA3 | -0.778 | -0.514 |
| Factor 1 vs Component 1 | Proteomics | Cyclin_B1 | 0.729 | 0.290 |
| Factor 1 vs Component 1 | Proteomics | Cyclin_E1 | 0.715 | 0.225 |
| Factor 1 vs Component 1 | Proteomics | AR | -0.671 | -0.275 |
| Factor 1 vs Component 1 | Proteomics | PR | -0.634 | -0.189 |
| Factor 1 vs Component 1 | Proteomics | CDK1 | 0.575 | 0.073 |
| Factor 1 vs Component 1 | mRNA | CCNA2 | 0.789 | 0.316 |
| Factor 1 vs Component 1 | mRNA | KDM4B | -0.744 | -0.387 |
| Factor 1 vs Component 1 | mRNA | LRIG1 | -0.728 | -0.310 |
| Factor 1 vs Component 1 | mRNA | ASPM | 0.722 | 0.191 |
| Factor 1 vs Component 1 | miRNA | hsa-mir-17 | 0.709 | 0.545 |
| Factor 1 vs Component 1 | miRNA | hsa-mir-20a | 0.663 | 0.232 |
| Factor 1 vs Component 1 | miRNA | hsa-mir-106b | 0.622 | 0.266 |
| Factor 1 vs Component 1 | miRNA | hsa-mir-106a | 0.609 | 0.228 |
| Factor 6 vs Component 2 | Proteomics | HER2_pY1248 | 0.399 | 0.642 |
| Factor 6 vs Component 2 | Proteomics | HER2 | 0.372 | 0.689 |
| Factor 6 vs Component 2 | Proteomics | EGFR_pY1068 | 0.304 | 0.322 |
| Factor 6 vs Component 2 | Proteomics | HER3_pY1289 | 0.270 | 0.033 |
| Factor 6 vs Component 2 | mRNA | TP53INP2 | 0.375 | 0.563 |
| Factor 6 vs Component 2 | mRNA | CDK18 | -0.358 | -0.511 |
| Factor 6 vs Component 2 | miRNA | hsa-mir-192 | 0.406 | 0.070 |

- Factor 1 / Component 1: a shared luminal differentiation versus
  proliferation axis. ER-alpha, GATA3, PR, AR, KDM4B and LRIG1 have
  negative loadings, whereas CCNA2, ASPM, Cyclin_B1, Cyclin_E1, CDK1
  and miR-17/20a/106a/106b have positive loadings. This is consistent
  with the Basal–LumA separation observed on Days 3 and 4.
- Factor 6 / Component 2: a Her2-associated axis supported by HER2
  abundance and HER2_pY1248, EGFR_pY1068 and HER3_pY1289 phosphorylation
  measurements. Additional shared features include c-Kit, TP53INP2,
  PLEKHA4, CDK18, NDRG2, PLCD3 and hsa-mir-192. These are candidate
  contributors, not established HER2-specific biomarkers.

The findings support coherent subtype-associated molecular programs
across transcriptomic, miRNA and proteomic layers. Lower overlap for
Factor 6 may reflect differing model objectives and selection budgets;
Component 2 was restricted to five miRNA and five proteomic features.

### Limitations

Both methods used the same discovery cohort. Cross-method agreement
is not independent biomarker validation. The top-10 cutoff and the
factor-component pairings were chosen for this descriptive comparison.
Overlap significance, feature stability and direct sample-level
factor-component correlations were not assessed. Loading directions
are not differential expression tests. Direct miRNA-target regulation,
downstream pathway activation and clinical utility were not established.

### Reproduce Day 5

Run from the project root after Days 3 and 4:

```r
library(tidyverse)
source("scripts/05_MOFA_DIABLO_comparison.R")
```

Inputs:

- results/03_MOFA_analysis/all_feature_weights.csv
- results/04_DIABLO_analysis/selected_features.csv

Outputs:

- [biomarker_overlap.csv](results/05_MOFA_DIABLO_comparison/biomarker_overlap.csv): feature identities, ranks, original and aligned loadings, selection status and overlap statistics.
- [01_MOFA_DIABLO_biomarker_overlap.pdf](figures/05_MOFA_DIABLO_comparison/01_MOFA_DIABLO_biomarker_overlap.pdf): two-panel stacked bar chart of shared and method-specific features.

Results were checked against the supplied Day 5 CSV and PDF; the R
script was not independently rerun.

## Day 6: DIABLO held-out test-set evaluation

### Prediction strategy and missing proteomics

The original Day 4 DIABLO model (diablo_final.rds), trained on 150
patients with three molecular blocks and two optimized components, was
applied to 70 held-out patients. The Day 2 test inputs contained 200
mRNA and 184 miRNA features; proteomics was unavailable. Shared feature
identities and ordering were checked against the trained model. Internal
model scaling (scale=TRUE) uses training-derived centering and scaling
parameters during prediction. No test-set tuning, additional feature
selection, proteomics imputation or model retraining was performed.

The supported mixOmics missing-block prediction workflow returned an
expected warning that only mRNA and miRNA were used. Final subtype
predictions were obtained using centroid distance and weighted voting
at the second component (the two-component solution).

```r
# X_test contains the available mRNA and miRNA blocks.
diablo_prediction <- stats::predict(
  diablo_final, newdata = X_test, dist = "centroids.dist"
)
predicted_class <- diablo_prediction$WeightedVote[["centroids.dist"]][, 2]
```

### Molecular features used in prediction

| View | Original training features | Unique selected features | Selected features available for prediction |
| --- | ---: | ---: | ---: |
| mRNA | 200 | 39 | 39 |
| miRNA | 184 | 15 | 15 |
| Proteomics | 142 | 15 | 0 |
| Total | 526 | 69 | 54 |

Counts were confirmed from nonzero loadings across both components of
the saved model. The 54 available selected features contributed directly
to prediction; the 15 protein features contributed to model training
but were not measured in the test cohort. The 37 shared feature–comparison
entries identified on Day 5 were used for biological interpretation and
candidate biomarker prioritization, not as a separate predictive signature.

### Held-out predictive performance

True subtype labels were compared with predictions after prediction.
All 70 patients received a classification.

| Metric | Result |
| --- | ---: |
| Test samples | 70 |
| Correct predictions | 68 |
| Incorrect predictions | 2 |
| Unclassified | 0 |
| Overall accuracy | 97.14% |
| Balanced error rate (BER) | 2.54% |
| Balanced accuracy | 97.46% |

BER is the mean of the three subtype-specific error rates; balanced
accuracy is one minus BER. These metrics give equal weight to each
subtype despite unequal group sizes.

### Confusion matrix

Rows represent observed subtypes and columns represent predicted subtypes.

| Observed / Predicted | Basal | Her2 | LumA | Total |
| --- | ---: | ---: | ---: | ---: |
| Basal | 20 | 1 | 0 | 21 |
| Her2 | 0 | 14 | 0 | 14 |
| LumA | 0 | 1 | 34 | 35 |
| Total | 20 | 16 | 34 | 70 |

### Subtype-specific performance

| Subtype | TP | FN | FP | TN | Sensitivity | Specificity |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Basal | 20 | 1 | 0 | 49 | 95.24% | 100.00% |
| Her2 | 14 | 0 | 2 | 54 | 100.00% | 96.43% |
| LumA | 34 | 1 | 0 | 35 | 97.14% | 100.00% |

### Interpretation

The trained DIABLO model showed strong held-out subtype classification
performance using only the available transcriptomic and miRNA blocks.
All Her2 patients were correctly classified; one Basal and one LumA
patient were incorrectly classified as Her2. The low BER indicates
strong performance across all three subtypes rather than only the
largest group. The molecular basis of the two errors was not assessed.

### Limitations

No saved two-omics benchmark was found in results/04_DIABLO_analysis/;
the comparison was skipped without retraining. Therefore, the incremental
predictive value of including proteomics during training is unknown.
The small held-out cohort is a test split of the supplied dataset, not
an independent external validation cohort. Upstream preprocessing and
feature-filtering provenance remain uncertain. Feature stability and
nested validation were not assessed. These results do not establish
clinical utility, treatment response prediction or clinical biomarker
validation.

### Reproduce Day 6

Run the locally corrected script from the project root after Days 2 and 4:

```r
library(mixOmics)
library(tidyverse)
source("scripts/06_DIABLO_test_evaluation.R")
```

Inputs include data/diablo_input.rds, data/day2_heldout_labels.rds and
results/04_DIABLO_analysis/diablo_final.rds. The script uses stats::predict()
and explicit purrr namespaces where needed to avoid package masking.
Outputs comprise one summary PDF and one CSV results table. Confirmed outputs: `results/06_DIABLO_test_evaluation/diablo_test_performance.csv` and `figures/06_DIABLO_test_evaluation/01_DIABLO_test_performance.pdf`.
Results are based on the reported RStudio execution and confirmed loading
counts; the script and saved objects were not independently rerun here.

## Day 7: Final documentation and repository preparation

All six scripts and saved outputs were inventoried. Selected-feature counts, cross-method overlap and held-out metrics were checked against the archived CSVs. No models were rerun. The main README summarizes the completed workflow; this document retains the detailed analysis history. Earlier proposed sensitivity analyses, nested validation and two-view benchmarking were not performed. See [reproducibility guide](REPRODUCIBILITY.md) for environment and path requirements.
