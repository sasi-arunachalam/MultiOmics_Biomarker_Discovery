# Multi-omics integration and biomarker discovery in breast cancer

**MOFA+ | DIABLO | R | TCGA**

Author: Sasi Arunachalam

## Project overview

This portfolio project integrates mRNA, miRNA and proteomics to characterize breast cancer subtype-associated molecular programs, prioritize candidate biomarkers and evaluate subtype classification using the `breast.TCGA` dataset distributed with mixOmics. MOFA+ provides unsupervised discovery; DIABLO provides supervised feature selection and prediction.

**Key result:** The locked DIABLO model correctly classified 68 of 70 held-out patients (97.14% accuracy; 97.46% balanced accuracy) using available mRNA and miRNA, without proteomics imputation or retraining.

## Dataset

| Molecular layer | Training features | Test features | DIABLO selected | Available selected at prediction |
|---|---:|---:|---:|---:|
| mRNA | 200 | 200 | 39 | 39 |
| miRNA | 184 | 184 | 15 | 15 |
| Proteomics | 142 | 0 | 15 | 0 |
| Total | 526 | 384 | 69 | 54 |

Training: 150 patients (45 Basal, 30 Her2, 75 LumA). Held-out: 70 patients (21 Basal, 14 Her2, 35 LumA). Data were supplied preprocessed by mixOmics; this is not a raw TCGA processing pipeline.

## Analysis workflow

| Day | Analysis | Main outcome |
|---|---|---|
| 1 | [QC and PCA](scripts/01_data_exploration.R) | Assessed distributions, sample alignment and single-omics structure |
| 2 | [Preprocessing](scripts/02_preprocessing.R) | Training-derived scaling, QC flags and stratified folds; retained all patients |
| 3 | [MOFA+](scripts/03_MOFA_analysis.R) | Ten latent factors from three standardized views, without subtype labels |
| 4 | [DIABLO](scripts/04_DIABLO_analysis.R) | Two components, tuned with five-fold CV and three repeats; 69 unique view-feature pairs |
| 5 | [Cross-method comparison](scripts/05_MOFA_DIABLO_comparison.R) | 37 shared feature–comparison entries |
| 6 | [Held-out evaluation](scripts/06_DIABLO_test_evaluation.R) | Locked model, two observed blocks, centroid distance and weighted voting |
| 7 | Documentation | Repository review and reproducibility guide |

## Biological findings

MOFA+ explained 47.30%, 51.41% and 41.76% of mRNA, miRNA and proteomic variance, respectively. Factor 1 captured a proliferation versus luminal differentiation axis (subtype association FDR 1.81e-26); Factor 6 captured a HER2-associated axis (FDR 5.99e-12).

DIABLO recovered similar programs through supervised integration. Shared features included ER-alpha, GATA3, CCNA2, ASPM and miR-17 for the luminal/proliferation axis, and HER2, HER2_pY1248, EGFR_pY1068 and HER3_pY1289 for the HER2-associated axis.

| Comparison | MOFA+ entries | DIABLO entries | Shared |
|---|---:|---:|---:|
| Factor 1 vs Component 1 | 30 | 40 | 26 |
| Factor 6 vs Component 2 | 30 | 30 | 11 |
| Total | 60 | 70 | 37 |

MOFA+ top ten features per factor and view were compared with DIABLO component-specific selections. All 37 shared entries had concordant loading signs in the fitted orientation. This is descriptive concordance within the same discovery cohort, not independent validation. MOFA+ discovers variation without labels; DIABLO selects correlated features that discriminate known subtypes. Neither method establishes causal regulation.

**69 vs 37 vs 54:** 69 unique view-feature pairs were selected by DIABLO (70 component selections); 37 are shared comparison-specific entries, not necessarily unique biomarkers; 54 are selected mRNA/miRNA features directly available for test prediction. The overlap was not used to refit the classifier.

## Held-out prediction

The original three-block DIABLO model was applied to the two available test blocks using training-derived scaling, centroid distance and weighted voting at component 2. No protein values were imputed, no additional features selected and no model retrained. Proteomics contributed to training but was absent at prediction; its incremental predictive value is unknown.

| Subtype | Correct | Sensitivity | Specificity |
|---|---:|---:|---:|
| Basal | 20/21 | 95.24% | 100% |
| Her2 | 14/14 | 100% | 96.43% |
| LumA | 34/35 | 97.14% | 100% |

Overall accuracy: **97.14%**; balanced accuracy: **97.46%**; balanced error rate: **2.54%**. All patients received a prediction. One Basal and one LumA patient were classified as Her2.

## Selected results

| Analysis | Figure (PDF) | Table (CSV) |
|---|---|---|
| Single-omics PCA | [PCA](figures/01_data_exploration/04_single_omics_PCA.pdf) | [Summary](results/01_data_exploration/PCA_summary.csv) |
| MOFA+ | [Variance](figures/03_MOFA_analysis/01_variance_explained.pdf), [Factors 1 and 6](figures/03_MOFA_analysis/04_factor1_factor6.pdf) | [Associations](results/03_MOFA_analysis/subtype_associations.csv) |
| DIABLO | [Subtype separation](figures/04_DIABLO_analysis/02_subtype_separation.pdf) | [Selected features](results/04_DIABLO_analysis/selected_features.csv) |
| Concordance | [Overlap](figures/05_MOFA_DIABLO_comparison/01_MOFA_DIABLO_biomarker_overlap.pdf) | [Overlap table](results/05_MOFA_DIABLO_comparison/biomarker_overlap.csv) |
| Prediction | [Performance](figures/06_DIABLO_test_evaluation/01_DIABLO_test_performance.pdf) | [Metrics](results/06_DIABLO_test_evaluation/diablo_test_performance.csv) |

## Limitations

- Small held-out cohort from the supplied dataset; no independent external validation.
- Upstream normalization and feature-filtering provenance are incomplete; upstream leakage cannot be excluded. Unnamed labels rely on original sample ordering.
- No matched two-omics benchmark, so proteomics' incremental predictive value cannot be quantified.
- Restricted tuning grid; no nested performance estimation, feature stability assessment or outlier sensitivity analysis. Day 2 folds were not reused in Day 4 tuning.
- Cross-method concordance is descriptive; no formal overlap significance or clinical biomarker validation. Subtype classification is not treatment response or survival prediction.

## Reproduce the project

See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for installation, exact recorded versions, execution order and local path requirements. [ANALYSIS_NOTES.md](ANALYSIS_NOTES.md) preserves the detailed day-by-day methods and results. Generated data and serialized models are excluded from the proposed public repository and can be regenerated from the package dataset. The archived scripts were inspected but not rerun during documentation review.

## Methods and data attribution

- Dataset and DIABLO: [mixOmics](https://bioconductor.org/packages/mixOmics/).
- MOFA+: [MOFA2](https://bioconductor.org/packages/MOFA2/).
- Data originate from TCGA breast cancer and are distributed as the processed `breast.TCGA` example in mixOmics. Consult package documentation for original data attribution and applicable reuse terms.
