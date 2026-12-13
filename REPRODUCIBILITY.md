# Reproducibility guide

## Recorded environment

R 4.4.2; macOS Sequoia 15.8.3 (Apple silicon). Direct R dependencies: mixOmics 6.30.0, MOFA2 1.16.0, tidyverse 2.0.0, patchwork 1.3.1, reticulate 1.43.0, BiocParallel 1.40.2, scales (see session files), BiocManager. Python 3.11.13 and mofapy2 0.7.5 were reported for the successful MOFA+ run. Full R session records are in results/01–04 subdirectories. These are recorded versions, not a tested lockfile.

## Installation

Use R 4.4.2 and a compatible Bioconductor 3.20 environment. MOFA2's recorded version may require a separate archived installation; check the installed versions against the recorded environment. Do not assume current package releases reproduce identical results.

```r
install.packages(c("BiocManager", "tidyverse", "patchwork", "reticulate", "scales"))
BiocManager::install(c("mixOmics", "MOFA2", "BiocParallel"))
```

Day 3 uses reticulate managed Python with `py_require("mofapy2", python_version = "3.11")` and `use_basilisk=FALSE`. The existing script does not pin mofapy2; to reproduce the recorded version, users may locally change the requirement to `mofapy2==0.7.5` before Python initializes. MOFA2 reported an older expected backend version (0.7.0), but the archived run completed. This compatibility has not been independently tested here.

## Run from the project root

The original scripts are unchanged. Days 2–6 use `~/Projects/MultiOmics_Biomarker_Discovery` explicitly. Clone to that path, or adjust the project directory lines locally. Day 1 uses the current working directory. Run each script in a fresh R session, especially Day 3, to avoid Python initialization and package masking issues.

```bash
cd ~/Projects/MultiOmics_Biomarker_Discovery
Rscript scripts/01_data_exploration.R
Rscript scripts/02_preprocessing.R
Rscript scripts/03_MOFA_analysis.R
Rscript scripts/04_DIABLO_analysis.R
Rscript scripts/05_MOFA_DIABLO_comparison.R
Rscript scripts/06_DIABLO_test_evaluation.R
```

Day 1 loads the package dataset and creates data/. Day 2 generates model inputs and separate held-out labels. Day 3 saves MOFA+ weights; Day 4 saves DIABLO loadings and the fitted model. Day 5 reads both sets of loadings; Day 6 reads the saved Day 4 model and Day 2 test inputs. No two-view benchmark is required. Rerunning scripts may overwrite archived results; use a separate clone for reproduction. Exact numerical reproduction is not guaranteed across versions/platforms. The commands were not executed in this documentation review.

## Public repository scope

Keep all six scripts, aggregate result CSVs, PDF figures and session logs. Exclude generated data, serialized models and sample-level tables (PCA scores, factor scores, QC flags and fold assignments) to minimize unnecessary redistribution. Day 2 duplicate PNGs and the extra Day 3 `04_top_weights_1.pdf` are omitted from the public copy; original files remain in the source archive. Review dataset reuse terms before publication. No license is assigned without the author's choice.
