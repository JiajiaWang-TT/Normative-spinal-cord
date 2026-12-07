 # Charting upper cervical spinal cord normative modeling and its clinical applications

This repository contains R code for constructing age- and sex-specific normative references for upper cervical spinal cord MRI measures and quantifying individual deviations from those references. It also contains analyses of disease-related deviations, brain–spinal cord associations, diagnostic classification, clinical severity, and longitudinal progression.

The normative models use generalized additive models for location, scale and shape (GAMLSS). Individual scores describe where an observed measurement falls within the fitted reference distribution. The clinical analyses use those scores to examine whether spinal cord measures distinguish diagnostic groups or add information beyond established clinical and brain MRI measures.

## Repository structure

```text
.
├── Check-and-install-packages.R
├── R/
│   ├── 100.common-functions.r
│   ├── 100.common-variables.r
│   ├── 102.gamlss-recode.r
│   ├── 300.variables.r
│   ├── 301.functions.r
│   └── ZZZ_function.R
├── scritps/
│   ├── 01_Normative_model_fit.R
│   ├── 02_Apply_normative_model.R
│   ├── 03_Group_comparison.R
│   ├── 04_Brain_spinal_cord_correlation
│   ├── 05_Disease_classification
│   ├── 06_Extreme_analyses
│   ├── 07_Prognosis_analysis
│   ├── 08_ICV_sensitivity
│   └── 09_spinalcord_leision_sensitivity
└── README.md
```

The analysis directory is named `scritps/` in this checkout. Scripts 04–09 are R source files stored without a filename extension. The files in [`R/`](R/) provide shared model definitions, GAMLSS utilities, and scoring functions.

## Analysis workflow

| Step | Script | Analysis and outputs |
| --- | --- | --- |
| 01 | [Normative model fitting](scritps/01_Normative_model_fit.R) | Fits GAMLSS models to eligible healthy-control baseline scans. Generates normative centile curves, estimates the age at peak median measurement, and exports fitted RDS objects and 10-fold healthy-control validation results. |
| 02 | [Apply the normative models](scritps/02_Apply_normative_model.R) | Matches clinical and MRI records and uses the fitted models to calculate individual Z scores and centile scores. Exports per-measure and combined long and wide tables. `Quant_score` stores the centile on a 0–1 scale. For a site absent from training, the code uses a reference training site for prediction. |
| 03 | [Disease-group comparisons](scritps/03_Group_comparison.R) | Compares disease groups with healthy controls using 1:1 nearest-neighbor matching on a model containing age, sex, and site. Uses Monte Carlo permutation tests for mean differences and Wilcoxon rank-sum statistics, calculates effect sizes including Cohen's d, and adjusts p-values for FDR across the disease comparisons for each measure. |
| 04 | [Brain–spinal cord correlations](scritps/04_Brain_spinal_cord_correlation) | Correlates MUCCA Z scores with Z scores for brainstem, thalamus, postcentral gyrus, and precentral gyrus volumes within each diagnostic group. Applies Pearson correlation to age- and sex-adjusted residuals and reports FDR-adjusted p-values. |
| 05 | [Diagnostic classification](scritps/05_Disease_classification) | Compares a baseline model with age, sex, and global brain metrics, a spinal cord-only model, and a combined model. Uses elastic net and nested cross-validation. Reports out-of-fold ROC AUC, differences in AUC, and paired DeLong and bootstrap results for the combined versus baseline comparison. |
| 06 | [Extreme Z scores and clinical severity](scritps/06_Extreme_analyses) | Compares EDSS across extreme negative (Z < −1.96), within normative range (−1.96 ≤ Z ≤ 1.96), and extreme positive (Z > 1.96) groups for prespecified diagnosis–measure combinations. Adjusts the clinical outcome for age and sex and applies Holm correction to pairwise comparisons within each measure. |
| 07 | [Prognostic analysis](scritps/07_Prognosis_analysis) | Tests whether elastic-net-selected spinal cord metrics improve Cox models based on age, sex, and EDSS. Evaluates EDSS progression in NMOSD, MS, and MOGAD and conversion to SPMS in MS. Out-of-fold predictions support internal validation using repeated stratified three-fold cross-validation. Kaplan–Meier curves from models fitted to the full task cohort are reported as apparent results. |
| 08 | [ICV sensitivity analysis](scritps/08_ICV_sensitivity) | Refits the normative models with intracranial volume (ICV) as a fixed effect in the location and scale parameters. Evaluates reference trajectories at the mean healthy-control ICV and uses individual ICV values when scoring participants. |
| 09 | [Spinal cord lesion sensitivity analysis](scritps/09_spinalcord_leision_sensitivity) | Compares 12 spinal cord Z-score measures between participants with and without spinal cord lesions within MS, NMOSD, and MOGAD. Applies Benjamini–Hochberg correction separately within each diagnosis and exports statistical tables and violin plots. |

## Software and setup

Run scripts from the repository root in an R environment. The [package helper](Check-and-install-packages.R) installs a core set of dependencies. Some scripts load additional packages. For the analyses in this checkout, install the following additions as needed:

```r
source("Check-and-install-packages.R")

additional_packages <- c(
  "doParallel", "foreach", "iterators", "openxlsx", "patchwork",
  "tidyr", "glmnet", "pROC", "writexl", "scales", "survival",
  "extrafont", "rstatix", "gridExtra"
)
missing_packages <- setdiff(additional_packages, rownames(installed.packages()))
if (length(missing_packages)) install.packages(missing_packages)
```

### Configure paths before running

- **01 and 02:** Replace the example `E:/` paths with local paths. Set `datapath` to the absolute path of the repository's `R/` directory and align script 02's `model_dir` with script 01's `spinalcord/normative_models/` output. For Excel MRI input, select the appropriate worksheet in script 02.
- **Shared functions:** Scripts 01–03 and 08 reference `101.common-functions.r`. The current checkout contains `R/100.common-functions.r`. Update the corresponding `source()` calls, including any calls within the shared helpers, or provide a local copy under the expected filename. Preserve access to `102.gamlss-recode.r`, which is sourced by the common functions file. Script 03 changes into `data/` before loading its helpers, and script 08 points its helper paths at `scripts/`. Point these at the actual helper files under `R/` and resolve nested sources from that directory.
- **03:** Check the expected group-comparison input format before running. The script looks under `results/Normative_model_fit/spinalcord/` for `*_our_model.rds` files containing fields such as `i`, `Zscore`, `all_data`, and `all_data_original`. Scripts 01 and 02 write different filenames and object structures. Supply compatible group-comparison inputs or adapt the reader to the current score tables. The spinal cord branch also compares `i_zzz_feature` against a hard-coded backslash path. Use the same path construction on both sides of that check.

For scripts with repository-relative inputs, invoke the exact path shown in the tree. For example, once the corresponding workbook is in place:

```sh
Rscript scritps/05_Disease_classification
```

## Input data and outputs

### Normative model fitting and scoring

Scripts 01 and 02 read preprocessed clinical and MRI measurement tables. The default example filenames in the code are `Clinical_vars.csv` and `MR_measures.csv`. The scripts match records using `Freesufer_Path2` and `Freesufer_Path3`. The clinical table supplies `Age`, `Sex`, `Site_ZZZ`, `Diagnosis`, and inclusion, baseline, and image-quality fields. Script 01 also checks for `Data_baseline`. The MRI reader selects 15 measure columns by position (4–6, 8–10, 12–14, and 19–24). Keep the expected column order or set these indices to match your table.

### Clinical and sensitivity analyses

| Step | Input paths in the current scripts | Main results directory |
| --- | --- | --- |
| 03 | `results/Normative_model_fit/spinalcord/` containing compatible per-measure RDS files | `results/statistical_analysis_deviations_across_diseases/` |
| 04 | `data/brain_zscores.xlsx` and `data/spine_zscores.xlsx` | `results/brain_spine_correlation/` |
| 05 | `data/matched_result_all_three.xlsx` | `results/disease_classification/` |
| 06 | `data/all_data_used_for_analysis_20260709.xlsx` | `results/extreme_analyses/EDSS/` |
| 07 | `data/matched_result_all_three.xlsx` | `results/prognosis/` |
| 08 | `data/new_final_list1_with_ICV_special_match.xlsx` and `data/merged_spinal_data_260114.xlsx` | `results/icv_fixed/` |
| 09 | `data/all_data_with_spinal_lesion.xlsx` | `results/spinal_lesion_analysis/` |

The correlation script also uses `Freesufer_Path1` when joining its workbooks. Use numeric Z-score columns with the names expected by each script. For prognostic analyses, verify the follow-up time column and its unit, event indicators, and baseline EDSS. The ICV analysis requires an `ICV` column and the `spinalcord` MRI worksheet. The lesion analysis expects the field `spinalcord_leision` with `0` or `No lesion` and `1` or `With lesion`.

## Data and model availability

The current `main` branch contains analysis code and shared R functions. Reproducing model fitting and the clinical analyses requires access to compatible participant-level inputs. Applying the models in script 02 also requires the fitted RDS files from script 01 or compatible fitted models. Use the relevant data access procedures for the original multicenter MRI and clinical datasets.

## Citation

If you use this code, please cite *Charting upper cervical spinal cord normative modeling and its clinical applications*.

## License

MIT License

Copyright (c) 2025

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
