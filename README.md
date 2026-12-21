# Predict a PhecodeX phenotype from methylation

For chronological age prediction, see the [cross-ancestry clock workflow](ANCESTRY_METHYLATION_CLOCK.md). It fits a clock in each ancestry and evaluates every clock on the same held-out samples in each target ancestry.

This [WDL 1.0 workflow](workflows/PhecodeXMethylationCV.wdl) runs on Terra with managed Cromwell. It compares age-and-sex logistic regression with a logistic elastic net that uses age, sex, and MethBat methylation segments. Both models use the same samples and scoring folds.

## Prepare the three input files

| Input | Format |
|---|---|
| `methylation_bed` | Headered, tab-delimited MethBat `.profile.bed` or `.profile.bed.gz`. Use `#chr`, `start`, `end`, and `phenotype_id` before the sample columns. Each sample column contains beta values from 0 to 1. Use `NA`, `.`, or a blank for a missing value. |
| `covariates` | CSV or TSV with one row per sample. The defaults are `sample_id`, `age_at_cdr` in years, and `sex_at_birth`. |
| `phenotypes` | Wide CSV or TSV with one row per person. The default ID column is `person_id`. Use the exact PhecodeX in a column header, for example `EM_202.2` for T2D. |

Use the same text IDs in all three files. Preserve leading zeros. Use a fixed BED region panel and supply beta values before cohort-wide imputation, scaling, or residualization. If you derive the region panel from the full cohort, the estimates apply to that fixed panel. The workflow uses the phenotype as supplied. To predict new-onset disease, construct the labels and age using the relevant sampling and diagnosis dates before running it.

## Set the phenotype encoding

- **`binary` (default)** uses `1` for a case, `0` for a control, and missing for an excluded sample.
- **`sparse`** uses `1` for a case and `0` or missing for a sample with no recorded target code. Select this setting for a `1`/blank table when a blank means that the selected code was unrecorded.
- The workflow excludes samples with no phenotype row, no covariate row, missing age or sex, or a missing group ID when `group_column` is set. It reports the reason counts.
- For phenotype-specific control exclusions, pass `control_exclusion_phecodes`, an array of other PhecodeX column names. A `1` in any listed column excludes a prospective control. A recorded target case takes precedence. Supply explicit `binary` labels if the source excludes people with conflicting case codes.

The workflow reads the exact target column. If you need a parent phecode to include its children, create the table with the official unrolled mapping. [PhecodeX vocabulary](https://github.com/PheWAS/PhecodeXVocabulary)

## Run on Terra

1. Import [the WDL](workflows/PhecodeXMethylationCV.wdl) through your Terra methods repository or Dockstore entry. The repository includes a Dockstore descriptor.
2. Use [the example inputs](examples/terra.inputs.json) to set your three file paths, PhecodeX, and phenotype encoding. The example uses `sparse` for a `1`/blank T2D table.
3. Set `docker_image` to an immutable image reference that the Terra workspace can pull. The [container action](.github/workflows/container.yml) publishes a tested image to the organization's GHCR package and reports its digest. For private images, use a Terra-accessible registry such as Google Artifact Registry with the necessary workspace permissions. [Terra container registry guide](https://support.terra.bio/hc/en-us/articles/360035638032-Publish-a-Docker-container-image-to-Google-Artifact-Registry-GAR)

| Optional input | Default | Effect |
|---|---|---|
| `covariate_id_column`, `phenotype_id_column` | `sample_id`, `person_id` | ID columns in the covariate and phenotype files. |
| `age_column`, `sex_column` | `age_at_cdr`, `sex_at_birth` | Baseline covariate columns. |
| `group_column` | unset | Column in the covariates for donor or another group that must stay in one fold. The group must have a consistent outcome. Without this input, each sample ID is a separate group. |
| `folds`, `seed` | `5`, `123` | Number of case-stratified scoring folds and random seed. Use at least three folds and at least one case and one control group per fold. Each fitting split needs at least two samples per class. |
| `max_segments` | `50000` | Maximum number of variable segments per fit. |
| `report_age_bands` | `false` | Set to `true` to report metrics by age band in addition to the overall results. |
| `bed_metadata_columns` | `4` | Number of BED columns before the sample IDs. Keep chromosome, start, and end first. |
| `cpu`, `memory_gib`, `disk_gb` | `1`, `48`, `100` | VM resources. The R reader can use the requested CPUs. The fits run in sequence. Increase memory and disk for large BED files. `max_segments` limits each fit. The reader loads the eligible samples for all BED segments. |

## Cross-validation and results

1. The workflow assigns all eligible groups to case-stratified outer folds. Each fold scores its samples once.
2. For each outer fold, the next fold in order selects `lambda` by Brier score. The first fold serves as the tuning fold when the last fold is scored.
3. The workflow fits both models again on all samples outside the outer scoring fold. The combined model applies a penalty only to the methylation coefficients and fixes elastic net `alpha` at 0.5.
4. In both the tuning fit and the outer refit, the workflow ranks segments by variance in the fitting samples and fills missing values with the fitting means. It converts beta values to log2 odds after clipping them to `[0.005, 0.995]`.
5. The workflow calculates paired AUC and Brier scores overall. To combine folds, it weights AUC by the number of within-fold case–control pairs and Brier score by the number of samples. The `Overall` row includes within-fold pairs across ages.

Set `report_age_bands` to `true` to evaluate the same predictions within `<40`, `40–49`, `50–59`, `60–69`, and `70+`. A fold-band group with only one class has a missing AUC. For the standalone R script, use `--report-age-bands` to enable this report.

| Output | Contents |
|---|---|
| `summary_metrics.tsv` | Cross-validated AUC and Brier score for each model, with changes overall. Age-band rows are included when enabled. Positive `auc_gain` and `brier_reduction` favor the combined model. |
| `fold_metrics.tsv` | Fold and tuning counts, selected `lambda`, segment counts, and paired scores. |
| `age_band_metrics.tsv` | Paired scores and sample counts for each fold and age band. This file is available when `report_age_bands` is `true`. |
| `region_coefficients.tsv` | One row per region with a nonzero coefficient in an outer-fold refit. Columns are `fold`, `lambda`, `region_id`, `chromosome`, `start`, `end`, and `coefficient`. |
| `predictions.tsv` | Sample and group IDs, outcome, covariates, fold, and both out-of-fold probabilities. Keep this file in authorized workspace storage. |
| `cohort_counts.tsv` | Counts by eligibility status and case label. |
| `run_parameters.tsv` | Phenotype, model settings, R version, and `glmnet` version. |

`region_coefficients.tsv` uses the BED coordinates and the `phenotype_id` column when available. It uses `chromosome:start-end` as the ID when `phenotype_id` is missing. `coefficient` is the signed change in case log odds per unit of the methylation M-value, on the scale passed to `glmnet`. Each fold has its own fit and `lambda`. If every fold retains zero regions, the file contains its header only.

## Validation

GitHub Actions checks WDL 1.0 syntax, typed file localization with simulated cloud paths, and the absence of workflow-scope file writes. The container job uses synthetic samples to test both phenotype encodings and the cross-ancestry clock before publishing. Changes to any of the six packaged R scripts trigger automatic container builds. Use manual dispatch for a change to the Dockerfile alone.

```sh
miniwdl check workflows/PhecodeXMethylationCV.wdl
python3 tests/test_workflow.py -v
Rscript --vanilla tests/test_models.R
```

The tests use synthetic samples. The complete workflow has not been run on Terra.
