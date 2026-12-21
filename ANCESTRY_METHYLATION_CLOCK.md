# Test methylation clocks across ancestries

Use [AncestryMethylationClock.wdl](workflows/AncestryMethylationClock.wdl) with Terra and managed Cromwell. This workflow predicts chronological age in years. The ancestry labels come from the input metadata. The workflow does not infer ancestry.

## Compare the clocks

Start with `clock_mae_matrix.tsv`. A **row** identifies the training ancestry. A **column** identifies the held-out test ancestry. All entries in a column use the same samples. The diagonal shows performance within each ancestry.

Use `clock_delta_matrix.tsv` for the paired comparison. Each entry equals the mean absolute error (MAE) of the source clock minus the diagonal MAE in that **test column**. A value of +1.2 means that the source clock added 1.2 years of mean absolute error on those same donors. A negative value means the source clock had less error.

Read the 95% intervals in `metrics.tsv` alongside the error differences. Define the largest acceptable increase in MAE before evaluating transfer. An interval that includes zero can also include a large loss in accuracy. Check signed bias, calibration and the covariate-only results. A strong correlation can coexist with a systematic age offset.

Run once with `balance_training = false` and once with `true`. Keep the roster, ancestry list, seed, test fraction and covariate settings fixed. The second run controls for differences in training size. It leaves differences in age distributions, assay conditions and cell composition in place. Compare age ranges in `cohort_counts.tsv`. Repeat with other seeds to assess sensitivity to donor selection. Predictive differences alone cannot establish an effect of ancestry.

## Prepare the inputs

1. Set `methylation_bed` to a tab-delimited MethBat profile BED, plain or gzip. Use `#chr`, `start`, `end`, `phenotype_id`, then one column per sample. Use unique coordinates and region IDs. Use beta values from 0 to 1. Use `NA`, a period or an empty field for missing calls. Supply the full candidate panel before cohort-wide imputation, adjustment or selection by age. Do not use a list of regions selected by a previous clock. A panel constructed with the full cohort limits inference to that fixed panel.
2. Set `covariates` to a CSV or TSV with one assay-matched row per BED sample. Match text IDs exactly. Use the notebook's prepared covariate table. If the raw export has multiple technologies or runs per sample, resolve the record that produced the BED measurement first. Identical values in all selected fields collapse to one row. Conflicting records stop preparation.
3. Use the [example Terra inputs](examples/ancestry_clock.terra.inputs.json). Replace the paths and the image reference. Use the digest of an image that contains the four ancestry clock scripts. The repository's [container action](.github/workflows/container.yml) runs synthetic tests and publishes the tested image on the main branch. The WDL takes typed inputs. The JSON file is a Terra submission template.
4. Check that the workspace restricts access to donor data. The split files, assignments and predictions contain sample information. The workflow writes no donor-level data to its stage messages.

| Input | Default and use |
|---|---|
| `sample_id_column`, `age_column`, `ancestry_column` | `sample_id`, `age_at_cdr` in years, `population`. Each donor must have one ancestry label. |
| `donor_column` | Unset uses the sample ID. The example sets `person_id`. Set this when a donor can have more than one sample. |
| `ancestries` | An empty list uses all eligible labels. To restrict the analysis, pass exact labels such as `["AFR", "AMR", "EUR"]`. Review pooled or unknown labels before including them. A requested label with no eligible donors stops the run. |
| `categorical_covariates` | `PacBioMethylationCaller`, `sex_at_birth`, `tech-GC`. |
| `numeric_covariates` | Unset uses `coverage`, `RL median`, genetic columns containing `GENETIC` and cell columns containing `EPIC` or `prog`, ignoring case. This setting requires cell fractions. Verify the selected fields in `run_parameters.tsv`. Bare `PC1` names require an explicit list if they are genetic PCs. |
| `cell_fractions`, `cell_id_column` | Optionally supply the MethBat blood fraction TSV separately. Its ID column defaults to `donor_id` and must match the BED **sample IDs**, even when `donor_column` groups multiple samples. Otherwise include the fractions in the covariate table. Use proportions from 0 to 1. |
| `balance_training` | `false` uses all training samples. `true` samples without replacement to the smallest training donor count and chooses one sample per selected donor. Extra samples remain unused. All test samples stay in place. |
| `test_fraction`, `folds`, `seed` | `0.20`, `5`, `123`. The split is specific to this workflow. It differs from the previous pooled split. |
| `alpha`, `max_segments` | `0.5` and no cap. An optional cap of at least two ranks regions by variance separately in each fit. |
| `bootstrap_reps` | `1000` paired donor resamples within each test group. Set to zero to skip intervals. |
| `cpu`, `disk_gb` | 2 CPUs and 150 GB per task. Allow space for local input decompression and the split matrices. |
| `prepare_memory_gib`, `train_memory_gib`, `validate_memory_gib` | 64, 64 and 32 GiB per task. Adjust for the panel and cohort sizes. The preparation task reads the selected BED columns for the entire panel. |

An explicit numeric list **replaces** the automatic selection. Include all desired genetic PCs, technical variables and cell fractions in that list. To fit methylation alone, set both covariate arrays to `[]` and omit `cell_fractions`. The covariate-only comparison then predicts the training mean. Exclude age proxies and identifiers from the predictor lists. Check whether genetic PCs or other covariates extend beyond their training range in the target groups.

## How the workflow runs

1. **PrepareClockSplits** matches BED samples to metadata and counts missing data. It randomly reserves the floor of the test fraction times the donor count in each ancestry. It applies optional balancing after this step. All samples from one donor stay on one side of the split. The task writes one training file per ancestry and a separate file for all test samples. It clips beta values to [0.005, 0.995] and uses log2(beta / (1 − beta)).
2. **TrainAncestryClock** runs once for each ancestry. Each task receives only its own training data. Five donor folds select one lambda per ancestry by the lowest pooled out-of-fold MAE. The grid has 40 log-spaced values from 100 to 0.01. Each fit learns variable regions, means for missing calls, covariate levels and independent covariate terms from its own fitting rows. Only methylation coefficients receive a penalty. The task refits on the full selected training set. It also saves a training median and a covariate-only linear regression.
3. **ValidateAncestryClocks** applies all three predictors from each source to every held-out group. The source model supplies all imputation means, regression coefficients and category levels. Unseen categories use the most frequent source category. The task reports their frequency. It does not tune or recalibrate on test data. With K groups the results contain K² clock comparisons and 3K² metric rows.

Each group needs at least one held-out donor and enough training donors for every fold. Each fit needs two variable regions, distinct ages and more samples than independent covariate terms including the intercept. Small groups can give imprecise estimates. Correlations and calibration are missing when undefined. A test group with fewer than two donors has no bootstrap interval.

## Outputs

| File | Contents |
|---|---|
| `cohort_counts.tsv`, `exclusions.tsv` | Training and test sizes, unused counts, ages, shard numbers and eligibility reasons. |
| `assignments.tsv`, `run_parameters.tsv` | Split and training fold per sample, settings and selected covariate names. |
| `model_*.rds`, `coefficients_*.tsv`, `tuning_*.tsv` | Source model, nonzero region coefficients in years per M-value unit and years per training SD, and CV errors with the selected lambda. Match the file number to the shard in the cohort counts. |
| `predictions.tsv` | Paired observed and predicted ages for every source, test sample and model. |
| `metrics.tsv` | MAE, median absolute error, RMSE, mean predicted minus observed age, predictive R² (1 − SSE/SST), Pearson r, Spearman ρ, calibration of observed age on predictions, unseen categories, paired differences and intervals. |
| `clock_mae_matrix.tsv`, `clock_delta_matrix.tsv` | Elastic net MAE and paired differences in years. |

Metrics weight each test sample equally. Each bootstrap draw resamples donors and keeps their repeated samples together. All clocks use the same draws for a target group. The 95% percentile intervals describe test-donor uncertainty conditional on the fitted clocks. They exclude uncertainty from refitting the models.

## Local checks

Run from the repository root with miniwdl installed in the Python environment and the R packages listed in the Dockerfile.

```sh
miniwdl check --strict workflows/AncestryMethylationClock.wdl
python3 tests/test_ancestry_localization.py
Rscript --vanilla tests/test_ancestry_clock.R
```

The checks cover synthetic data, command rendering and simulated file localization. The complete workflow has not run on Terra.
