# Methylation WGCNA soft-threshold scan

[WgcnaSoftThreshold.wdl](WgcnaSoftThreshold.wdl) targets WDL 1.0 on Terra managed Cromwell. It adjusts methylation for covariates and calculates fit and connectivity for signed and unsigned networks at every integer power from 1 through 30. The workflow uses all segments and donors in the methylation input.

## Inputs

| Input | Format or value |
|---|---|
| `methylation` | MethBat-style TSV, BED, or gzip/BGZF file. The first four columns are `#chr`, `start`, `end`, and `phenotype_id`. The remaining columns contain methylation values and have donor IDs as headers. A named numeric RDS matrix with donors as rows and segments as columns also works. Provide methylation on the scale you want to analyze, before this covariate adjustment. |
| `covariates` | Headered TSV with one row per donor. The workflow matches rows to the methylation donor IDs. |
| `donor_id_column` | Covariate table ID column. The default is `sample_id`. |
| `covariate_columns` | At least one column to include in the adjustment model. Select columns for the biological question. |
| `categorical_covariates` | Selected columns to treat as categorical, including any categories encoded as numbers. The workflow also treats columns with text values as categorical. |
| `correlation` | `pearson` by default. Set `bicor` to use WGCNA biweight midcorrelation. `max_p_outliers` defaults to `0.05` for `bicor`. Match the correlation settings across comparisons. |
| `docker_image` | Published image reference accessible to the Terra workspace. The [Dockerfile](Dockerfile) defines the image. |
| `cluster_network` and `cluster_power` | Supply both to run one module analysis after the scan. Choose `signed` or `unsigned` and an integer from 1 through 30. Omit both for a scan run. |

The default correlation block size is 2,500 segments. Terra task CPU, memory, and disk inputs are configurable. Block size controls temporary correlation matrix size and the number of scan jobs. Changing block size preserves the segment pairs in the calculation.

To choose a power after you see the scan, run the scan first. Then run [WgcnaModules.wdl](WgcnaModules.wdl) with the scan's `residuals` and `combined_table` outputs, your selected `network` and `power`, and the same correlation settings. Keep both WDL files together so the module workflow can import the clustering task. This second workflow runs only the module job.

## Terra input example

Replace the file, image, and covariate values with those for the cohort. Set `cluster_network` and `cluster_power` in the Terra workflow inputs when you have selected a network and power.

```json
{
  "WgcnaSoftThreshold.methylation": "gs://workspace-bucket/methylation_90k.bed.bgz",
  "WgcnaSoftThreshold.covariates": "gs://workspace-bucket/donor_covariates.tsv",
  "WgcnaSoftThreshold.donor_id_column": "sample_id",
  "WgcnaSoftThreshold.covariate_columns": ["sequencing_batch"],
  "WgcnaSoftThreshold.categorical_covariates": ["sequencing_batch"],
  "WgcnaSoftThreshold.docker_image": "REGISTRY/PROJECT/wgcna-soft-threshold:TAG"
}
```

## Publish the image and run the Terra smoke test

The [GitHub Actions workflow](../../.github/workflows/wgcna-soft-threshold-smoke.yml) builds a Linux AMD64 image and runs the parity and synthetic pipeline checks in that image. Changes to packaged scripts trigger the build. Use manual dispatch for image definition changes after the workflow is on the default branch. Successful builds on the default branch or `codex/wgcna-soft-threshold` publish the tested image to `ghcr.io/aou-multiomics-analysis/wgcna-soft-threshold`. Use the image reference with its `sha256` digest from the Actions run summary. Terra needs pull access to the package. [GitHub Container Registry permissions](https://docs.github.com/en/packages/working-with-a-github-packages-registry/working-with-the-container-registry)

Generate the synthetic files and Terra input JSON with the published digest and the target workspace bucket prefix.

```bash
python3 algorithms/wgcna_soft_threshold/tests/terra/make_smoke_inputs.py /tmp/wgcna-terra-smoke \
  --gcs-prefix gs://WORKSPACE_BUCKET/wgcna-smoke \
  --image ghcr.io/OWNER/wgcna-soft-threshold@sha256:IMAGE_DIGEST
```

Copy `methylation.bed` and `covariates.tsv` to that bucket prefix. Register `WgcnaSoftThreshold.wdl` in the test workspace and load `wgcna-smoke.inputs.json` for one submission. The test uses 36 synthetic donors and 51 segments, with age and batch covariates and one missing methylation value. It exercises three scan shards, the summary task, and one signed power-14 module job.

Check that the workflow succeeds, both scan tables contain 30 rows, and the module RDS, segment assignments, and donor eigengenes are present. The combined scan table contains 60 rows. The assignment and eigengene tables contain 51 and 36 rows, respectively.

## Task order

1. **Adjust methylation.** Fit an ordinary least squares model with an intercept for each segment. Fit on the donors with an observed measurement and keep missing measurements as missing. A shared decomposition handles segments with complete measurements. The task stops for covariates missing on a required donor, a rank-deficient model, or an unfit segment. It writes `residuals.rds` and the segment-level `residualization_qc.tsv`.
2. **Scan connectivity.** Each worker reads the same residual RDS. It computes its assigned correlation tiles with pairwise complete observations and uses each tile for both network types and all 30 powers. Workers cover the upper triangle of tiles and include cross-tile pairs. They exclude self-edges and give undefined pairwise correlations zero edge weight, as in WGCNA. Workers save partial weighted degrees and discard each correlation tile after use.
3. **Summarize the scan.** Sum the partial degrees for each segment before fitting WGCNA's scale-free model. The task prints both 30-row tables and writes `signed.tsv`, `unsigned.tsv`, `soft_threshold_scan.tsv`, and `power_recommendations.tsv`. The tables include scale-free fit, slope, truncated fit, mean, median and maximum weighted connectivity, and median connectivity divided by the number of possible neighbors. The recommendation table reports the first power with fit above `fit_cutoff` and the first that also has a negative slope. The workflow saves fit and connectivity PNGs.
4. **Build modules for the selected setting.** When both clustering inputs are present, one `blockwiseModules()` call uses the residual RDS. WGCNA pre-clusters the segments into blocks when the panel exceeds `cluster_max_block_size` (default 3,000). The module job saves `wgcna_modules.rds`, `module_assignments.tsv`, and `module_eigengenes.tsv`. The RDS contains the native WGCNA result under `$modules`, including `$modules$blocks`, and the configuration under `$config`. A later task can localize this RDS and use the saved module assignments and eigengenes.

Use the same donors, covariates, methylation scale, and correlation settings to compare the 50k and 90k panels. Run the same workflow on the original 50k panel for a baseline.

## Validation

The WDL has a static check for workflow-scope file creation and simulated cloud-to-local input checks for all four tasks. A synthetic pipeline test exercises covariate adjustment, the scan, tabular and plot output, and one module job. A separate numerical test compares the scan with WGCNA `pickSoftThreshold()` across all powers for Pearson and bicor.

```bash
miniwdl check --strict algorithms/wgcna_soft_threshold/WgcnaSoftThreshold.wdl
miniwdl check --strict algorithms/wgcna_soft_threshold/WgcnaModules.wdl
WGCNA_TEST_LOCAL_R=1 python3 algorithms/wgcna_soft_threshold/tests/test_workflow.py
Rscript --vanilla algorithms/wgcna_soft_threshold/tests/test_scan.R
```

Use a Python environment with miniwdl installed. The GitHub Actions smoke test builds the image and runs the synthetic checks inside it. Terra execution and runtime on the full 90k panel require a cloud test.
