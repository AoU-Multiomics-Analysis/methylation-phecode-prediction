#!/usr/bin/env Rscript

test_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
scan_script <- normalizePath(file.path(dirname(test_file), "..", "scripts", "scan_connectivity.R"))

run_scan <- function(directory, residual_path, method = "pearson", threads = 1L, cutoff = 0.80) {
  previous_dir <- setwd(directory)
  on.exit(setwd(previous_dir))
  args <- c("--vanilla", scan_script, "--residuals", residual_path, "--block-size", "11",
            "--threads", threads, "--correlation", method, "--max-p-outliers", "0.05",
            "--fit-cutoff", cutoff)
  suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"), shQuote(args),
    stdout = TRUE, stderr = TRUE,
    env = c("OPENBLAS_NUM_THREADS=1", "OMP_NUM_THREADS=1", "MKL_NUM_THREADS=1")
  ))
}

check_scan <- function() {
  test_dir <- tempfile("wgcna scan ")
  dir.create(test_dir)
  on.exit(unlink(test_dir, recursive = TRUE))
  set.seed(202)
  factors <- matrix(rnorm(40L * 4L), nrow = 40L)
  residuals <- factors[, rep(1:4, length.out = 43L)] +
    matrix(rnorm(40L * 43L, sd = 0.8), nrow = 40L)
  residuals[seq_len(15L), 1L] <- NA_real_
  residuals[16:40, 2L] <- NA_real_
  residual_path <- file.path(test_dir, "residuals with spaces.rds")
  saveRDS(residuals, residual_path)

  cutoff <- 0.80
  powers <- seq_len(30L)
  networks <- c("signed", "unsigned")
  statistics <- c("scale_free_r2", "slope", "truncated_r2", "mean_k", "median_k", "max_k")
  WGCNA::disableWGCNAThreads()

  for (method in c("pearson", "bicor")) {
    run_dir <- file.path(test_dir, method)
    dir.create(run_dir)
    threads <- if (method == "bicor" && isTRUE(parallel::detectCores() >= 2L)) 2L else 1L
    output <- run_scan(run_dir, residual_path, method, threads, cutoff)
    status <- attr(output, "status")
    if (!is.null(status) && status != 0L) {
      stop(paste(output, collapse = "\n"))
    }
    stopifnot(
      sum(grepl("pickSoftThreshold: calculating connectivity", output, fixed = TRUE)) == 2L,
      sum(grepl("^[[:space:]]*(signed|unsigned)[[:space:]]+[0-9]+[[:space:]]", output)) == 60L
    )
    files <- c("signed.tsv", "unsigned.tsv", "soft_threshold_scan.tsv",
               "power_recommendations.tsv", "soft_threshold_fit.png", "connectivity.png")
    stopifnot(all(file.info(file.path(run_dir, files))$size > 0))
    table <- readr::read_tsv(file.path(run_dir, "soft_threshold_scan.tsv"), show_col_types = FALSE)
    recommendations <- readr::read_tsv(file.path(run_dir, "power_recommendations.tsv"), show_col_types = FALSE)
    stopifnot(nrow(table) == 60L, identical(recommendations$network, networks))

    correlation <- if (method == "pearson") WGCNA::cor else WGCNA::bicor
    correlation_options <- list(use = "pairwise.complete.obs", quick = 0)
    if (method == "bicor") {
      correlation_options$maxPOutliers <- 0.05
    }
    for (network in networks) {
      invisible(capture.output(reference <- suppressWarnings(WGCNA::pickSoftThreshold(
        residuals, RsquaredCut = cutoff, powerVector = powers, networkType = network,
        corFnc = correlation, corOptions = correlation_options, blockSize = 11L
      ))))
      observed <- readr::read_tsv(file.path(run_dir, paste0(network, ".tsv")), show_col_types = FALSE)
      stopifnot(
        identical(names(observed), c("network", "power", statistics, "median_k_per_neighbor")),
        all(observed$network == network),
        all(observed$power == powers),
        all(vapply(names(observed), function(column) {
          isTRUE(all.equal(observed[[column]], table[[column]][table$network == network]))
        }, logical(1)))
      )

      observed_stats <- as.matrix(observed[, statistics])
      expected_stats <- as.matrix(reference$fitIndices[, -1L])
      stopifnot(
        identical(unname(is.na(observed_stats)), unname(is.na(expected_stats))),
        max(abs(observed_stats - expected_stats) / pmax(1, abs(expected_stats)), na.rm = TRUE) < 1e-8,
        isTRUE(all.equal(observed$median_k_per_neighbor, observed$median_k / (ncol(residuals) - 1L)))
      )
      recommendation <- recommendations[recommendations$network == network, ]
      stopifnot(
        recommendation$fit_cutoff == cutoff,
        identical(as.integer(recommendation$first_power_above_cutoff), reference$powerEstimate),
        identical(as.integer(recommendation$first_power_above_cutoff_with_negative_slope),
                  powers[which(reference$fitIndices$SFT.R.sq > cutoff &
                               reference$fitIndices$slope < 0)][1L])
      )
    }
  }

  failure_dir <- file.path(test_dir, "failure")
  dir.create(failure_dir)
  unresolved <- run_scan(failure_dir, "gs://test/residuals.rds")
  invalid_cutoff <- run_scan(failure_dir, residual_path, cutoff = 1)
  stopifnot(
    attr(unresolved, "status") == 1L,
    any(grepl("Localization error", unresolved, fixed = TRUE)),
    attr(invalid_cutoff, "status") == 1L,
    any(grepl("--fit-cutoff must be", invalid_cutoff, fixed = TRUE)),
    length(list.files(failure_dir)) == 0L
  )
}

check_scan()
message("Native WGCNA outputs verified for Pearson and bicor scans at all 30 signed and unsigned powers.")
