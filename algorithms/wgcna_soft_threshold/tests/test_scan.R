#!/usr/bin/env Rscript

test_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
script_dir <- normalizePath(file.path(dirname(test_file), "..", "scripts"))
scan_script <- file.path(script_dir, "scan_connectivity.R")
report_script <- file.path(script_dir, "report_scan.R")

run_script <- function(directory, script, args) {
  previous_dir <- setwd(directory)
  on.exit(setwd(previous_dir))
  suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"),
    shQuote(c("--vanilla", script, args)),
    stdout = TRUE, stderr = TRUE,
    env = c("OPENBLAS_NUM_THREADS=1", "OMP_NUM_THREADS=1", "MKL_NUM_THREADS=1")
  ))
}

run_scan <- function(directory, residual_path, network = "signed",
                     method = "pearson", cutoff = 0.80) {
  run_script(directory, scan_script, c(
    "--residuals", residual_path, "--network", network, "--block-size", "11",
    "--correlation", method, "--max-p-outliers", "0.05", "--fit-cutoff", cutoff
  ))
}

run_report <- function(directory, signed_path, unsigned_path, cutoff = 0.80) {
  run_script(directory, report_script, c(
    "--signed", signed_path, "--unsigned", unsigned_path, "--fit-cutoff", cutoff
  ))
}

assert_success <- function(output) {
  status <- attr(output, "status")
  if (!is.null(status) && status != 0L) {
    stop(paste(output, collapse = "\n"))
  }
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
  source(scan_script, local = TRUE)
  doParallel::registerDoParallel(cores = 2L)
  Sys.setenv(ALLOW_WGCNA_THREADS = "2")
  stopifnot(WGCNA::WGCNAnThreads() == 2L, foreach::getDoParWorkers() == 2L)
  invisible(capture.output(suppressMessages(suppressWarnings(
    scan_connectivity(residuals, 11L, "pearson", 0.05, cutoff, "signed")
  ))))
  stopifnot(WGCNA::WGCNAnThreads() == 1L, foreach::getDoParWorkers() == 1L)

  for (method in c("pearson", "bicor")) {
    run_dir <- file.path(test_dir, method)
    dir.create(run_dir)
    tables <- setNames(file.path(run_dir, paste0(networks, ".tsv")), networks)
    for (network in networks) {
      output <- run_scan(run_dir, residual_path, network, method, cutoff)
      assert_success(output)
      stopifnot(
        sum(grepl("pickSoftThreshold: calculating connectivity", output, fixed = TRUE)) == 1L,
        sum(grepl(paste0("^[[:space:]]*", network, "[[:space:]]+[0-9]+[[:space:]]"), output)) == 30L
      )
    }
    assert_success(run_report(run_dir, tables[["signed"]], tables[["unsigned"]], cutoff))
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
  invalid_network <- run_scan(failure_dir, residual_path, network = "both")
  report_unresolved <- run_report(failure_dir, "gs://test/signed.tsv", tables[["unsigned"]])
  report_swapped <- run_report(failure_dir, tables[["unsigned"]], tables[["signed"]])
  stopifnot(
    attr(unresolved, "status") == 1L,
    any(grepl("Localization error", unresolved, fixed = TRUE)),
    attr(invalid_cutoff, "status") == 1L,
    any(grepl("--fit-cutoff must be", invalid_cutoff, fixed = TRUE)),
    attr(invalid_network, "status") == 1L,
    any(grepl("--network must be", invalid_network, fixed = TRUE)),
    attr(report_unresolved, "status") == 1L,
    any(grepl("Localization error", report_unresolved, fixed = TRUE)),
    attr(report_swapped, "status") == 1L,
    any(grepl("Expected the signed scan table", report_swapped, fixed = TRUE)),
    length(list.files(failure_dir)) == 0L
  )
}

check_scan()
message("Native WGCNA outputs verified for Pearson and bicor scans at all 30 signed and unsigned powers.")
