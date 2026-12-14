#!/usr/bin/env Rscript

test_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
script_dir <- normalizePath(file.path(dirname(test_file), "..", "scripts"))
source(file.path(script_dir, "scan_connectivity.R"))
source(file.path(script_dir, "summarize_scan.R"))

check_scan <- function() {
  test_dir <- tempfile("wgcna scan ")
  dir.create(test_dir)
  on.exit(unlink(test_dir, recursive = TRUE), add = TRUE)
  set.seed(202)
  factors <- matrix(rnorm(40L * 4L), nrow = 40L)
  residuals <- factors[, rep(1:4, length.out = 43L)] +
    matrix(rnorm(40L * 43L, sd = 0.8), nrow = 40L)
  residuals[seq_len(15L), 1L] <- NA_real_
  residuals[16:40, 2L] <- NA_real_
  max_p_outliers <- 0.05
  statistics <- c("scale_free_r2", "slope", "truncated_r2", "mean_k", "median_k", "max_k")

  for (method in c("pearson", "bicor")) {
    ref_opts <- list(use = "pairwise.complete.obs", quick = 0)
    if (method == "bicor") {
      ref_opts$maxPOutliers <- max_p_outliers
    }
    cor_function <- if (method == "pearson") WGCNA::cor else WGCNA::bicor
    references <- lapply(c("signed", "unsigned"), function(network) {
      invisible(capture.output(reference <- suppressWarnings(WGCNA::pickSoftThreshold(
        residuals, powerVector = seq_len(30L), networkType = network,
        corFnc = cor_function, corOptions = ref_opts, blockSize = 11L
      ))))
      reference$fitIndices
    })
    names(references) <- c("signed", "unsigned")
    for (block_size in c(11L, ncol(residuals))) {
      block_count <- ceiling(ncol(residuals) / block_size)
      paths <- vapply(seq_len(block_count) - 1L, function(block_index) {
        shard <- suppressWarnings(scan_connectivity(
          residuals, block_index, block_size, 1L, method, max_p_outliers
        ))
        path <- file.path(test_dir, sprintf("block %d.rds", block_index))
        saveRDS(shard, path)
        path
      }, character(1))
      gathered <- gather_connectivity(rev(paths))
      table <- summarize_connectivity(gathered)
      for (network in names(references)) {
        observed <- as.matrix(table[table$network == network, statistics])
        expected <- as.matrix(references[[network]][, -1L])
        stopifnot(identical(unname(is.na(observed)), unname(is.na(expected))))
        relative_error <- abs(observed - expected) / pmax(1, abs(expected))
        stopifnot(max(relative_error, na.rm = TRUE) < 1e-8)
      }
      if (block_count > 1L) {
        repeated <- try(gather_connectivity(rep(paths[[1L]], block_count)), silent = TRUE)
        stopifnot(inherits(repeated, "try-error"))
      }
    }
  }

  stopifnot(all(is.na(fit_connectivity(rep(0, 20), "signed", 1L))))
  unresolved <- try(gather_connectivity("gs://test/connectivity.rds"), silent = TRUE)
  stopifnot(inherits(unresolved, "try-error"), grepl("Localization error", as.character(unresolved)))
  cwd <- getwd()
  on.exit(setwd(cwd), add = TRUE, after = FALSE)
  setwd(test_dir)
  printed <- capture.output(write_scan_results(table, 0.80))
  stopifnot(sum(grepl("^[[:space:]]*(signed|unsigned)[[:space:]]", printed)) == 60L)
  outputs <- c(
    "signed.tsv", "unsigned.tsv", "soft_threshold_scan.tsv", "power_recommendations.tsv",
    "soft_threshold_fit.png", "connectivity.png"
  )
  stopifnot(all(file.info(outputs)$size > 0))
}

check_scan()
message("WGCNA scan matches native pickSoftThreshold for 30 signed and unsigned powers.")
