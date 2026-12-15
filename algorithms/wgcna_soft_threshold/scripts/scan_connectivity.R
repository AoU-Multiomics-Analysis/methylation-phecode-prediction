#!/usr/bin/env Rscript

scan_connectivity <- function(residuals, block_size, correlation, max_p_outliers, fit_cutoff, network) {
  if (!is.matrix(residuals) || !is.numeric(residuals) ||
      nrow(residuals) < 3L || ncol(residuals) < 3L || any(is.infinite(residuals))) {
    stop("Residuals must be a numeric matrix with at least three donors and segments and no infinite values.",
         call. = FALSE)
  }

  use_bicor <- correlation == "bicor"
  correlate <- if (use_bicor) WGCNA::bicor else WGCNA::cor
  correlation_options <- list(use = "pairwise.complete.obs", quick = 0)
  if (use_bicor) {
    correlation_options$maxPOutliers <- max_p_outliers
  }

  powers <- seq_len(30L)
  segments <- ncol(residuals)
  message(sprintf("Scan %d segments and %d donors using %s correlation and block size %d.",
                  segments, nrow(residuals), correlation, block_size))
  WGCNA::disableWGCNAThreads()
  message("Run WGCNA pickSoftThreshold for the ", network, " network with one worker.")
  fit <- tryCatch(
    WGCNA::pickSoftThreshold(
      residuals,
      RsquaredCut = fit_cutoff,
      powerVector = powers,
      blockSize = block_size,
      corFnc = correlate,
      corOptions = correlation_options,
      networkType = network,
      verbose = 2L
    ),
    error = function(problem) {
      stop("WGCNA pickSoftThreshold failed for the ", network, " network. ",
           conditionMessage(problem), call. = FALSE)
    }
  )

  fit$fitIndices |>
    dplyr::transmute(
      network = .env$network,
      power = Power,
      scale_free_r2 = SFT.R.sq,
      slope = slope,
      truncated_r2 = truncated.R.sq,
      mean_k = mean.k.,
      median_k = median.k.,
      max_k = max.k.,
      median_k_per_neighbor = median_k / (.env$segments - 1L)
    )
}

scan_main <- function() {
  option <- optparse::make_option
  options <- list(
    option("--residuals", type = "character", help = "Localized donor-by-segment residual matrix in RDS format."),
    option("--block-size", type = "integer", default = 500L, help = "Number of segments per WGCNA block."),
    option("--network", type = "character", help = "Network type to scan. Choose signed or unsigned."),
    option("--correlation", type = "character", default = "pearson", help = "pearson or bicor."),
    option("--max-p-outliers", type = "double", default = 1, help = "WGCNA bicor maximum proportion of outliers."),
    option("--fit-cutoff", type = "double", default = 0.80, help = "Scale-free fit cutoff for the recommendation table.")
  )
  args <- optparse::parse_args(optparse::OptionParser(option_list = options), convert_hyphens_to_underscores = TRUE)
  filename <- args$residuals
  if (is.null(filename) || !nzchar(filename)) {
    stop("--residuals is required.", call. = FALSE)
  }
  if (grepl("^[[:alpha:]][[:alnum:]+.-]*://", filename) ||
      dir.exists(filename) || file.access(filename, 4L) != 0L) {
    stop("Localization error: residual matrix is not a readable local file: ", filename, call. = FALSE)
  }
  if (is.na(args$block_size) || args$block_size < 1L) {
    stop("Block size must be a positive integer.", call. = FALSE)
  }
  if (is.null(args$network) || !args$network %in% c("signed", "unsigned")) {
    stop("--network must be signed or unsigned.", call. = FALSE)
  }
  if (!args$correlation %in% c("pearson", "bicor")) {
    stop("Correlation must be pearson or bicor.", call. = FALSE)
  }
  if (!is.finite(args$max_p_outliers) || args$max_p_outliers < 0 || args$max_p_outliers > 1) {
    stop("Maximum proportion of outliers must be between 0 and 1.", call. = FALSE)
  }
  if (!is.finite(args$fit_cutoff) || args$fit_cutoff <= 0 || args$fit_cutoff >= 1) {
    stop("--fit-cutoff must be greater than zero and less than one.", call. = FALSE)
  }

  table <- scan_connectivity(
    readRDS(filename), args$block_size, args$correlation, args$max_p_outliers, args$fit_cutoff,
    args$network
  )
  readr::write_tsv(table, paste0(args$network, ".tsv"))
  message(sprintf("%s WGCNA fit and connectivity for all scanned powers", args$network))
  print(as.data.frame(table), row.names = FALSE)
}

if (sys.nframe() == 0L) {
  scan_main()
}
