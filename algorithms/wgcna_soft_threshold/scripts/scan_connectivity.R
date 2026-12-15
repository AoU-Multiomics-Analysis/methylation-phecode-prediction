#!/usr/bin/env Rscript

tile_correlations <- function(residuals, query, target, same_tile, correlation,
                              max_p_outliers, threads) {
  x <- residuals[, query, drop = FALSE]
  y <- if (same_tile) NULL else residuals[, target, drop = FALSE]
  if (correlation == "pearson") {
    WGCNA::cor(x, y, use = "pairwise.complete.obs", quick = 0, nThreads = threads)
  } else {
    WGCNA::bicor(
      x, y, use = "pairwise.complete.obs", quick = 0,
      maxPOutliers = max_p_outliers, nThreads = threads
    )
  }
}

tile_connectivity <- function(adjacency, same_tile, max_power) {
  adjacency[is.na(adjacency)] <- 0
  if (same_tile) {
    diag(adjacency) <- 0
  }

  query_k <- matrix(0, nrow(adjacency), max_power)
  target_k <- if (same_tile) NULL else matrix(0, ncol(adjacency), max_power)
  powered <- adjacency
  for (power in seq_len(max_power)) {
    query_k[, power] <- rowSums(powered)
    if (!same_tile) {
      target_k[, power] <- colSums(powered)
    }
    if (power < max_power) {
      powered <- powered * adjacency
    }
  }
  list(query = query_k, target = target_k)
}

scan_connectivity <- function(residuals, block_index, block_size, threads,
                              correlation, max_p_outliers) {
  if (!is.matrix(residuals) || !is.numeric(residuals) ||
      nrow(residuals) < 3L || ncol(residuals) < 3L || any(is.infinite(residuals))) {
    stop("Residuals must be a numeric matrix with at least three donors and segments and no infinite values.")
  }
  if (length(block_index) != 1L || is.na(block_index) || block_index < 0L ||
      block_index != floor(block_index) ||
      length(block_size) != 1L || is.na(block_size) || block_size < 1L ||
      block_size != floor(block_size) ||
      length(threads) != 1L || is.na(threads) || threads < 1L || threads != floor(threads)) {
    stop("Block index must be a nonnegative integer. Block size and threads must be positive integers.")
  }
  if (length(correlation) != 1L || !correlation %in% c("pearson", "bicor")) {
    stop("Correlation must be pearson or bicor.")
  }
  if (length(max_p_outliers) != 1L || !is.finite(max_p_outliers) ||
      max_p_outliers < 0 || max_p_outliers > 1) {
    stop("Maximum proportion of outliers must be between 0 and 1.")
  }

  n_segments <- ncol(residuals)
  n_blocks <- ceiling(n_segments / block_size)
  if (block_index >= n_blocks) {
    stop("Block index is outside the residual matrix.")
  }
  block_rows <- function(index) {
    seq.int(index * block_size + 1L, min((index + 1) * block_size, n_segments))
  }
  query <- block_rows(block_index)
  first_segment <- query[[1L]]
  max_power <- 30L
  networks <- c("signed", "unsigned")
  degrees <- setNames(lapply(networks, function(network) {
    matrix(0, n_segments - first_segment + 1L, max_power)
  }), networks)
  missing_pairs <- 0
  evaluated_pairs <- 0
  message(sprintf(
    "Scanning block %d of %d for %d segments and %d donors using %s correlation.",
    block_index + 1L, n_blocks, n_segments, nrow(residuals), correlation
  ))

  for (target_index in seq.int(block_index, n_blocks - 1L)) {
    target <- block_rows(target_index)
    same_tile <- block_index == target_index
    correlations <- tile_correlations(
      residuals, query, target, same_tile, correlation, max_p_outliers, threads
    )
    if (any(abs(correlations) > 1 + 1e-8, na.rm = TRUE)) {
      stop("Correlation block contains a value outside [-1, 1].")
    }
    correlations[correlations > 1] <- 1
    correlations[correlations < -1] <- -1
    if (same_tile) {
      evaluated_pairs <- evaluated_pairs + choose(length(query), 2L)
      missing_pairs <- missing_pairs +
        (sum(is.na(correlations)) - sum(is.na(diag(correlations)))) / 2
    } else {
      evaluated_pairs <- evaluated_pairs + as.double(length(query)) * length(target)
      missing_pairs <- missing_pairs + sum(is.na(correlations))
    }

    for (network in networks) {
      adjacency <- if (network == "signed") (1 + correlations) / 2 else abs(correlations)
      tile <- tile_connectivity(adjacency, same_tile, max_power)
      query_rows <- query - first_segment + 1L
      degrees[[network]][query_rows, ] <- degrees[[network]][query_rows, , drop = FALSE] + tile$query
      if (!same_tile) {
        target_rows <- target - first_segment + 1L
        degrees[[network]][target_rows, ] <- degrees[[network]][target_rows, , drop = FALSE] + tile$target
      }
    }
    message(sprintf("Finished correlation tile %d/%d.", block_index + 1L, target_index + 1L))
  }

  message(sprintf(
    "Scanned %.0f segment pairs. %.0f had undefined correlations and contributed zero weight.",
    evaluated_pairs, missing_pairs
  ))
  list(
    block_index = block_index,
    block_size = block_size,
    first_segment = first_segment,
    n_segments = n_segments,
    n_donors = nrow(residuals),
    correlation = correlation,
    max_p_outliers = max_p_outliers,
    powers = seq_len(max_power),
    evaluated_pairs = evaluated_pairs,
    missing_pairs = missing_pairs,
    degrees = degrees
  )
}

scan_main <- function() {
  option <- optparse::make_option
  options <- list(
    option("--residuals", type = "character", help = "Localized donor-by-segment residual matrix in RDS format."),
    option("--block-index", type = "integer", help = "Zero-based query block index."),
    option("--block-size", type = "integer", help = "Number of segments per correlation block."),
    option("--threads", type = "integer", help = "Number of WGCNA correlation threads."),
    option("--correlation", type = "character", default = "pearson", help = "pearson or bicor."),
    option("--max-p-outliers", type = "double", default = 1, help = "WGCNA bicor maximum proportion of outliers.")
  )
  args <- optparse::parse_args(optparse::OptionParser(option_list = options), convert_hyphens_to_underscores = TRUE)
  filename <- args$residuals
  if (is.null(filename) || !nzchar(filename)) {
    stop("--residuals is required.")
  }
  if (grepl("^[[:alpha:]][[:alnum:]+.-]*://", filename) || file.access(filename, 4L) != 0L) {
    stop("Localization error: residual matrix is not a readable local file: ", filename)
  }
  result <- scan_connectivity(
    readRDS(filename), args$block_index, args$block_size, args$threads,
    args$correlation, args$max_p_outliers
  )
  saveRDS(result, "connectivity.rds")
}

if (sys.nframe() == 0L) {
  scan_main()
}
