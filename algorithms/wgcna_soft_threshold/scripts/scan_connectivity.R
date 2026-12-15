#!/usr/bin/env Rscript

scan_connectivity <- function(residuals, block_size, correlation, max_p_outliers, fit_cutoff) {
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
  tables <- lapply(c("signed", "unsigned"), function(network) {
    message("Run WGCNA pickSoftThreshold for the ", network, " network.")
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
  })
  dplyr::bind_rows(tables)
}

write_scan_results <- function(table, fit_cutoff) {
  for (network in c("signed", "unsigned")) {
    result <- table[table$network == network, ]
    readr::write_tsv(result, paste0(network, ".tsv"))
    message(sprintf("%s WGCNA fit and connectivity for all scanned powers", network))
    print(as.data.frame(result), row.names = FALSE)
  }
  readr::write_tsv(table, "soft_threshold_scan.tsv")

  first_power <- function(power, meets_cutoff) {
    power[which(meets_cutoff)][1L]
  }
  recommendations <- table |>
    dplyr::group_by(network) |>
    dplyr::summarize(
      fit_cutoff = fit_cutoff,
      first_power_above_cutoff = first_power(power, scale_free_r2 > fit_cutoff),
      first_power_above_cutoff_with_negative_slope = first_power(
        power, scale_free_r2 > fit_cutoff & slope < 0
      ),
      .groups = "drop"
    )
  readr::write_tsv(recommendations, "power_recommendations.tsv")

  colours <- c(signed = "#33689B", unsigned = "#CA602C")
  fit_plot <- ggplot2::ggplot(
    table, ggplot2::aes(x = power, y = scale_free_r2, colour = network)
  ) +
    ggplot2::geom_hline(yintercept = fit_cutoff, linetype = "dashed", colour = "grey45") +
    ggplot2::geom_line(linewidth = 0.65, na.rm = TRUE) +
    ggplot2::geom_point(size = 2, na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = colours) +
    ggplot2::labs(x = "Soft-thresholding power", y = expression("Scale-free topology " * R^2), colour = NULL) +
    ggplot2::theme_classic()
  ggplot2::ggsave("soft_threshold_fit.png", fit_plot, width = 7, height = 5, dpi = 150)

  connectivity <- dplyr::bind_rows(
    dplyr::transmute(table, network, power, metric = "Mean connectivity", connectivity = mean_k),
    dplyr::transmute(table, network, power, metric = "Median connectivity", connectivity = median_k)
  )
  connectivity_plot <- ggplot2::ggplot(
    connectivity, ggplot2::aes(x = power, y = connectivity, colour = network)
  ) +
    ggplot2::geom_line(linewidth = 0.65) +
    ggplot2::geom_point(size = 1.7) +
    ggplot2::facet_wrap(~ metric) +
    ggplot2::scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1e-6)) +
    ggplot2::scale_colour_manual(values = colours) +
    ggplot2::labs(x = "Soft-thresholding power", y = "Connectivity (pseudo-log scale)", colour = NULL) +
    ggplot2::theme_classic()
  ggplot2::ggsave("connectivity.png", connectivity_plot, width = 9, height = 5, dpi = 150)
}


scan_main <- function() {
  option <- optparse::make_option
  options <- list(
    option("--residuals", type = "character", help = "Localized donor-by-segment residual matrix in RDS format."),
    option("--block-size", type = "integer", default = 500L, help = "Number of segments per WGCNA block."),
    option("--threads", type = "integer", default = 1L, help = "Number of WGCNA worker processes."),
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
  if (is.na(args$block_size) || args$block_size < 1L ||
      is.na(args$threads) || args$threads < 1L) {
    stop("Block size and threads must be positive integers.", call. = FALSE)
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

  # pickSoftThreshold divides each block across workers and uses one correlation thread per worker.
  if (args$threads > 1L) {
    WGCNA::enableWGCNAThreads(args$threads)
  } else {
    WGCNA::disableWGCNAThreads()
  }
  table <- scan_connectivity(
    readRDS(filename), args$block_size, args$correlation, args$max_p_outliers, args$fit_cutoff
  )
  write_scan_results(table, args$fit_cutoff)
}

if (sys.nframe() == 0L) {
  scan_main()
}
