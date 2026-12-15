#!/usr/bin/env Rscript

gather_connectivity <- function(paths) {
  if (!length(paths) || any(!nzchar(paths))) {
    stop("The shard list must contain one path per line.")
  }
  invalid <- grepl("^[[:alpha:]][[:alnum:]+.-]*://", paths) | file.access(paths, 4L) != 0L
  if (any(invalid)) {
    stop("Localization error: connectivity shard is not a readable local file: ", paths[which(invalid)[1L]])
  }

  networks <- c("signed", "unsigned")
  shared_fields <- c("n_donors", "n_segments", "block_size", "powers", "correlation", "max_p_outliers")
  evaluated_pairs <- 0
  missing_pairs <- 0
  for (index in seq_along(paths)) {
    shard <- readRDS(paths[[index]])
    if (!is.list(shard) || !all(c(shared_fields, "block_index", "first_segment", "degrees",
                                  "evaluated_pairs", "missing_pairs") %in% names(shard))) {
      stop("Invalid connectivity shard: ", paths[[index]])
    }
    if (index == 1L) {
      metadata <- shard[shared_fields]
      n_segments <- metadata$n_segments
      n_blocks <- ceiling(n_segments / metadata$block_size)
      if (!identical(metadata$powers, seq_len(30L)) || length(paths) != n_blocks) {
        stop("Expected a complete set of connectivity shards for powers 1 through 30.")
      }
      seen <- rep(FALSE, n_blocks)
      degrees <- setNames(lapply(networks, function(network) {
        matrix(0, n_segments, length(metadata$powers))
      }), networks)
    }
    if (!identical(metadata, shard[shared_fields])) {
      stop("Connectivity shards have inconsistent scan settings: ", paths[[index]])
    }

    block_number <- shard$block_index + 1L
    if (block_number < 1L || block_number > n_blocks || block_number != floor(block_number) ||
        seen[[block_number]]) {
      stop("Invalid or repeated connectivity block index: ", shard$block_index)
    }
    first_segment <- shard$block_index * metadata$block_size + 1L
    if (shard$first_segment != first_segment || !identical(names(shard$degrees), networks)) {
      stop("Connectivity shard has invalid segment positions or network types: ", paths[[index]])
    }
    segments <- seq.int(first_segment, n_segments)
    for (network in networks) {
      contribution <- shard$degrees[[network]]
      if (!is.numeric(contribution) ||
          !identical(dim(contribution), c(length(segments), length(metadata$powers))) ||
          any(!is.finite(contribution) | contribution < 0)) {
        stop("Invalid connectivity values for ", network, " in ", paths[[index]])
      }
      degrees[[network]][segments, ] <- degrees[[network]][segments, , drop = FALSE] + contribution
    }
    if (!is.finite(shard$evaluated_pairs) || !is.finite(shard$missing_pairs) ||
        shard$missing_pairs < 0 || shard$missing_pairs > shard$evaluated_pairs) {
      stop("Invalid segment pair counts in ", paths[[index]])
    }
    evaluated_pairs <- evaluated_pairs + shard$evaluated_pairs
    missing_pairs <- missing_pairs + shard$missing_pairs
    seen[[block_number]] <- TRUE
  }
  if (!all(seen) || evaluated_pairs != choose(n_segments, 2L)) {
    stop("Connectivity shards do not cover all segment pairs exactly once.")
  }
  message(sprintf(
    "Gathered %d shards for %d segments and %d donors. %.0f of %.0f pairs had undefined correlations.",
    length(paths), n_segments, metadata$n_donors, missing_pairs, evaluated_pairs
  ))
  list(degrees = degrees, powers = metadata$powers)
}

fit_connectivity <- function(k, network, power) {
  unavailable <- c(scale_free_r2 = NA_real_, slope = NA_real_, truncated_r2 = NA_real_)
  bounds <- range(k)
  if (bounds[[1L]] == bounds[[2L]] ||
      any(diff(seq(bounds[[1L]], bounds[[2L]], length.out = 11L)) <= 0) ||
      bounds[[2L]] < 10 * .Machine$double.xmin) {
    message(sprintf("Fit unavailable for %s power %d. Connectivity is constant or too small to fit.", network, power))
    return(unavailable)
  }
  tryCatch({
    fit <- WGCNA::scaleFreeFitIndex(k, nBreaks = 10L, removeFirst = FALSE)
    result <- c(
      scale_free_r2 = fit$Rsquared.SFT,
      slope = fit$slope.SFT,
      truncated_r2 = fit$truncatedExponentialAdjRsquared
    )
    result[!is.finite(result)] <- NA_real_
    result
  }, error = function(error) {
    message(sprintf("Fit unavailable for %s power %d. %s", network, power, conditionMessage(error)))
    unavailable
  })
}

summarize_connectivity <- function(gathered) {
  tables <- lapply(names(gathered$degrees), function(network) {
    degrees <- gathered$degrees[[network]]
    fits <- t(vapply(gathered$powers, function(power) {
      fit_connectivity(degrees[, power], network, power)
    }, c(scale_free_r2 = 0, slope = 0, truncated_r2 = 0)))
    stats <- vapply(gathered$powers, function(power) {
      k <- degrees[, power]
      c(mean_k = mean(k), median_k = stats::median(k), max_k = max(k))
    }, c(mean_k = 0, median_k = 0, max_k = 0))
    tibble::tibble(
      network = network,
      power = gathered$powers,
      scale_free_r2 = fits[, "scale_free_r2"],
      slope = fits[, "slope"],
      truncated_r2 = fits[, "truncated_r2"],
      mean_k = stats["mean_k", ],
      median_k = stats["median_k", ],
      max_k = stats["max_k", ],
      median_k_per_neighbor = median_k / (nrow(degrees) - 1L)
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

summarize_main <- function() {
  option <- optparse::make_option
  options <- list(
    option("--shard-list", type = "character", help = "Localized newline-delimited list of connectivity RDS files."),
    option("--fit-cutoff", type = "double", default = 0.80, help = "Scale-free fit cutoff for the recommendation table.")
  )
  args <- optparse::parse_args(optparse::OptionParser(option_list = options), convert_hyphens_to_underscores = TRUE)
  if (is.null(args$shard_list) || !nzchar(args$shard_list)) {
    stop("--shard-list is required.")
  }
  if (grepl("^[[:alpha:]][[:alnum:]+.-]*://", args$shard_list) || file.access(args$shard_list, 4L) != 0L) {
    stop("Localization error: shard list is not a readable local file: ", args$shard_list)
  }
  if (!is.finite(args$fit_cutoff) || args$fit_cutoff <= 0 || args$fit_cutoff >= 1) {
    stop("--fit-cutoff must be greater than zero and less than one.")
  }
  gathered <- gather_connectivity(readLines(args$shard_list, warn = FALSE))
  write_scan_results(summarize_connectivity(gathered), args$fit_cutoff)
}

if (sys.nframe() == 0L) {
  summarize_main()
}
