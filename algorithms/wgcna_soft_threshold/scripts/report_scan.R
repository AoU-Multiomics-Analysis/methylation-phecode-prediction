#!/usr/bin/env Rscript

read_scan_table <- function(filename, network) {
  if (is.null(filename) || !nzchar(filename)) {
    stop("A scan table is required for the ", network, " network.", call. = FALSE)
  }
  if (grepl("^[[:alpha:]][[:alnum:]+.-]*://", filename) ||
      dir.exists(filename) || file.access(filename, 4L) != 0L) {
    stop("Localization error: ", network, " scan table is not a readable local file: ",
         filename, call. = FALSE)
  }

  table <- readr::read_tsv(
    filename,
    col_types = readr::cols(
      network = readr::col_character(), power = readr::col_integer(),
      .default = readr::col_double()
    ),
    name_repair = "minimal",
    show_col_types = FALSE
  )
  readr::stop_for_problems(table)
  expected_columns <- c(
    "network", "power", "scale_free_r2", "slope", "truncated_r2",
    "mean_k", "median_k", "max_k", "median_k_per_neighbor"
  )
  if (!identical(names(table), expected_columns) ||
      !identical(table$power, seq_len(30L)) ||
      anyNA(table$network) || any(table$network != network)) {
    stop("Expected the ", network, " scan table with powers 1 through 30 in order.",
         call. = FALSE)
  }
  table
}

write_scan_report <- function(table, fit_cutoff) {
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

report_main <- function() {
  option <- optparse::make_option
  options <- list(
    option("--signed", type = "character", help = "Localized signed network scan table."),
    option("--unsigned", type = "character", help = "Localized unsigned network scan table."),
    option("--fit-cutoff", type = "double", default = 0.80, help = "Scale-free fit cutoff for the recommendation table.")
  )
  args <- optparse::parse_args(optparse::OptionParser(option_list = options), convert_hyphens_to_underscores = TRUE)
  if (!is.finite(args$fit_cutoff) || args$fit_cutoff <= 0 || args$fit_cutoff >= 1) {
    stop("--fit-cutoff must be greater than zero and less than one.", call. = FALSE)
  }

  message("Read the signed and unsigned scan tables.")
  table <- dplyr::bind_rows(
    read_scan_table(args$signed, "signed"),
    read_scan_table(args$unsigned, "unsigned")
  )
  write_scan_report(table, args$fit_cutoff)
  message("Wrote the combined scan table, power recommendations and plots.")
}

if (sys.nframe() == 0L) {
  report_main()
}
