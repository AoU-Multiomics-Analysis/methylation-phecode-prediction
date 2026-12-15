#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(dplyr))

check_local_file <- function(path, label) {
  if (is.null(path) || !nzchar(path)) {
    stop(label, " is required.", call. = FALSE)
  }
  if (grepl("^[[:alpha:]][[:alnum:]+.-]*://", path)) {
    stop("Localization error for ", label, ": ", path, call. = FALSE)
  }
  if (dir.exists(path) || file.access(path, mode = 4L) != 0L) {
    stop("Cannot read ", label, ": ", path, call. = FALSE)
  }
}

check_ids <- function(ids, size, label) {
  if (length(ids) != size || anyNA(ids) || any(!nzchar(trimws(ids))) ||
      any(grepl("[\t\r\n]", ids)) || anyDuplicated(ids)) {
    stop(label, " must be present, nonempty, and unique.", call. = FALSE)
  }
}

read_tsv <- function(label, ...) {
  withCallingHandlers(
    data.table::fread(..., sep = "\t", header = TRUE, check.names = FALSE,
                     strip.white = FALSE),
    warning = function(warning) {
      stop("Could not read every ", label, " row: ", conditionMessage(warning), call. = FALSE)
    }
  )
}

read_bed <- function(path) {
  compressed <- grepl("\\.(gz|bgz|bgzf)$", path, ignore.case = TRUE)
  connection <- if (compressed) gzfile(path, open = "rt") else file(path, open = "rt")
  header_line <- tryCatch(readLines(connection, n = 1L, warn = FALSE),
                          finally = close(connection))
  if (!length(header_line)) {
    stop("The methylation BED is empty.", call. = FALSE)
  }
  fields <- strsplit(header_line, "\t", fixed = TRUE)[[1L]]
  bed_fields <- c("#chr", "start", "end", "phenotype_id")
  if (length(fields) < 5L || !identical(fields[1:4], bed_fields) ||
      endsWith(header_line, "\t")) {
    stop("Expected #chr, start, end, phenotype_id, and donor columns in the BED header.",
         call. = FALSE)
  }
  donors <- fields[-seq_along(bed_fields)]
  check_ids(fields, length(fields), "BED column names")
  donor_columns <- seq.int(5L, length(fields))
  if (compressed) {
    decoded <- tempfile("methylation-bed-", tmpdir = ".")
    on.exit(unlink(decoded))
    status <- system2("gzip", c("-dc", "--", shQuote(path)), stdout = decoded)
    if (status != 0L) {
      stop("Could not decompress the methylation BED.", call. = FALSE)
    }
    path <- decoded
  }
  bed <- read_tsv("methylation BED", file = path, quote = "",
                  na.strings = c("NA", ".", ""), select = c(4L, donor_columns),
                  colClasses = list(character = 4L, numeric = donor_columns))
  segments <- bed[["phenotype_id"]]
  numeric_donors <- vapply(bed[, -1L, with = FALSE], is.numeric, logical(1))
  if (!identical(names(bed), c("phenotype_id", donors)) || !all(numeric_donors)) {
    stop("Each donor column must contain only numeric values or missing values.",
         call. = FALSE)
  }
  values <- t(as.matrix(bed[, -1L, with = FALSE]))
  dimnames(values) <- list(donors, segments)
  values
}

read_methylation <- function(path) {
  message("Reading methylation values.")
  values <- if (grepl("\\.rds$", path, ignore.case = TRUE)) readRDS(path) else read_bed(path)
  if (!is.matrix(values) || !is.numeric(values) || nrow(values) < 3L || ncol(values) < 3L) {
    stop("Expected a numeric donor-by-segment matrix with at least three donors and three segments.",
         call. = FALSE)
  }
  check_ids(rownames(values), nrow(values), "Methylation donor IDs")
  check_ids(colnames(values), ncol(values), "Methylation segment IDs")
  values
}

build_design <- function(path, donors, id_column, covariate_columns, categorical_columns) {
  message("Matching covariates to the methylation donor IDs.")
  covariates <- read_tsv("covariate table", file = path, colClasses = "character",
                         na.strings = NULL)
  check_ids(names(covariates), ncol(covariates), "Covariate table column names")
  absent <- setdiff(c(id_column, covariate_columns), names(covariates))
  if (length(absent)) {
    stop("Missing columns in the covariate table: ", paste(absent, collapse = ", "),
         call. = FALSE)
  }
  use_all_covariates <- !length(covariate_columns)
  if (use_all_covariates) {
    covariate_columns <- setdiff(names(covariates), id_column)
  }
  if (!length(covariate_columns)) {
    stop("The covariate table must contain at least one column other than the donor ID.",
         call. = FALSE)
  }
  if (!all(categorical_columns %in% covariate_columns)) {
    stop("Each categorical covariate must be included in the covariate model.", call. = FALSE)
  }
  mode <- if (use_all_covariates) "all non-ID columns" else "the requested columns"
  message("Use ", mode, " for covariate adjustment (",
          paste(covariate_columns, collapse = ", "), ").")

  donor_ids <- covariates[[id_column]]
  check_ids(donor_ids, nrow(covariates), "Covariate table donor IDs")
  donor_rows <- match(donors, donor_ids)
  if (anyNA(donor_rows)) {
    stop(sum(is.na(donor_rows)), " methylation donors have no row in the covariate table.",
         call. = FALSE)
  }
  selected <- as_tibble(covariates[donor_rows, ..covariate_columns])
  selected <- selected |>
    mutate(across(everything(), function(values) {
      name <- cur_column()
      if (anyNA(values) || any(trimws(values) %in% c("", ".", "NA"))) {
        stop("Missing value in covariate ", name, ".", call. = FALSE)
      }
      if (name %in% categorical_columns) {
        return(factor(values))
      }
      numeric_values <- suppressWarnings(as.numeric(values))
      if (all(!is.na(numeric_values) | is.nan(numeric_values))) {
        if (any(!is.finite(numeric_values))) {
          stop("Nonfinite value in covariate ", name, ".", call. = FALSE)
        }
        return(numeric_values)
      }
      factor(values)
    }))
  constant <- names(selected)[vapply(selected, n_distinct, integer(1)) < 2L]
  if (length(constant)) {
    stop("Constant covariates: ", paste(constant, collapse = ", "), call. = FALSE)
  }
  design <- stats::model.matrix(~ ., data = selected)
  if (ncol(design) >= nrow(design)) {
    stop("The covariate model leaves no residual degrees of freedom.", call. = FALSE)
  }
  message(nrow(design), " donors and ", ncol(design) - 1L, " covariate model terms.")
  design
}

residualize <- function(values, design, block_size) {
  common_qr <- qr(design)
  if (common_qr$rank != ncol(design)) {
    stop("The covariate model is rank deficient.", call. = FALSE)
  }
  n_segments <- ncol(values)
  n_donors <- nrow(values)
  segment_ids <- colnames(values)
  observed_counts <- integer(n_segments)
  residual_sds <- numeric(n_segments)
  chunk_size <- min(block_size, 512L)
  for (start in seq.int(1L, n_segments, by = chunk_size)) {
    indices <- seq.int(start, min(start + chunk_size - 1L, n_segments))
    block <- values[, indices, drop = FALSE]
    if (any(is.infinite(block)) || any(is.nan(block))) {
      stop("Nonfinite methylation value in segment block at column ", start, ".", call. = FALSE)
    }
    observed <- !is.na(block)
    n_observed <- colSums(observed)
    fit_failed <- n_observed <= ncol(design)
    if (any(fit_failed)) {
      stop("Too few observed donors to fit segment ", colnames(block)[which(fit_failed)[1L]],
           ".", call. = FALSE)
    }
    fitted <- block
    complete <- n_observed == n_donors
    if (any(complete)) {
      fitted[, complete] <- qr.resid(common_qr, block[, complete, drop = FALSE])
    }
    for (column in which(!complete)) {
      keep <- observed[, column]
      segment_qr <- qr(design[keep, , drop = FALSE])
      if (segment_qr$rank != ncol(design)) {
        stop("Covariate model is rank deficient for segment ", colnames(block)[column], ".",
             call. = FALSE)
      }
      fitted[keep, column] <- qr.resid(segment_qr, block[keep, column])
    }
    input_sds <- apply(block, 2L, stats::sd, na.rm = TRUE)
    fit_sds <- apply(fitted, 2L, stats::sd, na.rm = TRUE)
    zero_tolerance <- .Machine$double.eps * n_donors * input_sds
    invalid <- !is.finite(input_sds) | input_sds <= 0 |
      !is.finite(fit_sds) | fit_sds <= zero_tolerance
    if (any(invalid)) {
      stop("Undefined or zero residual variation for segment ",
           colnames(block)[which(invalid)[1L]], ".", call. = FALSE)
    }
    values[, indices] <- fitted
    observed_counts[indices] <- n_observed
    residual_sds[indices] <- fit_sds
  }
  list(values = values, qc = tibble::tibble(
    phenotype_id = segment_ids,
    n_observed = observed_counts,
    n_missing = n_donors - observed_counts,
    residual_sd = residual_sds
  ))
}

option_list <- list(
  optparse::make_option("--methylation", type = "character"),
  optparse::make_option("--covariates", type = "character"),
  optparse::make_option("--donor-id-column", type = "character"),
  optparse::make_option("--covariate-columns", type = "character"),
  optparse::make_option("--categorical-columns", type = "character"),
  optparse::make_option("--block-size", type = "integer")
)
args <- optparse::parse_args(optparse::OptionParser(option_list = option_list),
                             convert_hyphens_to_underscores = TRUE)

check_local_file(args$methylation, "methylation input")
check_local_file(args$covariates, "covariates input")
check_local_file(args$covariate_columns, "covariate column list")
check_local_file(args$categorical_columns, "categorical column list")
if (is.null(args$donor_id_column) || !nzchar(trimws(args$donor_id_column))) {
  stop("--donor-id-column is required.", call. = FALSE)
}
if (is.null(args$block_size) || is.na(args$block_size) || args$block_size < 1L) {
  stop("--block-size must be a positive integer.", call. = FALSE)
}
covariate_columns <- readLines(args$covariate_columns, warn = FALSE)
categorical_columns <- readLines(args$categorical_columns, warn = FALSE)
if (identical(covariate_columns, "")) {
  covariate_columns <- character()
}
if (identical(categorical_columns, "")) {
  categorical_columns <- character()
}
check_ids(covariate_columns, length(covariate_columns), "Requested covariates")
check_ids(categorical_columns, length(categorical_columns), "Requested categorical covariates")
if (args$donor_id_column %in% covariate_columns) {
  stop("Omit the donor ID column from the requested covariates.", call. = FALSE)
}

methylation <- read_methylation(args$methylation)
design <- build_design(args$covariates, rownames(methylation), args$donor_id_column,
                       covariate_columns, categorical_columns)
message("Fitting ", ncol(methylation), " segments with an intercept and the requested covariates.")
result <- residualize(methylation, design, args$block_size)
rm(methylation)
saveRDS(result$values, "residuals.rds", compress = FALSE)
readr::write_tsv(result$qc, "residualization_qc.tsv")
message("Wrote residuals for ", ncol(result$values), " segments. ",
        sum(result$qc$n_missing), " missing methylation values remain missing.")
