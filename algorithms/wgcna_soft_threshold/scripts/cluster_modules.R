#!/usr/bin/env Rscript

log_stage <- function(...) {
  message("[wgcna cluster] ", ...)
}

read_options <- function() {
  parser <- optparse::OptionParser(option_list = list(
    optparse::make_option("--residuals", type = "character"),
    optparse::make_option("--network", type = "character"),
    optparse::make_option("--power", type = "double"),
    optparse::make_option("--correlation", type = "character"),
    optparse::make_option("--max-p-outliers", type = "double"),
    optparse::make_option("--threads", type = "double"),
    optparse::make_option("--max-block-size", type = "double"),
    optparse::make_option("--min-module-size", type = "double"),
    optparse::make_option("--merge-cut-height", type = "double")
  ))
  args <- optparse::parse_args(parser, convert_hyphens_to_underscores = TRUE)
  required <- c(
    "residuals", "network", "power", "correlation", "max_p_outliers", "threads",
    "max_block_size", "min_module_size", "merge_cut_height"
  )
  missing <- setdiff(required, names(args))
  if (length(missing)) {
    flags <- paste0("--", gsub("_", "-", missing))
    stop("Missing required options: ", paste(flags, collapse = ", "), call. = FALSE)
  }
  if (!args$network %in% c("signed", "unsigned")) {
    stop("--network must be signed or unsigned.", call. = FALSE)
  }
  if (!args$correlation %in% c("pearson", "bicor")) {
    stop("--correlation must be pearson or bicor.", call. = FALSE)
  }
  if (!args$power %in% 1:30) {
    stop("--power must be an integer from 1 through 30.", call. = FALSE)
  }
  count_names <- c("threads", "max_block_size", "min_module_size")
  counts <- unlist(args[count_names], use.names = FALSE)
  if (any(!is.finite(counts)) || any(counts != trunc(counts)) ||
      any(counts < 1) || any(counts > .Machine$integer.max)) {
    stop("Thread count, block size, and module size must be positive integers.", call. = FALSE)
  }
  if (args$min_module_size < 2L || args$min_module_size > args$max_block_size) {
    stop("Use a minimum module size from two through the maximum block size.", call. = FALSE)
  }
  if (!is.finite(args$max_p_outliers) || args$max_p_outliers < 0 || args$max_p_outliers > 1) {
    stop("--max-p-outliers must be between 0 and 1.", call. = FALSE)
  }
  if (!is.finite(args$merge_cut_height) || args$merge_cut_height < 0 || args$merge_cut_height > 1) {
    stop("--merge-cut-height must be between 0 and 1.", call. = FALSE)
  }
  integer_names <- c("power", count_names)
  args[integer_names] <- lapply(args[integer_names], as.integer)
  args[required]
}

valid_ids <- function(ids) {
  !is.null(ids) && !anyNA(ids) && all(nzchar(ids)) && !anyDuplicated(ids)
}

read_residuals <- function(path, min_module_size) {
  if (grepl("^[[:alpha:]][[:alnum:]+.-]*://", path) ||
      !file.exists(path) || dir.exists(path) || file.access(path, 4L) != 0L) {
    stop("Localization error: --residuals must be a readable local RDS file.", call. = FALSE)
  }
  residuals <- readRDS(path)
  if (!is.matrix(residuals) || !is.numeric(residuals) ||
      nrow(residuals) < 4L || ncol(residuals) < min_module_size ||
      !valid_ids(rownames(residuals)) || !valid_ids(colnames(residuals)) || any(is.infinite(residuals))) {
    stop(paste(
      "Residuals must be a numeric donor-by-segment matrix with at least four donors,",
      "enough segments for the requested module size, unique IDs, and no infinite values."
    ), call. = FALSE)
  }
  log_stage("Check ", nrow(residuals), " donors and ", ncol(residuals), " segments.")
  checks <- WGCNA::goodSamplesGenes(residuals, verbose = 0)
  if (!checks$allOK) {
    stop(sprintf(
      "Clustering input failed WGCNA checks for %d donors and %d segments. Check missing values and variance before clustering.",
      sum(!checks$goodSamples), sum(!checks$goodGenes)
    ), call. = FALSE)
  }
  residuals
}

args <- read_options()
# blockwiseModules looks up bicor by name when it calculates module membership.
suppressPackageStartupMessages(library(WGCNA))
residuals <- read_residuals(args$residuals, args$min_module_size)

log_stage("Run WGCNA blockwise module detection for ", args$network, " power ", args$power, ".")
modules <- WGCNA::blockwiseModules(
  residuals,
  checkMissingData = FALSE,
  power = args$power,
  networkType = args$network,
  TOMType = args$network,
  corType = args$correlation,
  maxPOutliers = args$max_p_outliers,
  quickCor = 0,
  pearsonFallback = "individual",
  replaceMissingAdjacencies = TRUE,
  maxBlockSize = args$max_block_size,
  minModuleSize = args$min_module_size,
  mergeCutHeight = args$merge_cut_height,
  nThreads = args$threads,
  trapErrors = FALSE,
  verbose = 2
)

if (!identical(names(modules$colors), colnames(residuals))) {
  stop("WGCNA returned module assignments that do not match the input segment order.", call. = FALSE)
}
assignments <- tibble::tibble(segment_id = colnames(residuals), module = unname(modules$colors))
donors <- rownames(residuals)
eigengenes <- tibble::tibble(donor_id = donors)
if (!is.null(modules$MEs)) {
  if (!setequal(rownames(modules$MEs), donors) || nrow(modules$MEs) != length(donors)) {
    stop("WGCNA returned module eigengenes that do not match the input donors.", call. = FALSE)
  }
  eigengenes <- modules$MEs[donors, , drop = FALSE] |>
    tibble::as_tibble(rownames = "donor_id") |>
    dplyr::select(-dplyr::any_of("MEgrey"))
}

config <- args[setdiff(names(args), "residuals")]
config$tom_type <- args$network
config$replace_missing_adjacencies <- TRUE
config$wgcna_version <- as.character(utils::packageVersion("WGCNA"))
saveRDS(list(modules = modules, config = config), "wgcna_modules.rds")
readr::write_tsv(assignments, "module_assignments.tsv")
readr::write_tsv(eigengenes, "module_eigengenes.tsv")
module_count <- length(setdiff(unique(assignments$module), "grey"))
log_stage("Saved ", module_count, " modules and ", sum(assignments$module == "grey"), " unassigned segments.")
