suppressPackageStartupMessages(library(dplyr))

log_step <- function(...) message("[phecode-cv] ", ...)

read_columns <- function(path, label, sep, threads, columns = NULL, ...) {
  # fread can return partial rows after a warning. Stop without printing input rows.
  failed <- function(condition) {
    stop("Could not read a complete input table: ", label,
         ". Check delimiters, quoting, compression, and row widths.", call. = FALSE)
  }
  tryCatch(
    data.table::fread(
      file = path, sep = sep, header = TRUE, data.table = FALSE,
      check.names = FALSE, strip.white = FALSE, showProgress = FALSE,
      na.strings = c("", "NA", "."), nThread = threads,
      select = columns, ...
    ),
    warning = failed, error = failed
  )
}

read_header <- function(path, label, sep, threads) {
  header <- names(read_columns(path, label, sep, threads, nrows = 0L))
  if (anyDuplicated(header) || any(!nzchar(trimws(header)))) {
    stop(label, " must have unique, nonempty column names.", call. = FALSE)
  }
  header
}

read_fields <- function(path, label, columns, threads) {
  header <- read_header(path, label, "auto", threads)
  absent <- setdiff(columns, header)
  if (length(absent)) {
    stop(label, " is missing columns: ", paste(absent, collapse = ", "), call. = FALSE)
  }
  read_columns(path, label, "auto", threads, columns, colClasses = "character")
}

check_ids <- function(ids, label) {
  if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
    stop(label, " must contain unique, nonempty IDs.", call. = FALSE)
  }
}

parse_flags <- function(values, column) {
  flags <- na_if(trimws(values), "")
  if (any(!is.na(flags) & !flags %in% c("0", "1"))) {
    stop("Phenotype column ", column, " must contain 0, 1, or missing values.", call. = FALSE)
  }
  as.integer(flags)
}

match_cohort <- function(samples, settings, exclusion_codes) {
  cov_columns <- c(settings$covariate_id_column, settings$age_column, settings$sex_column)
  covariates <- read_fields(
    settings$covariates, "Covariate table", unique(c(cov_columns, settings$group_column)),
    settings$threads
  )
  phenotype <- read_fields(
    settings$phenotypes, "Phenotype table",
    c(settings$phenotype_id_column, settings$phecode, exclusion_codes), settings$threads
  )

  cov_ids <- covariates[[settings$covariate_id_column]]
  phenotype_ids <- phenotype[[settings$phenotype_id_column]]
  check_ids(cov_ids, "Covariate ID column")
  check_ids(phenotype_ids, "Phenotype ID column")

  cov_rows <- match(samples, cov_ids)
  phenotype_rows <- match(samples, phenotype_ids)
  target <- parse_flags(phenotype[[settings$phecode]], settings$phecode)[phenotype_rows]
  excluded_control <- rep(FALSE, length(samples))
  for (code in exclusion_codes) {
    flag <- parse_flags(phenotype[[code]], code)[phenotype_rows]
    excluded_control <- excluded_control | (flag %in% 1L)
  }

  raw_age <- na_if(trimws(covariates[[settings$age_column]][cov_rows]), "")
  # ANALYSIS_OK[warning-suppression]: the next check rejects invalid age cells without printing them.
  age <- suppressWarnings(as.numeric(raw_age))
  if (any(!is.na(raw_age) & (!is.finite(age) | age < 0))) {
    stop("The age column must contain nonnegative ages in years or missing values.", call. = FALSE)
  }
  sex <- na_if(trimws(covariates[[settings$sex_column]][cov_rows]), "")
  group_ids <- samples
  if (!is.null(settings$group_column)) {
    group_ids <- covariates[[settings$group_column]][cov_rows]
    group_ids[!is.na(group_ids) & !nzchar(trimws(group_ids))] <- NA_character_
  }

  tibble(sample_id = samples, group_id = group_ids, age = age, sex = sex) |>
    mutate(
      case = case_when(
        is.na(phenotype_rows) ~ NA_integer_,
        target == 1L ~ 1L,
        settings$phenotype_encoding == "binary" & is.na(target) ~ NA_integer_,
        excluded_control ~ NA_integer_,
        TRUE ~ 0L
      ),
      status = case_when(
        is.na(phenotype_rows) ~ "no_phenotype_row",
        settings$phenotype_encoding == "binary" & is.na(target) ~ "missing_target_label",
        is.na(case) ~ "control_exclusion",
        is.na(cov_rows) ~ "no_covariate_row",
        is.na(age) | is.na(sex) ~ "missing_age_or_sex",
        is.na(group_id) ~ "missing_group",
        TRUE ~ "kept"
      )
    )
}

read_methylation <- function(path, metadata, sample_ids, threads, clip) {
  coordinate_roles <- c("chromosome", "start", "end")
  coordinates <- setNames(head(metadata, length(coordinate_roles)), coordinate_roles)
  bed <- read_columns(
    path, "Methylation BED", "\t", threads, c(metadata, sample_ids),
    colClasses = list(character = c(coordinates[["chromosome"]], setdiff(metadata, coordinates)),
                      numeric = sample_ids), quote = ""
  )
  minimum_bed_rows <- 2L
  if (nrow(bed) < minimum_bed_rows) {
    stop("The methylation BED must contain at least two rows.", call. = FALSE)
  }
  chromosome <- bed[[coordinates[["chromosome"]]]]
  start <- bed[[coordinates[["start"]]]]
  end <- bed[[coordinates[["end"]]]]
  if (!is.numeric(start) || !is.numeric(end) || anyNA(chromosome) ||
      any(!nzchar(chromosome)) || any(!is.finite(start) | !is.finite(end)) ||
      any(start < 0 | end <= start | start != floor(start) | end != floor(end)) ||
      anyDuplicated(bed[coordinates])) {
    stop("The BED must contain unique, valid chromosome, start, and end coordinates.", call. = FALSE)
  }

  coordinate_id <- paste0(chromosome, ":", start, "-", end)
  region_id <- coordinate_id
  if ("phenotype_id" %in% metadata) {
    region_id <- coalesce(na_if(bed$phenotype_id, ""), coordinate_id)
  }
  regions <- tibble(region_id = region_id, chromosome = chromosome, start = start, end = end)

  for (sample_id in sample_ids) {
    beta <- bed[[sample_id]]
    if (!is.numeric(beta) || any(!is.na(beta) & (!is.finite(beta) | beta < 0 | beta > 1))) {
      stop("BED sample columns must contain beta values from 0 to 1 or missing values.", call. = FALSE)
    }
    beta <- pmin(pmax(beta, clip), 1 - clip)
    bed[[sample_id]] <- log2(beta / (1 - beta))
  }
  list(values = as.matrix(bed[sample_ids]), regions = regions)
}

option <- function(name, ...) {
  optparse::make_option(paste0("--", name), dest = gsub("-", "_", name), ...)
}

parse_settings <- function() {
  parser <- optparse::OptionParser(option_list = list(
    option("bed", help = "Native, headered MethBat BED or BED.gz"),
    option("covariates", help = "One-row-per-sample covariate table"),
    option("phenotypes", help = "One-row-per-person wide PhecodeX table"),
    option("phecode", help = "Exact PhecodeX column to model"),
    option("phenotype-encoding", default = "binary", help = "binary or sparse [default %default]"),
    option("covariate-id-column", default = "sample_id"),
    option("phenotype-id-column", default = "person_id"),
    option("age-column", default = "age_at_cdr"),
    option("sex-column", default = "sex_at_birth"),
    option("group-column", type = "character"),
    option("control-exclusions-file", type = "character", help = "One PhecodeX column name per line"),
    option("folds", type = "integer", default = 5L),
    option("seed", type = "integer", default = 123L),
    option("max-segments", type = "integer", default = 50000L),
    option("report-age-bands", action = "store_true", default = FALSE,
           help = "Also report age-band metrics"),
    option("bed-metadata-columns", type = "integer", default = 4L),
    option("threads", type = "integer", default = 1L),
    option("out-dir", default = ".")
  ))
  settings <- optparse::parse_args(parser)
  for (parameter in c("bed", "covariates", "phenotypes", "phecode")) {
    if (is.null(settings[[parameter]]) || !nzchar(settings[[parameter]])) {
      stop("Supply --", parameter, ".", call. = FALSE)
    }
  }
  if (!grepl("^[A-Z]{2}_[0-9]{3}(\\.[0-9]{1,3})?$", settings$phecode)) {
    stop("Supply a PhecodeX column name such as EM_202.2.", call. = FALSE)
  }
  if (!settings$phenotype_encoding %in% c("binary", "sparse")) {
    stop("--phenotype-encoding must be binary or sparse.", call. = FALSE)
  }
  limits <- c(folds = 3L, seed = 0L, max_segments = 2L, bed_metadata_columns = 3L, threads = 1L)
  for (parameter in names(limits)) {
    value <- settings[[parameter]]
    if (is.na(value) || value < limits[[parameter]]) {
      stop("--", gsub("_", "-", parameter), " must be at least ", limits[[parameter]], ".", call. = FALSE)
    }
  }
  settings
}

main <- function(settings) {
  fixed_inputs <- c(settings$bed, settings$covariates, settings$phenotypes, settings$control_exclusions_file)
  if (any(grepl("://", fixed_inputs, fixed = TRUE)) ||
      any(!file.exists(fixed_inputs) | dir.exists(fixed_inputs) | file.access(fixed_inputs, 4L) != 0L)) {
    stop("localization error: all input files must be readable local files.", call. = FALSE)
  }

  data.table::setDTthreads(settings$threads)
  beta_clip <- 0.005
  age_breaks <- c(40, 50, 60, 70)
  exclusion_codes <- character()
  if (!is.null(settings$control_exclusions_file)) {
    exclusion_codes <- readLines(settings$control_exclusions_file, warn = FALSE)
    if (any(!grepl("^[A-Z]{2}_[0-9]{3}(\\.[0-9]{1,3})?$", exclusion_codes)) ||
        anyDuplicated(exclusion_codes) || settings$phecode %in% exclusion_codes) {
      stop("Control exclusions must be unique PhecodeX codes distinct from the target.", call. = FALSE)
    }
  }
  if (settings$phecode == settings$phenotype_id_column ||
      settings$phenotype_id_column %in% exclusion_codes) {
    stop("The phenotype ID column must be distinct from phenotype flags.", call. = FALSE)
  }

  log_step("Match BED sample IDs to covariates and phenotypes for ", settings$phecode, ".")
  header <- read_header(settings$bed, "Methylation BED", "\t", settings$threads)
  if (length(header) <= settings$bed_metadata_columns) {
    stop("The BED has no sample columns after the metadata columns.", call. = FALSE)
  }
  metadata <- head(header, settings$bed_metadata_columns)
  samples <- setdiff(header, metadata)
  matched <- match_cohort(samples, settings, exclusion_codes)
  counts <- matched |> count(status, case, name = "n")
  cohort <- matched |> filter(status == "kept")
  log_step("Kept ", nrow(cohort), " of ", length(samples), " BED samples.")
  if (!nrow(cohort)) stop("No eligible BED samples remain after matching.", call. = FALSE)

  log_step("Read the BED beta values and convert them to M-values.")
  methylation <- read_methylation(settings$bed, metadata, cohort$sample_id, settings$threads, beta_clip)
  results <- run_models(
    methylation$values, cohort, settings$folds, settings$seed, settings$max_segments,
    settings$threads, age_breaks = age_breaks, report_age_bands = settings$report_age_bands
  )
  region_fits <- results$region_coefficients
  results$region_coefficients <- bind_cols(
    select(region_fits, fold, lambda),
    methylation$regions[region_fits$region_index, , drop = FALSE],
    select(region_fits, coefficient)
  )

  log_step("Write paired predictions, metrics, and region coefficients.")
  if (!dir.exists(settings$out_dir) && !dir.create(settings$out_dir, recursive = TRUE)) {
    stop("Cannot create the output directory.", call. = FALSE)
  }
  parameters <- tibble(
    parameter = c("phecode", "phenotype_encoding", "control_exclusion_phecodes", "group_column",
                  "covariate_id_column", "phenotype_id_column", "age_column", "sex_column",
                  "folds", "seed", "max_segments", "report_age_bands", "age_band_breaks",
                  "bed_metadata_columns",
                  "beta_clip", "threads", "r_version", "glmnet_version"),
    value = c(settings$phecode, settings$phenotype_encoding, paste(exclusion_codes, collapse = ","),
              if (is.null(settings$group_column)) settings$covariate_id_column else settings$group_column,
              settings$covariate_id_column, settings$phenotype_id_column, settings$age_column,
              settings$sex_column,
              settings$folds, settings$seed, settings$max_segments, settings$report_age_bands,
              if (settings$report_age_bands) paste(age_breaks, collapse = ",") else "",
              settings$bed_metadata_columns, beta_clip, settings$threads, as.character(getRversion()),
              as.character(utils::packageVersion("glmnet")))
  )
  tables <- c(list(cohort_counts = counts, run_parameters = parameters), results)
  for (name in names(tables)) {
    data.table::fwrite(tables[[name]], file.path(settings$out_dir, paste0(name, ".tsv")),
                       sep = "\t", na = "NA")
  }
  log_step("Outputs complete.")
}

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- gsub("~+~", " ", sub("^--file=", "", script_arg), fixed = TRUE)
script_dir <- dirname(normalizePath(script_path, mustWork = TRUE))
source(file.path(script_dir, "phecode_cv_models.R"))
main(parse_settings())
