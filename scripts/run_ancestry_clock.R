#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(dplyr))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
script_dir <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE), mustWork = TRUE))
for (module in c("ancestry_cohort.R", "ancestry_fit.R", "ancestry_metrics.R")) {
  source(file.path(script_dir, module))
}

option <- function(name, type = "character", ...) {
  optparse::make_option(paste0("--", name), dest = gsub("-", "_", name), type = type, ...)
}

parse_options <- function(stage, argv) {
  shared <- list(option("threads", "integer", default = 2L))
  seed <- option("seed", "integer", default = 123L)
  stage_options <- switch(stage,
    prepare = list(
      option("bed"), option("covariates"), option("cell-fractions"),
      option("cell-id-column", default = "donor_id"),
      option("sample-id-column", default = "sample_id"), option("donor-column"),
      option("age-column", default = "age_at_cdr"), option("ancestry-column", default = "population"),
      option("ancestries-file"), option("categorical-file"), option("numeric-file"),
      option("test-fraction", "double", default = 0.2), option("folds", "integer", default = 5L),
      option("balance-training", "logical", action = "store_true", default = FALSE), seed
    ),
    train = list(option("training-data"), option("alpha", "double", default = 0.5),
                 option("max-segments", "integer")),
    validate = list(option("heldout-data"), option("models-file"),
                    option("bootstrap-reps", "integer", default = 1000L), seed),
    stop("Use prepare, train or validate as the first argument.")
  )
  opt <- optparse::parse_args(optparse::OptionParser(option_list = c(shared, stage_options)),
                              args = argv)
  required <- switch(stage, prepare = c("bed", "covariates", "categorical_file"),
                     train = "training_data", validate = c("heldout_data", "models_file"))
  if (!all(required %in% names(opt))) stop("Missing input. Required: ", paste(required, collapse = ", "))
  paths <- c(required, intersect(c("numeric_file", "ancestries_file", "cell_fractions"), names(opt)))
  for (k in paths) check_local(opt[[k]])
  if (opt$threads < 1L || (!is.null(opt$seed) && opt$seed < 0L)) stop("Invalid threads or seed.")
  data.table::setDTthreads(opt$threads)
  opt
}

check_local <- function(paths) {
  if (any(grepl("://", paths, fixed = TRUE)) || any(file.access(paths, 4L) != 0L) ||
      any(dir.exists(paths))) stop("Input localization error. Expected readable local files.")
}

write_tsv_file <- function(x, path) {
  data.table::fwrite(x, file = path, sep = "\t", na = "NA", quote = "auto")
}

read_partition <- function(path, split) {
  part <- readRDS(path)
  stopifnot(length(part$split_id) == 1L, nrow(part$meta) > 0L, all(part$meta$split == split),
            !anyDuplicated(part$meta$sample_id), identical(colnames(part$m), part$meta$sample_id),
            nrow(part$adjust) == nrow(part$meta))
  part
}

train_clock <- function(opt) {
  part <- read_partition(opt$training_data, "train")
  label <- unique(part$meta$ancestry)
  stopifnot(length(label) == 1L, part$index > 0L, !anyNA(part$meta$fold))
  message("[clock] Fitting source ", part$index, " on ", nrow(part$meta), " samples.")
  fit <- fit_clock(part$m, part$meta$observed_age, part$adjust, part$categorical,
                   part$meta$fold, opt$alpha, opt$max_segments)
  model <- fit$model
  model$train_ancestry <- label
  model$n_train <- nrow(part$meta)
  model$n_train_donors <- n_distinct(part$meta$donor_id)
  model$split_id <- part$split_id
  model$beta_floor <- 0.005
  model$max_segments <- if (is.null(opt$max_segments)) Inf else opt$max_segments
  saveRDS(model, sprintf("model_%04d.rds", part$index))
  tuning <- fit$cv_curve |>
    mutate(train_ancestry = label, n_train = model$n_train, alpha = opt$alpha,
           max_segments = model$max_segments, .before = 1L)
  weights <- mutate(fit$coefficients, train_ancestry = label, .before = 1L)
  write_tsv_file(tuning, sprintf("tuning_%04d.tsv", part$index))
  write_tsv_file(weights, sprintf("coefficients_%04d.tsv", part$index))
}

score_one_clock <- function(model, part) {
  pred <- predict_clock(model, part$m, part$adjust)
  meta <- transmute(part$meta, sample_id, donor_id, test_ancestry = ancestry, observed_age,
                    train_ancestry = model$train_ancestry, n_train = model$n_train)
  bind_rows(lapply(c("training_median", "covariates_only", "elastic_net"), function(variant) {
    mutate(meta, model = variant, predicted_age = pred[[variant]],
           unseen = if (variant == "training_median") 0L else pred$unseen)
  }))
}

clock_matrix_tsv <- function(metrics, field, path) {
  tab <- filter(metrics, model == "elastic_net")
  labels <- sort(unique(tab$train_ancestry), method = "radix")
  result <- tibble(train_ancestry = labels)
  for (target in labels) {
    rows <- tab[tab$test_ancestry == target, ]
    result[[paste0("test_", target)]] <- rows[[field]][match(labels, rows$train_ancestry)]
  }
  stopifnot(!anyNA(result))
  write_tsv_file(result, path)
}

validate_clocks <- function(opt) {
  paths <- read_list(opt$models_file)
  check_local(paths)
  part <- read_partition(opt$heldout_data, "test")
  models <- lapply(paths, readRDS)
  labels <- vapply(models, function(x) x$train_ancestry, character(1))
  if (length(models) < 2L || anyDuplicated(labels) || !setequal(labels, part$meta$ancestry) ||
      !all(vapply(models, function(x) identical(x$split_id, part$split_id), logical(1)))) {
    stop("Expected one fitted model per held-out ancestry from the same split.")
  }
  message("[clock] Applying ", length(models), " clocks to ", nrow(part$meta), " held-out samples.")
  pred <- bind_rows(lapply(models, score_one_clock, part = part))
  metrics <- assess_clocks(pred, opt$bootstrap_reps, opt$seed) |>
    mutate(bootstrap_reps = opt$bootstrap_reps, bootstrap_seed = opt$seed)
  stopifnot(nrow(metrics) == 3L * length(models)^2)
  write_tsv_file(pred, "predictions.tsv")
  write_tsv_file(metrics, "metrics.tsv")
  clock_matrix_tsv(metrics, "mae_years", "clock_mae_matrix.tsv")
  clock_matrix_tsv(metrics, "delta_mae_years", "clock_delta_matrix.tsv")
}

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Use prepare, train or validate as the first argument.")
stage <- args[[1L]]
settings <- parse_options(stage, args[-1L])
switch(stage, prepare = prepare_clock(settings), train = train_clock(settings),
       validate = validate_clocks(settings))
