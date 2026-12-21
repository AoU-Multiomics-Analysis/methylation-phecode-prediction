#!/usr/bin/env Rscript
# Use the same CLI and fixtures with the packaged scripts and the local checkout.
suppressPackageStartupMessages(library(dplyr))
test_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
test_dir <- dirname(normalizePath(gsub("~+~", " ", test_file, fixed = TRUE)))
args <- commandArgs(trailingOnly = TRUE)
scripts <- normalizePath(if (length(args)) args[[1L]] else file.path(test_dir, "../scripts"))
cli <- file.path(scripts, "run_ancestry_clock.R")
for (module in c("ancestry_fit.R", "ancestry_metrics.R", "ancestry_cohort.R")) {
  source(file.path(scripts, module))
}

run_cli <- function(..., expect_error = NULL) {
  argv <- c("--vanilla", cli, ...)
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                   shQuote(argv), stdout = TRUE, stderr = TRUE))
  failed <- !is.null(attr(out, "status"))
  if (is.null(expect_error)) {
    if (failed) stop(paste(out, collapse = "\n"))
  } else if (!failed || !any(grepl(expect_error, out, fixed = TRUE))) {
    stop("Expected ", expect_error, " but got ", paste(out, collapse = "\n"))
  }
}

read_output <- function(path) {
  data.table::fread(path, data.table = FALSE, keepLeadingZeros = TRUE)
}

test_pipeline <- function() {
  work <- tempfile("clock synthetic ")
  dir.create(work)
  withr::local_dir(work)
  withr::local_seed(2820)
  sizes <- c(50L, 60L, 75L)
  n <- sum(sizes)
  pop <- rep(c("A", "B", "C"), sizes)
  ages <- sample(21:85, n, replace = TRUE)
  # Repeated observations in every group. Shuffle metadata and preserve leading zeros.
  idx <- c(seq_len(n), seq(1, n, by = 4))
  ids <- sprintf("%06d", seq_along(idx))
  cov <- tibble(sample_id = ids, person_id = sprintf("D%03d", idx), population = pop[idx],
                age_at_cdr = ages[idx], coverage = runif(length(ids), 8, 40),
                "RL median" = runif(length(ids), 10000, 14000), GENETIC_PC1 = rnorm(length(ids)),
                sex_at_birth = sample(c("F", "M"), length(ids), replace = TRUE),
                PacBioMethylationCaller = if_else(population == "C", "new", "old"),
                "tech-GC" = "common")
  cell <- tibble(donor_id = rev(ids), "Monocytes EPIC" = runif(length(ids)))
  nr <- 38L
  b <- matrix(runif(nr * length(ids)), nrow = nr, dimnames = list(NULL, ids))
  b[1L, ] <- plogis((cov$age_at_cdr - 50) / 12 + rnorm(length(ids), sd = .07))
  b[2L, seq(2, length(ids), by = 4)] <- NA_real_
  b[3L, ] <- .5
  b[4L, ] <- NA_real_
  b[5L, 1:2] <- 0:1
  bed <- bind_cols(tibble("#chr" = "chr1", start = seq_len(nr), end = start + 1,
                          phenotype_id = paste0("chr1:", start, "-", end)), as.data.frame(b))
  save_bed <- function() data.table::fwrite(bed, "beta table.bed.gz", sep = "\t", na = ".", quote = FALSE)
  save_bed()
  # A compressed export may have no .gz extension.
  data.table::fwrite(slice_sample(cov, prop = 1), "cov.csv", compress = "gzip")
  data.table::fwrite(cell, "cells.tsv", sep = "\t")
  writeLines(c("sex_at_birth", "PacBioMethylationCaller", "tech-GC"), "cats")
  flags <- c("--bed", "beta table.bed.gz", "--covariates", "cov.csv", "--donor-column", "person_id",
             "--categorical-file", "cats", "--cell-fractions", "cells.tsv")

  split_run <- function(balanced) {
    run_cli("prepare", flags, if (balanced) "--balance-training")
    counts <- read_output("cohort_counts.tsv")
    assignments <- read_output("assignments.tsv")
    train <- filter(assignments, split == "train")
    test <- filter(assignments, split == "test")
    stopifnot(setequal(assignments$sample_id, ids),
              !any(test$donor_id %in% train$donor_id),
              nrow(distinct(train, donor_id, fold)) == n_distinct(train$donor_id),
              identical(sort(unique(train$fold)), 1:5),
              all(counts$n_test_donors == floor(sizes * .2)),
              all(counts$n_eligible == counts$n_train + counts$n_unused + counts$n_test))
    if (balanced) {
      stopifnot(all(counts$n_train == 40L), all(counts$n_train_donors == 40L))
    } else {
      stopifnot(all(counts$n_train_donors == sizes * .8), all(counts$n_unused == 0L))
    }
    stopifnot(length(Sys.glob("train_*.rds")) == 3L)
    for (path in Sys.glob("train_*.rds")) {
      part <- readRDS(path)
      samples <- part$meta$sample_id
      stopifnot(!any(samples %in% test$sample_id), n_distinct(part$meta$ancestry) == 1L,
                identical(colnames(part$m), samples),
                isTRUE(all.equal(unname(part$m[1, ]), unname(qlogis(b[1, samples]) / log(2)))),
                all(abs(part$adjust[["Monocytes EPIC"]] -
                    cell[["Monocytes EPIC"]][match(samples, cell$donor_id)]) < 1e-12))
      run_cli("train", "--training-data", path)
    }
    models <- rev(Sys.glob("model_*.rds"))
    stopifnot(length(models) == 3L)
    writeLines(models, "models")
    run_cli("validate", "--heldout-data", "heldout.rds", "--models-file", "models",
            "--bootstrap-reps", "100")
    pred <- read_output("predictions.tsv")
    metrics <- read_output("metrics.tsv")
    mae <- read_output("clock_mae_matrix.tsv")
    delta <- read_output("clock_delta_matrix.tsv")
    stopifnot(nrow(metrics) == 27L, nrow(pred) == nrow(test) * 9L,
              setequal(pred$sample_id, test$sample_id), nrow(mae) == 3L, ncol(mae) == 4L,
              all(metrics$delta_mae_years[metrics$train_ancestry == metrics$test_ancestry] == 0),
              all(metrics$mae_years[metrics$model == "elastic_net"] < 4),
              all(metrics$n_test_unseen[metrics$test_ancestry == "C" & metrics$train_ancestry != "C" &
                metrics$model == "elastic_net"] > 0L))
    for (i in 1:3) {
      curve <- read_output(sprintf("tuning_%04d.tsv", i))
      stopifnot(nrow(curve) == 40L, sum(curve$selected) == 1L,
                which.min(curve$mae_years) == which(curve$selected))
      for (j in 1:3) {
        p <- filter(pred, train_ancestry == mae$train_ancestry[i],
                    test_ancestry == mae$train_ancestry[j], model == "elastic_net")
        stopifnot(abs(mae[i, j + 1L] - mean(abs(p$predicted_age - p$observed_age))) < 1e-10,
                  abs(delta[i, j + 1L] - (mae[i, j + 1L] - mae[j, j + 1L])) < 1e-10)
      }
    }
    list(test = test, model = readRDS(models[[1L]]))
  }
  full <- split_run(FALSE)
  balanced <- split_run(TRUE)
  stopifnot(identical(full$test, balanced$test))
  # Reject a stale clock from a run with different assignments.
  saveRDS(full$model, "model_0003.rds")
  run_cli("validate", "--heldout-data", "heldout.rds", "--models-file", "models",
          expect_error = "same split")

  # Hold-out ages and beta values must never enter training artifacts.
  saved <- readRDS("train_0001.rds")
  target <- balanced$test$sample_id
  cov$age_at_cdr[cov$sample_id %in% target] <- 100
  bed[target] <- 0.001
  data.table::fwrite(cov, "cov.csv")
  save_bed()
  run_cli("prepare", flags, "--balance-training")
  stopifnot(identical(saved, readRDS("train_0001.rds")))

  # Explicit empty arrays must disable the notebook selectors. An ancestry
  # subset uses only the requested labels, including when the BED is plain text.
  writeLines(character(), "none")
  writeLines(c("A", "C"), "groups")
  data.table::fwrite(bed, "plain.bed", sep = "\t", na = "NA", quote = FALSE)
  no_adjust <- c("--bed", "plain.bed", "--covariates", "cov.csv", "--categorical-file", "none",
                 "--numeric-file", "none", "--ancestries-file", "groups")
  run_cli("prepare", no_adjust)
  subset <- readRDS("heldout.rds")
  stopifnot(ncol(subset$adjust) == 0L, nrow(subset$adjust) == nrow(subset$meta),
            setequal(subset$meta$ancestry, c("A", "C")))
  writeLines(c("A", "Z"), "groups")
  run_cli("prepare", no_adjust, expect_error = "no eligible samples")

  bad <- bind_rows(cov, mutate(cov[1, ], coverage = 1000))
  data.table::fwrite(bad, "cov.csv")
  run_cli("prepare", flags, expect_error = "Conflicting rows")
  data.table::fwrite(cov, "cov.csv")
  bed[[ids[2L]]][1L] <- 5
  save_bed()
  run_cli("prepare", flags, expect_error = "beta values")
  message("Both three-ancestry CLI runs passed.")
}

test_pipeline()
source(file.path(test_dir, "test_ancestry_fit.R"), local = TRUE)
