#!/usr/bin/env Rscript

test_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(test_path), "..", "scripts", "phecode_cv_models.R"))

set.seed(71)
n_groups <- 120L
groups <- rep(seq_len(n_groups), each = 2L)
group_case <- rep(c(0L, 1L), length.out = n_groups)
group_age <- runif(n_groups, 40, 85)
group_age[seq(1L, 25L, by = 2L)] <- 34
cohort <- data.frame(
  sample_id = paste0("sample_", seq_along(groups)),
  group_id = paste0("donor_", groups),
  case = group_case[groups],
  age = group_age[groups],
  sex = rep(c("F", "M", "M", "F"), length.out = length(groups))
)
m <- matrix(rnorm(22L * nrow(cohort)), nrow = 22L)
m[1L, ] <- cohort$case + 0.3 * m[1L, ]
m[2L, seq(3L, nrow(cohort), by = 5L)] <- NA_real_
colnames(m) <- cohort$sample_id

rng_state <- .Random.seed
result <- run_models(m, cohort, folds = 5L, seed = 17L, max_segments = 15L, threads = 1L)
p <- result$predictions
fold_metrics <- result$fold_metrics
bands <- result$age_band_metrics
overall <- subset(result$summary_metrics, age_band == "Overall")

stopifnot(
  identical(.Random.seed, rng_state),
  identical(p$sample_id, cohort$sample_id),
  identical(p$case, cohort$case),
  all(vapply(split(p$fold, p$group_id), function(fold) length(unique(fold)), integer(1)) == 1L),
  nrow(fold_metrics) == 5L,
  all(fold_metrics$tuning_fold != fold_metrics$fold),
  all(fold_metrics$n_cases > 0L & fold_metrics$n_controls > 0L),
  fold_metrics$n_nonzero_segments[fold_metrics$fold == 1L] > 0L,
  all(fold_metrics$n_nonzero_segments <= fold_metrics$n_selected_segments),
  all(p$p_combined >= 0 & p$p_combined <= 1),
  all(p$p_age_sex >= 0 & p$p_age_sex <= 1),
  all(is.na(bands$auc_combined[bands$age_band == "<40"])),
  all(is.finite(bands$brier_combined[bands$age_band == "<40"])),
  isTRUE(all.equal(overall$auc_combined, weighted.mean(fold_metrics$auc_combined, fold_metrics$n_pairs))),
  isTRUE(all.equal(overall$brier_age_sex, weighted.mean(fold_metrics$brier_age_sex,
                                                       fold_metrics$n_cases + fold_metrics$n_controls)))
)

# Changing one scoring sample cannot change another sample's prediction in that fold.
first <- which(p$fold == 1L)[1L]
second <- which(p$fold == 1L)[2L]
altered <- m
altered[, second] <- 5
recheck <- run_models(altered, cohort, folds = 5L, seed = 17L, max_segments = 15L, threads = 1L)
stopifnot(
  identical(recheck$predictions$fold, p$fold),
  identical(recheck$fold_metrics$lambda[1L], fold_metrics$lambda[1L]),
  isTRUE(all.equal(recheck$predictions$p_combined[first], p$p_combined[first]))
)

invalid <- cohort
invalid$case[2L] <- 1L
failure <- tryCatch(
  run_models(m, invalid, folds = 5L, seed = 17L, max_segments = 15L, threads = 1L),
  error = conditionMessage
)
stopifnot(is.character(failure), grepl("group.*case|case.*group", failure, ignore.case = TRUE))

message("Grouped folds, held-out leakage check, and paired metrics passed.")
