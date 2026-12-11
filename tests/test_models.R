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
m[1L, ] <- 3 * cohort$case + 0.3 * m[1L, ]
m[2L, seq(3L, nrow(cohort), by = 5L)] <- NA_real_
m[3L, ] <- -3 * cohort$case + 0.3 * m[3L, ]
colnames(m) <- cohort$sample_id

rng_state <- .Random.seed
result <- run_models(m, cohort, folds = 5L, seed = 17L, max_segments = 15L, threads = 1L)
p <- result$predictions
fold_metrics <- result$fold_metrics
coefficients <- result$region_coefficients
overall <- result$summary_metrics

stopifnot(
  identical(.Random.seed, rng_state),
  identical(p$sample_id, cohort$sample_id),
  identical(p$case, cohort$case),
  !"age_band" %in% names(p),
  is.null(result$age_band_metrics),
  identical(as.character(overall$age_band), "Overall"),
  all(vapply(split(p$fold, p$group_id), function(fold) length(unique(fold)), integer(1)) == 1L),
  nrow(fold_metrics) == 5L,
  identical(names(coefficients), c("fold", "lambda", "region_index", "coefficient")),
  all(is.finite(coefficients$coefficient) & coefficients$coefficient != 0),
  all(coefficients$region_index %in% seq_len(nrow(m))),
  any(coefficients$region_index == 1L & coefficients$coefficient > 0),
  any(coefficients$region_index == 3L & coefficients$coefficient < 0),
  !anyDuplicated(coefficients[c("fold", "region_index")]),
  all(coefficients$lambda == fold_metrics$lambda[match(coefficients$fold, fold_metrics$fold)]),
  all(tabulate(coefficients$fold, nbins = nrow(fold_metrics)) == fold_metrics$n_nonzero_segments),
  all(fold_metrics$tuning_fold != fold_metrics$fold),
  all(fold_metrics$n_cases > 0L & fold_metrics$n_controls > 0L),
  fold_metrics$n_nonzero_segments[fold_metrics$fold == 1L] > 0L,
  all(fold_metrics$n_nonzero_segments <= fold_metrics$n_selected_segments),
  all(p$p_combined >= 0 & p$p_combined <= 1),
  all(p$p_age_sex >= 0 & p$p_age_sex <= 1),
  isTRUE(all.equal(overall$auc_combined, weighted.mean(fold_metrics$auc_combined, fold_metrics$n_pairs))),
  isTRUE(all.equal(overall$brier_age_sex, weighted.mean(fold_metrics$brier_age_sex,
                                                       fold_metrics$n_cases + fold_metrics$n_controls)))
)

banded <- run_models(
  m, cohort, folds = 5L, seed = 17L, max_segments = 15L, threads = 1L, report_age_bands = TRUE
)
bands <- banded$age_band_metrics
expected_bands <- c("<40", "40-49", "50-59", "60-69", "70+")
stopifnot(
  identical(banded$predictions[names(p)], p),
  setequal(banded$predictions$age_band, expected_bands),
  identical(banded$fold_metrics, fold_metrics),
  identical(banded$region_coefficients, coefficients),
  identical(subset(banded$summary_metrics, age_band == "Overall"), overall),
  setequal(as.character(banded$summary_metrics$age_band), c("Overall", expected_bands)),
  nrow(bands) == nrow(fold_metrics) * length(expected_bands),
  all(is.na(bands$auc_combined[bands$age_band == "<40"])),
  all(is.finite(bands$brier_combined[bands$age_band == "<40"]))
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
  identical(subset(recheck$region_coefficients, fold == 1L), subset(coefficients, fold == 1L)),
  isTRUE(all.equal(recheck$predictions$p_combined[first], p$p_combined[first]))
)

# A penalty above the entry value leaves a typed, zero-row region table.
high_penalty <- c(200, 100)
zero_region_fit <- fit_paired_split(
  m, cohort, which(p$fold != 1L), which(p$fold == 1L), max_segments = 15L,
  lambda = high_penalty, selected_lambda = min(high_penalty)
)
stopifnot(
  identical(zero_region_fit$region_coefficients$region_index, integer()),
  identical(zero_region_fit$region_coefficients$coefficient, numeric())
)

invalid <- cohort
invalid$case[2L] <- 1L
failure <- tryCatch(
  run_models(m, invalid, folds = 5L, seed = 17L, max_segments = 15L, threads = 1L),
  error = conditionMessage
)
stopifnot(is.character(failure), grepl("group.*case|case.*group", failure, ignore.case = TRUE))

message("Grouped folds, held-out leakage check, and paired metrics passed.")
