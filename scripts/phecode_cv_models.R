# Fit paired disease models with grouped, case-stratified cross-validation.

check_integer_option <- function(value, name, minimum) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < minimum || value > .Machine$integer.max || value != floor(value)) {
    stop(name, " must be an integer of at least ", minimum, ".", call. = FALSE)
  }
}

assign_folds <- function(cohort, folds, seed) {
  groups <- dplyr::distinct(cohort, group_id, case)
  if (anyDuplicated(groups$group_id)) {
    stop("Each sample group must have one case/control label.", call. = FALSE)
  }
  class_counts <- tabulate(groups$case + 1L, nbins = 2L)
  if (any(class_counts < folds)) {
    stop("Supply at least ", folds, " case groups and ", folds,
         " control groups to use ", folds, " folds.", call. = FALSE)
  }

  # Assign cases and controls separately. Keep each group in one fold.
  assigned_groups <- withr::with_seed(seed, {
    groups |>
      dplyr::arrange(group_id) |>
      dplyr::group_by(case) |>
      dplyr::mutate(fold = rep(seq_len(folds), length.out = dplyr::n())[sample.int(dplyr::n())]) |>
      dplyr::ungroup()
  })
  assigned_groups$fold[match(cohort$group_id, assigned_groups$group_id)]
}

design_age_sex <- function(fit, score) {
  fit$sex <- factor(fit$sex)
  sex_levels <- levels(fit$sex)
  if (any(!score$sex %in% sex_levels)) {
    stop("A scoring split has a sex category absent from its fitting split.", call. = FALSE)
  }
  score$sex <- factor(score$sex, levels = sex_levels)

  # A constant sex covariate is represented by the intercept.
  formula <- if (length(sex_levels) == 1L) ~ age else ~ age + sex
  fit_x <- stats::model.matrix(formula, data = fit)
  score_x <- stats::model.matrix(formula, data = score)

  # Give both models the same estimable covariate terms.
  stopifnot(identical(colnames(fit_x), colnames(score_x)))
  decomposition <- qr(fit_x)
  keep <- colnames(fit_x)[sort(head(decomposition$pivot, decomposition$rank))]
  list(fit = fit_x[, keep, drop = FALSE], score = score_x[, keep, drop = FALSE])
}

fit_paired_split <- function(m, cohort, fit_idx, score_idx, max_segments,
                             lambda = NULL, selected_lambda = NULL) {
  fit <- cohort[fit_idx, , drop = FALSE]
  score <- cohort[score_idx, , drop = FALSE]
  minimum_per_class <- 2L
  if (min(tabulate(fit$case + 1L, nbins = 2L)) < minimum_per_class) {
    stop("Each fitting split needs at least two cases and two controls.", call. = FALSE)
  }
  covariates <- design_age_sex(fit, score)

  # Rank segments by variance in fitting samples. Mean imputation also uses these samples.
  variance <- matrixStats::rowVars(m, cols = fit_idx, na.rm = TRUE)
  variable <- which(is.finite(variance) & variance > 0)
  selected <- head(variable[order(variance[variable], decreasing = TRUE)], max_segments)
  minimum_segments <- 2L
  if (length(selected) < minimum_segments) {
    stop("Each fitting split needs at least two variable methylation segments.", call. = FALSE)
  }

  # glmnet adds an intercept. Keep the remaining unpenalized covariates.
  n_covariates <- ncol(covariates$fit) - 1L
  x_fit <- cbind(covariates$fit[, -1L, drop = FALSE], t(m[selected, fit_idx, drop = FALSE]))
  x_score <- cbind(covariates$score[, -1L, drop = FALSE], t(m[selected, score_idx, drop = FALSE]))
  segment_columns <- n_covariates + seq_along(selected)
  for (j in segment_columns) {
    segment_mean <- mean(x_fit[, j], na.rm = TRUE)
    x_fit[is.na(x_fit[, j]), j] <- segment_mean
    x_score[is.na(x_score[, j]), j] <- segment_mean
  }

  alpha <- 0.5
  model <- glmnet::glmnet(
    x_fit, fit$case, family = "binomial", alpha = alpha, lambda = lambda,
    penalty.factor = c(rep(0, n_covariates), rep(1, length(selected)))
  )
  if (is.null(selected_lambda)) {
    probability <- stats::predict(model, newx = x_score, type = "response")
    minimum_path_length <- 2L
    if (length(model$lambda) < minimum_path_length || any(!is.finite(probability))) {
      stop("The tuning fit did not return a valid penalty path.", call. = FALSE)
    }
    return(list(lambda = model$lambda, probability = probability))
  }

  # Use the exact penalty on the refit path.
  lambda_column <- match(selected_lambda, model$lambda)
  if (is.na(lambda_column)) {
    stop("The refit did not return the penalty selected in tuning.", call. = FALSE)
  }
  p_combined <- drop(stats::predict(
    model, newx = x_score, s = selected_lambda, type = "response"
  ))
  baseline <- stats::glm.fit(covariates$fit, fit$case, family = stats::binomial())
  p_age_sex <- stats::plogis(drop(covariates$score %*% baseline$coefficients))
  if (any(!is.finite(p_combined)) || any(!is.finite(p_age_sex))) {
    stop("A refit returned a nonfinite prediction.", call. = FALSE)
  }

  weights <- as.numeric(model$beta[segment_columns, lambda_column])
  retained <- which(weights != 0)
  region_coefficients <- tibble::tibble(
    region_index = selected[retained], coefficient = weights[retained]
  )

  list(
    p_age_sex = p_age_sex,
    p_combined = p_combined,
    n_selected_segments = length(selected),
    region_coefficients = region_coefficients
  )
}

roc_auc <- function(prob, case) {
  cases <- case == 1L
  n_cases <- sum(cases)
  n_controls <- length(case) - n_cases
  if (n_cases == 0L || n_controls == 0L) {
    return(NA_real_)
  }
  (sum(rank(prob, ties.method = "average")[cases]) -
     n_cases * (n_cases + 1) / 2) / (as.double(n_cases) * n_controls)
}

paired_metrics <- function(predictions) {
  n_cases <- sum(predictions$case == 1L)
  n_controls <- sum(predictions$case == 0L)
  n_people <- n_cases + n_controls
  auc_age_sex <- roc_auc(predictions$p_age_sex, predictions$case)
  auc_combined <- roc_auc(predictions$p_combined, predictions$case)
  brier_age_sex <- if (n_people) mean((predictions$p_age_sex - predictions$case)^2) else NA_real_
  brier_combined <- if (n_people) mean((predictions$p_combined - predictions$case)^2) else NA_real_
  tibble::tibble(
    n_cases = n_cases,
    n_controls = n_controls,
    n_pairs = as.double(n_cases) * n_controls,
    auc_age_sex = auc_age_sex,
    auc_combined = auc_combined,
    auc_gain = auc_combined - auc_age_sex,
    brier_age_sex = brier_age_sex,
    brier_combined = brier_combined,
    brier_reduction = brier_age_sex - brier_combined
  )
}

weighted_metric <- function(values, weights) {
  usable <- weights > 0 & is.finite(values)
  if (!any(usable)) {
    return(NA_real_)
  }
  stats::weighted.mean(values[usable], weights[usable])
}

summarize_paired_metrics <- function(metrics) {
  n_people <- metrics$n_cases + metrics$n_controls
  auc_age_sex <- weighted_metric(metrics$auc_age_sex, metrics$n_pairs)
  auc_combined <- weighted_metric(metrics$auc_combined, metrics$n_pairs)
  brier_age_sex <- weighted_metric(metrics$brier_age_sex, n_people)
  brier_combined <- weighted_metric(metrics$brier_combined, n_people)
  tibble::tibble(
    n_cases = sum(metrics$n_cases),
    n_controls = sum(metrics$n_controls),
    n_pairs = sum(metrics$n_pairs),
    folds_with_auc = sum(metrics$n_pairs > 0),
    folds_with_gain = sum(metrics$auc_gain > 0, na.rm = TRUE),
    auc_age_sex = auc_age_sex,
    auc_combined = auc_combined,
    auc_gain = auc_combined - auc_age_sex,
    brier_age_sex = brier_age_sex,
    brier_combined = brier_combined,
    brier_reduction = brier_age_sex - brier_combined
  )
}

label_age_bands <- function(age, age_breaks) {
  if (!is.numeric(age_breaks) || !length(age_breaks) || any(!is.finite(age_breaks)) ||
      any(age_breaks < 0 | age_breaks != floor(age_breaks)) ||
      is.unsorted(age_breaks, strictly = TRUE)) {
    stop("Age breaks must be increasing whole numbers in years.", call. = FALSE)
  }
  labels <- c(
    paste0("<", age_breaks[[1L]]),
    sprintf("%d-%d", head(age_breaks, -1L), tail(age_breaks, -1L) - 1),
    paste0(tail(age_breaks, 1L), "+")
  )
  cut(age, breaks = c(-Inf, age_breaks, Inf), labels = labels, right = FALSE)
}

run_models <- function(m, cohort, folds, seed, max_segments, threads,
                       age_breaks = c(40, 50, 60, 70), report_age_bands = FALSE) {
  check_integer_option(folds, "folds", 3L)
  check_integer_option(seed, "seed", 0L)
  check_integer_option(max_segments, "max_segments", 2L)
  check_integer_option(threads, "threads", 1L)
  needed <- c("sample_id", "group_id", "case", "age", "sex")
  if (!is.matrix(m) || !is.numeric(m) || !is.data.frame(cohort) ||
      !all(needed %in% names(cohort)) || ncol(m) != nrow(cohort) || nrow(cohort) == 0L) {
    stop("Supply a numeric segment matrix and a cohort row for every sample column.",
         call. = FALSE)
  }

  cohort <- dplyr::select(cohort, dplyr::all_of(needed)) |>
    dplyr::mutate(
      sample_id = as.character(sample_id),
      group_id = as.character(group_id),
      sex = as.character(sex)
    )
  if (anyNA(cohort) || any(!nzchar(cohort$sample_id)) || anyDuplicated(cohort$sample_id) ||
      any(!nzchar(cohort$group_id)) || any(!nzchar(cohort$sex)) ||
      !is.numeric(cohort$case) || any(!cohort$case %in% c(0L, 1L)) ||
      !is.numeric(cohort$age) || any(!is.finite(cohort$age) | cohort$age < 0)) {
    stop("Use unique sample IDs, nonempty group IDs and sex, finite ages, and 0/1 case labels.",
         call. = FALSE)
  }
  if (!is.null(colnames(m)) && !identical(colnames(m), cohort$sample_id)) {
    stop("Methylation sample columns must match the cohort sample IDs in order.", call. = FALSE)
  }
  fold <- assign_folds(cohort, folds, seed)
  fold_ids <- seq_len(folds)
  tuning_folds <- c(fold_ids[-1L], fold_ids[1L])
  predictions <- dplyr::mutate(
    cohort, fold = fold, p_age_sex = NA_real_, p_combined = NA_real_
  ) |>
    dplyr::relocate(fold, .after = group_id)
  fold_results <- vector("list", folds)
  coefficient_results <- vector("list", folds)

  # Pass only the outer training data to tuning. Refit on all outer training rows.
  for (outer in fold_ids) {
    inner <- tuning_folds[[outer]]
    message("Scoring outer fold ", outer, ". Tuning on fold ", inner, ".")
    tune_fit <- which(fold != outer & fold != inner)
    tune_score <- which(fold == inner)
    tuning <- fit_paired_split(m, cohort, tune_fit, tune_score, max_segments)
    # Reclaim the dense fitting matrices before the next fit allocates its own.
    invisible(gc(verbose = FALSE))
    brier <- colMeans((tuning$probability - cohort$case[tune_score])^2)
    selected_lambda <- tuning$lambda[[which.min(brier)]]

    fit_idx <- which(fold != outer)
    score_idx <- which(fold == outer)
    refit <- fit_paired_split(
      m, cohort, fit_idx, score_idx, max_segments,
      lambda = tuning$lambda, selected_lambda = selected_lambda
    )
    invisible(gc(verbose = FALSE))
    predictions$p_age_sex[score_idx] <- refit$p_age_sex
    predictions$p_combined[score_idx] <- refit$p_combined
    fold_pred <- predictions[score_idx, , drop = FALSE]
    coefficient_results[[outer]] <- dplyr::mutate(
      refit$region_coefficients, fold = outer, lambda = selected_lambda, .before = 1L
    )
    fold_results[[outer]] <- dplyr::bind_cols(
      tibble::tibble(
        fold = outer, tuning_fold = inner, lambda = selected_lambda,
        n_train = length(fit_idx), n_tune_fit = length(tune_fit), n_tune_score = length(tune_score),
        n_selected_segments = refit$n_selected_segments,
        n_nonzero_segments = nrow(refit$region_coefficients)
      ),
      paired_metrics(fold_pred)
    )
  }

  fold_metrics <- dplyr::bind_rows(fold_results)
  overall <- dplyr::mutate(
    summarize_paired_metrics(fold_metrics), age_band = "Overall", .before = 1L
  )
  results <- list(
    predictions = predictions,
    fold_metrics = fold_metrics,
    summary_metrics = overall,
    region_coefficients = dplyr::bind_rows(coefficient_results)
  )

  if (report_age_bands) {
    results$predictions <- dplyr::mutate(
      predictions, age_band = label_age_bands(age, age_breaks), .before = p_age_sex
    )
    results$age_band_metrics <- dplyr::group_by(results$predictions, fold, age_band, .drop = FALSE) |>
      dplyr::group_modify(~ paired_metrics(.x)) |>
      dplyr::ungroup()
    band_summary <- dplyr::group_by(results$age_band_metrics, age_band, .drop = FALSE) |>
      dplyr::group_modify(~ summarize_paired_metrics(.x)) |>
      dplyr::ungroup()
    results$summary_metrics <- dplyr::bind_rows(overall, band_summary)
  }
  results
}
