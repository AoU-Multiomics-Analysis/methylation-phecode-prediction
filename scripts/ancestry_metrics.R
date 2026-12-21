# One row per fitted source, model type and held-out target.
clock_metrics <- function(x) {
  y <- x$observed_age
  p <- x$predicted_age
  error <- p - y
  total <- sum((y - mean(y))^2)
  varies <- any(p != p[1L])
  can_correlate <- varies && total > 0
  # Calibration regresses observed age on predicted age. Do not alter predictions.
  slope <- if (varies) stats::cov(y, p) / stats::var(p) else NA_real_
  tibble::tibble(
    train_ancestry = x$train_ancestry[1L], model = x$model[1L], n_train = x$n_train[1L],
    n_test = length(y), n_test_donors = dplyr::n_distinct(x$donor_id),
    min_test_age = min(y), max_test_age = max(y),
    n_test_unseen = sum(x$unseen > 0L), n_unseen = sum(x$unseen),
    mae_years = mean(abs(error)), medae_years = stats::median(abs(error)),
    rmse_years = sqrt(mean(error^2)), bias_years = mean(error),
    predictive_r2 = if (total > 0) 1 - sum(error^2) / total else NA_real_,
    pearson_r = if (can_correlate) stats::cor(y, p) else NA_real_,
    spearman_rho = if (can_correlate) stats::cor(y, p, method = "spearman") else NA_real_,
    calibration_slope = slope, calibration_intercept_years = mean(y) - slope * mean(p)
  )
}

assess_target <- function(x, target, reps) {
  # Identical sample order pairs each prediction with its within-target reference.
  cells <- x |>
    dplyr::arrange(donor_id, sample_id) |>
    dplyr::group_split(train_ancestry, model)
  out <- dplyr::bind_rows(lapply(cells, clock_metrics))
  diagonal <- which(out$train_ancestry == target)
  reference <- diagonal[match(out$model, out$model[diagonal])]
  out$delta_mae_years <- out$mae_years - out$mae_years[reference]
  if (!reps || out$n_test_donors[1L] < 2L) {
    return(dplyr::mutate(out, mae_ci_low = NA_real_, mae_ci_high = NA_real_,
                         delta_mae_ci_low = NA_real_, delta_mae_ci_high = NA_real_))
  }

  # Draw whole donors once per replicate for all sources and models. Each
  # replicate retains the sample weighting of the original MAE.
  errors <- vapply(cells, function(z) abs(z$predicted_age - z$observed_age),
                   numeric(out$n_test[1L]))
  paired <- errors - errors[, reference, drop = FALSE]
  blocks <- rowsum(cbind(1, errors, paired), cells[[1L]]$donor_id, reorder = FALSE)
  n <- nrow(blocks)
  draws <- vapply(seq_len(reps), function(i) {
    weights <- tabulate(sample.int(n, n, replace = TRUE), nbins = n)
    totals <- drop(crossprod(weights, blocks))
    totals[-1L] / totals[1L]
  }, numeric(2L * nrow(out)))
  bounds <- function(z) stats::quantile(z, c(.025, .975), names = FALSE)
  ci <- apply(draws, 1L, bounds)
  i <- seq_len(nrow(out))
  dplyr::mutate(out, mae_ci_low = ci[1L, i], mae_ci_high = ci[2L, i],
                delta_mae_ci_low = ci[1L, i + nrow(out)],
                delta_mae_ci_high = ci[2L, i + nrow(out)])
}

assess_clocks <- function(predictions, bootstrap_reps = 1000L, seed = 123L) {
  valid_count <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 0 &&
      x <= .Machine$integer.max && x == floor(x)
  }
  if (!valid_count(bootstrap_reps) || !valid_count(seed)) {
    stop("Use nonnegative integers for bootstrap_reps and seed.", call. = FALSE)
  }
  keys <- c("sample_id", "donor_id", "train_ancestry", "test_ancestry", "model")
  values <- c("observed_age", "predicted_age", "n_train", "unseen")
  if (!is.data.frame(predictions) || !nrow(predictions) ||
      !all(c(keys, values) %in% names(predictions))) {
    stop("Missing held-out predictions or required columns.", call. = FALSE)
  }
  p <- predictions |>
    dplyr::ungroup() |>
    dplyr::select(dplyr::all_of(c(keys, values))) |>
    dplyr::mutate(dplyr::across(dplyr::all_of(keys), as.character))
  if (anyNA(p) || any(vapply(p[keys], function(z) any(!nzchar(trimws(z))), logical(1))) ||
      !all(vapply(p[values], function(z) is.numeric(z) && all(is.finite(z)), logical(1))) ||
      any(p$observed_age < 0 | p$n_train < 1 | p$n_train != floor(p$n_train) |
          p$unseen < 0 | p$unseen != floor(p$unseen))) {
    stop("Invalid IDs, ages, training counts or unseen category counts.", call. = FALSE)
  }
  roster <- dplyr::distinct(p, sample_id, donor_id, test_ancestry, observed_age)
  if (anyDuplicated(roster$sample_id) ||
      anyDuplicated(dplyr::distinct(roster, donor_id, test_ancestry)$donor_id) ||
      anyDuplicated(dplyr::distinct(p, train_ancestry, n_train)$train_ancestry)) {
    stop("Inconsistent sample metadata, donor ancestry or training counts.", call. = FALSE)
  }
  models <- c("training_median", "covariates_only", "elastic_net")
  sources <- unique(p$train_ancestry)
  if (!setequal(sources, p$test_ancestry) || !setequal(models, p$model) ||
      nrow(p) != nrow(roster) * length(sources) * length(models) ||
      anyDuplicated(p[c("sample_id", "train_ancestry", "model")])) {
    stop("Each source and model must score each held-out sample exactly once.", call. = FALSE)
  }
  withr::local_seed(seed)
  p |>
    dplyr::group_by(test_ancestry) |>
    dplyr::group_modify(~ assess_target(.x, .y$test_ancestry, bootstrap_reps)) |>
    dplyr::ungroup() |>
    dplyr::relocate(train_ancestry, test_ancestry, model) |>
    dplyr::arrange(train_ancestry, test_ancestry, model)
}
