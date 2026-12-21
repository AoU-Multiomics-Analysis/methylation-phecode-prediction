# Fit a chronological-age clock in one source population. The input matrix
# contains signed M-values, with regions in rows and samples in columns.

clock_design <- function(adjust, categorical, schema = NULL) {
  # Learn reference levels, constant columns and rank on the fitting rows only.
  training <- is.null(schema)
  if (training) {
    schema <- list(columns = names(adjust), levels = list())
    for (column in categorical) {
      counts <- table(as.character(adjust[[column]]))
      schema$levels[[column]] <- names(sort(counts, decreasing = TRUE))
    }
    schema$varying <- names(adjust)[vapply(adjust, dplyr::n_distinct, integer(1)) > 1L]
  }
  covars <- as.data.frame(adjust)[, schema$columns, drop = FALSE]
  if (anyNA(covars)) stop("Clock covariates must be complete.", call. = FALSE)
  unseen <- integer(nrow(covars))
  for (column in names(schema$levels)) {
    levels_fit <- schema$levels[[column]]
    values <- as.character(covars[[column]])
    novel <- !values %in% levels_fit
    unseen <- unseen + novel
    values[novel] <- levels_fit[1L]
    covars[[column]] <- factor(values, levels = levels_fit)
  }
  for (column in setdiff(schema$columns, names(schema$levels))) {
    values <- covars[[column]]
    if (!is.numeric(values) || !all(is.finite(values))) {
      stop("Expected a finite numeric covariate in ", column, ".", call. = FALSE)
    }
  }
  formula <- if (length(schema$varying)) ~ . else ~ 1
  z <- stats::model.matrix(formula, covars[, schema$varying, drop = FALSE])
  if (training) {
    decomp <- qr(z)
    schema$keep <- sort(decomp$pivot[seq_len(decomp$rank)])
    if (decomp$rank >= nrow(z)) {
      stop("Too few training samples for the covariate design. Reduce the covariates.",
           call. = FALSE)
    }
    schema$terms <- colnames(z)[schema$keep]
  }
  z <- z[, schema$keep, drop = FALSE]
  stopifnot(nrow(z) == nrow(adjust), identical(colnames(z), schema$terms),
            colnames(z)[1L] == "(Intercept)")
  list(z = z, schema = schema, unseen = unseen)
}

# Fill the dense glmnet matrix a block at a time. A whole-panel transpose
# followed by cbind would allocate two additional large matrices.
clock_matrix <- function(m, rows, cols, z, means = NULL) {
  training <- is.null(means)
  if (training) means <- numeric(length(rows))
  nc <- ncol(z) - 1L
  stopifnot(length(means) == length(rows), nrow(z) == length(cols))
  x <- matrix(0, length(cols), nc + length(rows))
  if (nc) x[, seq_len(nc)] <- z[, -1L, drop = FALSE]
  block_size <- 1024L
  if (length(rows)) {
    for (start in seq.int(1L, length(rows), by = block_size)) {
      idx <- seq.int(start, min(start + block_size - 1L, length(rows)))
      block <- t(m[rows[idx], cols, drop = FALSE])
      if (training) means[idx] <- colMeans(block, na.rm = TRUE)
      if (anyNA(block)) {
        missing <- which(is.na(block), arr.ind = TRUE)
        block[missing] <- means[idx[missing[, 2L]]]
      }
      if (!all(is.finite(block))) stop("Invalid M-value after imputation.", call. = FALSE)
      x[, nc + idx] <- block
    }
  }
  list(x = x, means = means)
}

clock_path <- function(m, age, adjust, categorical, train, valid, grid, alpha, max_segments) {
  variance <- matrixStats::rowVars(m, cols = train, na.rm = TRUE)
  rows <- which(is.finite(variance) & variance > 0)
  if (!is.null(max_segments) && is.finite(max_segments)) {
    rows <- head(rows[order(variance[rows], decreasing = TRUE)], max_segments)
  }
  if (length(rows) < 2L || dplyr::n_distinct(age[train]) < 2L) {
    stop("Each fit needs at least two variable regions and two distinct ages.", call. = FALSE)
  }
  design <- clock_design(adjust[train, , drop = FALSE], categorical)
  nc <- ncol(design$z) - 1L
  x <- clock_matrix(m, rows, train, design$z)
  fit <- glmnet::glmnet(
    x = x$x, y = age[train], family = "gaussian", alpha = alpha, lambda = grid,
    standardize = TRUE, penalty.factor = c(rep(0, nc), rep(1, length(rows)))
  )
  if (fit$jerr != 0L || !isTRUE(all.equal(fit$lambda, grid))) {
    stop("glmnet did not fit the full lambda grid. Check convergence.", call. = FALSE)
  }
  if (length(valid)) {
    score <- clock_design(adjust[valid, , drop = FALSE], categorical, design$schema)
    new_x <- clock_matrix(m, rows, valid, score$z, x$means)
    return(as.matrix(stats::predict(fit, newx = new_x$x)))
  }

  # The final path stops at the selected lambda. Keep only the parameters
  # needed to score the three models, with no donor-level training records.
  last <- length(grid)
  weights <- as.numeric(fit$beta[, last])
  selected <- which(weights[nc + seq_along(rows)] != 0)
  reg_cols <- nc + selected
  sds <- if (length(selected)) matrixStats::colSds(x$x, cols = reg_cols) else numeric()
  stopifnot(all(is.finite(sds) & sds > 0))
  model <- list(
    lambda = grid[last], alpha = alpha, schema = design$schema,
    training_median = stats::median(age[train]),
    baseline = as.numeric(stats::lm.fit(design$z, age[train])$coefficients),
    adjustment = c(unname(fit$a0[last]), weights[seq_len(nc)]),
    regions = rownames(m)[rows[selected]], means = x$means[selected],
    weights = weights[reg_cols]
  )
  stopifnot(all(is.finite(c(model$baseline, model$adjustment, model$weights, model$means))))
  coefficients <- tibble::tibble(
    phenotype_id = model$regions, coefficient = model$weights, years_per_sd = coefficient * sds
  ) |>
    dplyr::arrange(dplyr::desc(abs(years_per_sd)))
  list(model = model, coefficients = coefficients)
}

fit_clock <- function(m, age, adjust, categorical, fold, alpha = 0.5, max_segments = NULL) {
  n <- length(age)
  k <- dplyr::n_distinct(fold)
  stopifnot(is.matrix(m), is.numeric(m), ncol(m) == n,
            !is.null(rownames(m)), !anyNA(rownames(m)), all(nzchar(rownames(m))),
            !anyDuplicated(rownames(m)), is.numeric(age), all(is.finite(age) & age >= 0),
            is.data.frame(adjust), nrow(adjust) == n, !anyDuplicated(names(adjust)),
            all(categorical %in% names(adjust)), is.numeric(fold), length(fold) == n,
            k >= 2L, setequal(fold, seq_len(k)),
            is.numeric(alpha), length(alpha) == 1L, is.finite(alpha), alpha >= 0, alpha <= 1,
            is.null(max_segments) || (is.numeric(max_segments) && length(max_segments) == 1L &&
              max_segments >= 2 && floor(max_segments) == max_segments))
  grid <- 10^seq(2, -2, length.out = 40L)
  cv_pred <- matrix(NA_real_, n, length(grid))
  for (i in seq_len(k)) {
    message("[clock] Fitting fold ", i, " of ", k, ".")
    valid <- which(fold == i)
    cv_pred[valid, ] <- clock_path(m, age, adjust, categorical, which(fold != i),
                                   valid, grid, alpha, max_segments)
  }
  stopifnot(all(is.finite(cv_pred)))
  mae <- colMeans(abs(cv_pred - age))
  best <- which.min(mae)
  if (best %in% c(1L, length(grid))) message("[clock] CV minimum at the edge of the grid.")
  message("[clock] Refitting on ", n, " samples at lambda ", signif(grid[best], 6), ".")
  result <- clock_path(m, age, adjust, categorical, seq_len(n), integer(),
                       grid[seq_len(best)], alpha, max_segments)
  result$cv_curve <- tibble::tibble(
    lambda = grid, mae_years = mae, selected = seq_along(grid) == best
  )
  result
}

predict_clock <- function(model, m, adjust) {
  stopifnot(is.matrix(m), is.numeric(m), is.data.frame(adjust), ncol(m) == nrow(adjust),
            !anyDuplicated(rownames(m)), !anyDuplicated(names(adjust)))
  rows <- match(model$regions, rownames(m))
  if (anyNA(rows)) stop("The scoring panel lacks a fitted region.", call. = FALSE)
  design <- clock_design(adjust, names(model$schema$levels), model$schema)
  z <- design$z
  # glmnet returns coefficients in original M-value units, including its intercept.
  elastic <- as.numeric(z %*% model$adjustment)
  if (length(rows)) {
    x <- clock_matrix(m, rows, seq_len(ncol(m)), z[, 1L, drop = FALSE], model$means)
    elastic <- elastic + as.numeric(x$x %*% model$weights)
  }
  baseline <- as.numeric(z %*% model$baseline)
  stopifnot(all(is.finite(elastic)), all(is.finite(baseline)))
  tibble::tibble(training_median = model$training_median, covariates_only = baseline,
                 elastic_net = elastic, unseen = design$unseen)
}
