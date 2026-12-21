# Source after ancestry_fit.R and ancestry_metrics.R.
local({
  withr::local_seed(482)
  fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
  near <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = 1e-8))

  # Unequal folds distinguish pooled error from an unweighted mean of fold MAEs.
  fold <- rep(1:5, c(7, 12, 13, 16, 23))
  n <- length(fold)
  m <- rbind(r1 = rnorm(n), r2 = rnorm(n), r3 = as.numeric(fold == 1),
             r4 = rnorm(n, sd = 0.05), constant = rep(0, n))
  alt <- as.integer(seq_len(n) %% 3 == 0)
  age <- 50 + 4 * m[1, ] - 3 * m[2, ] + 2 * alt + rnorm(n)
  m[1, c(1, 21, 38)] <- NA
  z <- tibble::tibble(caller = ifelse(alt, "B", "A"), duplicate = alt, batch = "P")
  fit <- fit_clock(m, age, z, c("caller", "batch"), fold, max_segments = 3L)
  grid <- 10^seq(2, -2, length.out = 40L)

  # Independent design with a single unpenalized indicator. Region r3 is
  # constant outside fold 1, so the variance screen must change in that fit.
  reference <- function(train, held, held_alt, path) {
    v <- apply(m[, train], 1L, stats::var, na.rm = TRUE)
    rows <- names(sort(v, decreasing = TRUE))[1:3]
    x <- t(m[rows, train])
    xx <- t(held[rows, , drop = FALSE])
    for (j in 1:3) {
      mu <- mean(x[, j], na.rm = TRUE)
      x[is.na(x[, j]), j] <- mu
      xx[is.na(xx[, j]), j] <- mu
    }
    net <- glmnet::glmnet(cbind(alt[train], x), age[train], alpha = 0.5, lambda = path,
                          penalty.factor = c(0, 1, 1, 1))
    stats::predict(net, newx = cbind(held_alt, xx))
  }
  cv <- matrix(NA_real_, n, length(grid))
  for (i in 1:5) {
    valid <- fold == i
    cv[valid, ] <- reference(!valid, m[, valid], alt[valid], grid)
  }
  mae <- colMeans(abs(cv - age))
  best <- which.min(mae)
  model <- unserialize(serialize(fit$model, NULL))
  stopifnot(near(fit$cv_curve$mae_years, mae), identical(which(fit$cv_curve$selected), best),
            model$lambda == grid[best], all(c("r1", "r2") %in% model$regions),
            setequal(fit$coefficients$phenotype_id, model$regions))

  # The first sample has no observed calls and two previously unseen levels.
  held <- m[rev(rownames(m)), 1:3]
  held[, 1] <- NA_real_
  target <- tibble::tibble(batch = c("Q", "P", "P"), duplicate = c(0, 1, 0),
                           caller = c("unknown", "B", "A"))
  scores <- predict_clock(model, held, target)
  expected <- reference(seq_len(n), held, target$duplicate, grid[seq_len(best)])
  alone <- predict_clock(model, held[model$regions, 1, drop = FALSE], target[1, ])
  stopifnot(near(scores$elastic_net, expected[, best]), near(alone$elastic_net, scores$elastic_net[1]),
            near(scores$covariates_only, tapply(age, alt, mean)[c(1, 2, 1)]),
            all(scores$training_median == median(age)), identical(scores$unseen, c(2L, 0L, 0L)),
            fails(predict_clock(model, held[-match("r1", rownames(held)), ], target)))

  # The balanced factorial design makes each region orthogonal to age in every fold.
  null_m <- rbind(a = rep(c(-1, 1), each = 2, times = 10), b = rep(c(-1, 1), each = 4, times = 5))
  null_fit <- fit_clock(null_m, rep(c(45, 55), 20), tibble::tibble(.rows = 40),
                        character(), rep(1:5, each = 8))
  null_scores <- predict_clock(null_fit$model, matrix(numeric(), 0, 2), tibble::tibble(.rows = 2))
  stopifnot(nrow(null_fit$coefficients) == 0L, null_fit$model$lambda == grid[1],
            near(null_scores$elastic_net, c(50, 50)), near(null_scores$covariates_only, c(50, 50)))

  # For target A, the three paired error changes are 0, 4 and 2 years.
  # Donor a1 has two samples. Each donor's mean change is exactly 2 years.
  p <- expand.grid(i = 1:5, train_ancestry = c("A", "B"), stringsAsFactors = FALSE,
                   model = c("elastic_net", "training_median", "covariates_only")) |>
    dplyr::mutate(
      sample_id = paste0("s", i), donor_id = c("a1", "a1", "a2", "b1", "b2")[i],
      test_ancestry = ifelse(i <= 3, "A", "B"), observed_age = c(40, 41, 65, 50, 70)[i],
      n_train = 40L, unseen = 0L,
      predicted_age = dplyr::case_when(
        model == "training_median" ~ 55, model == "covariates_only" ~ 48,
        train_ancestry == "A" ~ observed_age + c(1, 5, 2, 1, 1)[i],
        TRUE ~ observed_age + c(1, 9, 4, 4, 4)[i]
      )
    )
  metrics <- assess_clocks(p, 200L, 19L)
  clock <- dplyr::filter(metrics, model == "elastic_net")
  ba <- dplyr::filter(clock, train_ancestry == "B", test_ancestry == "A")
  ab <- dplyr::filter(clock, train_ancestry == "A", test_ancestry == "B")
  stopifnot(
    identical(metrics, assess_clocks(p[sample.int(nrow(p)), ], 200L, 19L)),
    ba$n_test == 3L, ba$n_test_donors == 2L, near(ba$mae_years, 14/3),
    near(ba$rmse_years, sqrt(98/3)), ba$medae_years == 4, near(ba$delta_mae_years, 2),
    ba$delta_mae_ci_low == 2, ba$delta_mae_ci_high == 2,
    ba$mae_ci_low == 4, ba$mae_ci_high == 5, ab$delta_mae_years == -3,
    near(ab$predictive_r2, 0.99), near(ab$pearson_r, 1), near(ab$calibration_intercept_years, -1),
    all(is.na(metrics$pearson_r[metrics$model == "training_median"])),
    all(is.na(assess_clocks(p, 0L)$mae_ci_low)),
    fails(assess_clocks(p[-1L, ])), fails(assess_clocks(rbind(p[-1L, ], p[2, ])))
  )
  message("Clock fit, frozen predictions and paired donor resampling passed.")
})
