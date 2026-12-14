test_that("get_CI combines the fold-specific AIPW covariance matrices", {
  set.seed(1234)
  res <- mia_aipw(data = dat.sim,
                  X_names = c("X1", "X2"),
                  X_values_1 = c(0, 1), X_values_2 = c(0, 0),
                  Y_model = Y ~ W + X1 + X2,
                  pi_model = R_Y ~ W + X1 + X2,
                  outer_model = psi_hat ~ X1 * X2,
                  n_folds = 5)
  res_ci <- get_CI(res, conf = 0.90)
  # Computing the HC0 covariance matrices directly from the design
  # matrices and residuals, independently of sandwich::vcovHC()
  D <- rbind(c(1, 0, 1, 0), c(1, 0, 0, 0))
  V_fold <- lapply(res$fit_outer, function(fit){
    B <- stats::model.matrix(fit)
    e <- stats::residuals(fit)
    A <- solve(crossprod(B))
    V <- A %*% crossprod(B * e) %*% A
    D %*% V %*% t(D)
  })
  V <- Reduce('+', V_fold) / res$n_folds^2
  expect_s3_class(res_ci, 'mia_ci')
  expect_equal(res_ci$type, 'wald')
  expect_null(res_ci$bres)
  expect_equal(unname(res_ci$vcov_mean), unname(V), tolerance = 1e-10)
  expect_equal(unname(res_ci$se[1:2]), sqrt(diag(unname(V))), tolerance = 1e-10)
  se_diff <- sqrt(drop(t(c(1, -1)) %*% V %*% c(1, -1)))
  expect_equal(unname(res_ci$se['contrast_est']), se_diff, tolerance = 1e-10)
  z <- stats::qnorm(0.95)
  expect_equal(unname(res_ci$ci_1), res$mean_est_1 + c(-1, 1) * z * sqrt(V[1, 1]))
  expect_equal(unname(res_ci$ci_2), res$mean_est_2 + c(-1, 1) * z * sqrt(V[2, 2]))
  expect_equal(unname(res_ci$ci_contrast), res$contrast_est + c(-1, 1) * z * se_diff)
  expect_output(print(res_ci), "WALD CONFIDENCE INTERVALS")
  expect_error(get_CI(res, type = 'perc'), "wald")
  expect_error(get_CI(res, conf = 1), "conf")
})

test_that("get_CI applies the delta method to the ratio of averaged means", {
  set.seed(1234)
  # Using simulated data with a denominator bounded away from zero
  dat <- data.frame(X = rnorm(1000), W = rnorm(1000))
  dat$Y <- 5 + dat$X + dat$W + rnorm(1000)
  dat$Y[runif(1000) < 0.2] <- NA
  res <- mia_aipw(data = dat, X_names = 'X',
                  X_values_1 = 1, X_values_2 = 0,
                  contrast_type = 'ratio', Y_model = Y ~ X + W,
                  pi_model = R_Y ~ X + W, outer_model = psi_hat ~ X,
                  n_folds = 5)
  res_ci <- get_CI(res)
  g <- c(1 / res$mean_est_2, -res$mean_est_1 / res$mean_est_2^2)
  se_ratio <- sqrt(drop(t(g) %*% res_ci$vcov_mean %*% g))
  expect_equal(unname(res_ci$se['contrast_est']), se_ratio)
  expect_equal(unname(res_ci$ci_contrast),
               res$contrast_est + c(-1, 1) * stats::qnorm(0.975) * se_ratio)
  # The covariance between the two means is not generally zero.
  expect_true(abs(res_ci$vcov_mean[1, 2]) > 1e-8)

  # Constructing the confidence interval on the log scale
  res_ci_log <- get_CI(res, type = 'wald_log')
  g_log <- c(1 / res$mean_est_1, -1 / res$mean_est_2)
  se_log <- sqrt(drop(t(g_log) %*% res_ci$vcov_mean %*% g_log))

  expect_equal(unname(res_ci_log$ci_contrast),
               exp(log(res$contrast_est) + c(-1, 1) * stats::qnorm(0.975) * se_log))
  expect_equal(res_ci_log$type, 'wald_log')
  expect_equal(res_ci_log$ci_1, res_ci$ci_1)
  expect_equal(res_ci_log$ci_2, res_ci$ci_2)
  expect_equal(res_ci_log$se, res_ci$se)
  expect_equal(res_ci_log$vcov_mean, res_ci$vcov_mean)
  expect_output(print(res_ci_log), "WALD CONFIDENCE INTERVALS")

  # Checking that nonpositive ratio estimates are not supported
  # when constructing confidence intervals on the log scale
  res_neg <- res
  res_neg$mean_est_1 <- -abs(res$mean_est_1)
  res_neg$contrast_est <- res_neg$mean_est_1 / res_neg$mean_est_2
  expect_error(get_CI(res_neg, type = 'wald_log'), "not positive")
  expect_true(all(is.finite(get_CI(res_neg)$ci_contrast)))

  res_zero <- res
  res_zero$mean_est_1 <- 0
  res_zero$contrast_est <- 0
  expect_error(get_CI(res_zero, type = 'wald_log'), "not positive")
})

test_that("get_CI supports AIPW marginal means without cross fitting", {
  res <- mia_aipw(data = dat.sim, X_names = character(0),
                  X_values_1 = numeric(0), Y_model = Y ~ W,
                  pi_model = R_Y ~ W, outer_model = psi_hat ~ 1,
                  n_folds = 1)
  res_ci <- get_CI(res)
  psi <- res$psi_hat[!is.na(res$psi_hat)]
  m <- length(psi)
  V <- sum((psi - mean(psi))^2) / m^2
  expect_equal(unname(res_ci$vcov_mean[1, 1]), V, tolerance = 1e-10)
  expect_null(res_ci$ci_2)
  expect_null(res_ci$ci_contrast)
  expect_output(print(res_ci), "marginal")
})

test_that("get_CI evaluates the design basis separately in each AIPW fold", {
  set.seed(1234)
  dat <- data.frame(X = rnorm(1000), W = rnorm(1000))
  dat$Y <- 3 + dat$X^2 + dat$W + rnorm(1000)
  dat$Y[runif(1000) < 0.2] <- NA
  res <- mia_aipw(data = dat, X_names = 'X',
                  X_values_1 = 1, X_values_2 = 0,
                  contrast_type = 'none', Y_model = Y ~ X + I(X^2) + W,
                  pi_model = R_Y ~ X + W,
                  outer_model = psi_hat ~ poly(X, 2), n_folds = 5)
  res_ci <- get_CI(res)
  V_fold <- lapply(res$fit_outer, function(fit){
    # The rows of the prediction matrix depend on the fold-specific basis.
    D <- get_aipw_design(1, 'X', fit)
    expect_equal(as.numeric(D %*% stats::coef(fit)),
                 as.numeric(stats::predict(fit, newdata = data.frame(X = 1))))
    D <- rbind(D, get_aipw_design(0, 'X', fit))
    D %*% sandwich::vcovHC(fit, type = 'HC0') %*% t(D)
  })
  expect_equal(unname(res_ci$vcov_mean),
               unname(Reduce('+', V_fold) / res$n_folds^2))
  expect_null(res_ci$ci_contrast)
  expect_length(res_ci$se, 2)
})

test_that("get_CI supports cross-fitted SuperLearner nuisance estimators", {
  skip_if_not_installed('SuperLearner')
  set.seed(1234)
  res <- mia_aipw(data = dat.sim, X_names = c('X1', 'X2'),
                  X_values_1 = c(0, 1), Y_model = Y ~ W + X1 + X2,
                  pi_model = R_Y ~ W + X1 + X2,
                  outer_model = psi_hat ~ X1 * X2,
                  Y_method = 'SuperLearner', pi_method = 'SuperLearner',
                  Y_SL_library = 'SL.glm', pi_SL_library = 'SL.glm',
                  n_folds = 2)
  seed_before <- .Random.seed
  res_ci <- get_CI(res)
  expect_true(all(is.finite(res_ci$ci_1)))
  expect_identical(.Random.seed, seed_before)
})
