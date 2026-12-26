# Tests for contrast types and related functionality

test_that("mia_nice ratio contrast works correctly", {
  set.seed(1234)
  res <- mia_nice(data = dat.sim,
             X_names = c("X1", "X2"),
             X_values_1 = c(0, 1), X_values_2 = c(0, 0),
             contrast_type = 'ratio',
             Y_model = Y ~ W + X1 + X2, W_model = W ~ X1 + X2)

  expect_true(!is.na(res$contrast_est))
  expect_true(is.numeric(res$contrast_est))
  expect_equal(res$contrast_type, 'ratio')
  # Ratio should be mean_est_1 / mean_est_2
  expect_equal(res$contrast_est, res$mean_est_1 / res$mean_est_2, tolerance = 1e-10)
})

test_that("mia_nice difference contrast works correctly", {
  set.seed(1234)
  res <- mia_nice(data = dat.sim,
             X_names = c("X1", "X2"),
             X_values_1 = c(0, 1), X_values_2 = c(0, 0),
             contrast_type = 'difference',
             Y_model = Y ~ W + X1 + X2, W_model = W ~ X1 + X2)

  expect_true(!is.na(res$contrast_est))
  expect_true(is.numeric(res$contrast_est))
  expect_equal(res$contrast_type, 'difference')
  # Difference should be mean_est_1 - mean_est_2
  expect_equal(res$contrast_est, res$mean_est_1 - res$mean_est_2, tolerance = 1e-10)
})

test_that("mia_nice contrast_type = 'none' with X_values_2", {
  set.seed(1234)
  res <- mia_nice(data = dat.sim,
             X_names = c("X1", "X2"),
             X_values_1 = c(0, 1), X_values_2 = c(0, 0),
             contrast_type = 'none',
             Y_model = Y ~ W + X1 + X2, W_model = W ~ X1 + X2)

  expect_true(!is.na(res$mean_est_1))
  expect_true(!is.na(res$mean_est_2))
  expect_true(is.na(res$contrast_est))
  expect_equal(res$contrast_type, 'none')
})

test_that("mia_nice default contrast_type when X_values_2 provided", {
  set.seed(1234)
  res <- mia_nice(data = dat.sim,
             X_names = c("X1", "X2"),
             X_values_1 = c(0, 1), X_values_2 = c(0, 0),
             # contrast_type not specified
             Y_model = Y ~ W + X1 + X2, W_model = W ~ X1 + X2)

  expect_equal(res$contrast_type, 'difference')
  expect_true(!is.na(res$contrast_est))
})

test_that("mia_nice bootstrap CI works with ratio contrast", {
  set.seed(1234)
  res <- mia_nice(data = dat.sim,
             X_names = c("X1", "X2"),
             X_values_1 = c(0, 1), X_values_2 = c(0, 0),
             contrast_type = 'ratio',
             Y_model = Y ~ W + X1 + X2, W_model = W ~ X1 + X2)

  set.seed(1234)
  res_ci <- get_CI(res, n_boot = 50, type = 'perc')

  expect_true(!is.null(res_ci$ci_contrast))
  expect_true(inherits(res_ci$ci_contrast, "bootci"))
})

test_that("mia_nice bootstrap CI works with difference contrast", {
  set.seed(1234)
  res <- mia_nice(data = dat.sim,
             X_names = c("X1", "X2"),
             X_values_1 = c(0, 1), X_values_2 = c(0, 0),
             contrast_type = 'difference',
             Y_model = Y ~ W + X1 + X2, W_model = W ~ X1 + X2)

  set.seed(1234)
  res_ci <- get_CI(res, n_boot = 50, type = 'perc')

  expect_true(!is.null(res_ci$ci_contrast))
  expect_true(inherits(res_ci$ci_contrast, "bootci"))
})

test_that("mia_nice bootstrap CI with contrast_type = 'none'", {
  set.seed(1234)
  res <- mia_nice(data = dat.sim,
             X_names = c("X1", "X2"),
             X_values_1 = c(0, 1), X_values_2 = c(0, 0),
             contrast_type = 'none',
             Y_model = Y ~ W + X1 + X2, W_model = W ~ X1 + X2)

  set.seed(1234)
  res_ci <- get_CI(res, n_boot = 50, type = 'perc')

  expect_true(!is.null(res_ci$ci_1))
  expect_true(!is.null(res_ci$ci_2))
  expect_true(is.null(res_ci$ci_contrast))  # No contrast CI when contrast_type = 'none'
})

test_that("bootstrap get_CI exposes lo and hi bounds across interval types", {
  set.seed(1234)
  n <- 150
  dat <- data.frame(X = rep(c(0, 1), length.out = n), W = rbinom(n, 1, 0.5))
  dat$Y <- 1 + 2 * dat$X + dat$W + rnorm(n)

  fit <- mia_ice(
    data = dat,
    X_names = 'X',
    X_values_1 = 1,
    X_values_2 = 0,
    Y_model = Y ~ W + X,
    outer_model = g_hat ~ X
  )

  slot_map <- c(norm = 'normal', basic = 'basic', perc = 'percent', bca = 'bca')
  for (tp in names(slot_map)) {
    set.seed(1234)
    ci <- get_CI(fit, n_boot = 200, type = tp, conf = 0.95, show_progress = FALSE)
    slot <- slot_map[[tp]]

    for (elem in c('ci_1', 'ci_2', 'ci_contrast')) {
      ci_obj <- ci[[elem]]
      expect_s3_class(ci_obj, 'mia_bootci')
      expect_s3_class(ci_obj, 'bootci')
      mat <- ci_obj[[slot]]
      expect_equal(ci_obj$lo, unname(mat[1, ncol(mat) - 1]))
      expect_equal(ci_obj$hi, unname(mat[1, ncol(mat)]))
      expect_true(ci_obj$lo < ci_obj$hi)
    }

    expect_output(print(ci$ci_contrast), "BOOTSTRAP CONFIDENCE INTERVAL CALCULATIONS")
    expect_output(print(ci), "BOOTSTRAP CONFIDENCE INTERVALS FOR MIA METHOD")
  }
})

test_that("mia_nice bootstrap CIs expose lo and hi bounds", {
  set.seed(1234)
  res <- mia_nice(
    data = dat.sim,
    X_names = c("X1", "X2"),
    X_values_1 = c(0, 1), X_values_2 = c(0, 0),
    Y_model = Y ~ W + X1 + X2, W_model = W ~ X1 + X2
  )

  set.seed(1234)
  res_ci <- get_CI(res, n_boot = 50, type = 'perc', show_progress = FALSE)

  expect_equal(res_ci$ci_1$lo, res_ci$ci_1$percent[4])
  expect_equal(res_ci$ci_1$hi, res_ci$ci_1$percent[5])
  expect_equal(res_ci$ci_2$lo, res_ci$ci_2$percent[4])
  expect_equal(res_ci$ci_2$hi, res_ci$ci_2$percent[5])
  expect_equal(res_ci$ci_contrast$lo, res_ci$ci_contrast$percent[4])
  expect_equal(res_ci$ci_contrast$hi, res_ci$ci_contrast$percent[5])
})

