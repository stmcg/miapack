get_aipw_CI <- function(mia_res, conf, type = 'wald'){
  if (type == 'wald_log' &&
      (is.null(mia_res$X_values_2) || mia_res$contrast_type != 'ratio')){
    stop("The confidence interval type 'wald_log' can only be used when estimating a ratio.", call. = FALSE)
  }
  n_folds <- length(mia_res$fit_outer)
  if (n_folds == 1 && (mia_res$Y_method == 'SuperLearner' ||
                       mia_res$pi_method == 'SuperLearner')){
    message("Note: SuperLearner is used to estimate one or both nuisance functions and cross fitting is not performed. Cross fitting is recommended for constructing confidence intervals when using SuperLearner.")
  }
  mean_names <- 'mean_est_1'
  if (!is.null(mia_res$X_values_2)){
    mean_names <- c(mean_names, 'mean_est_2')
  }

  # Obtaining the covariance matrix of the conditional mean estimates
  # within each fold
  vcov_mean_fold <- lapply(mia_res$fit_outer, function(fit_outer){
    if (anyNA(stats::coef(fit_outer))){
      stop("Confidence intervals cannot be computed because the outer regression model does not have full rank. Consider simplifying 'outer_model' or using fewer folds.", call. = FALSE)
    }
    if (fit_outer$df.residual <= 0){
      stop("Confidence intervals cannot be computed because the outer regression model has zero residual degrees of freedom. Consider simplifying 'outer_model' or using fewer folds.", call. = FALSE)
    }
    V <- sandwich::vcovHC(fit_outer, type = 'HC0')
    D <- get_aipw_design(X_values = mia_res$X_values_1,
                         X_names = mia_res$X_names, fit_outer = fit_outer)
    if (!is.null(mia_res$X_values_2)){
      D <- rbind(D, get_aipw_design(X_values = mia_res$X_values_2,
                                    X_names = mia_res$X_names,
                                    fit_outer = fit_outer))
    }
    D <- D[, colnames(V), drop = FALSE]
    V_mean <- D %*% V %*% t(D)
    dimnames(V_mean) <- list(mean_names, mean_names)
    return(V_mean)
  })

  # Combining the fold-specific covariance matrices
  vcov_mean <- Reduce('+', vcov_mean_fold) / n_folds^2

  # Constructing confidence intervals
  se <- sqrt(diag(vcov_mean))
  z <- stats::qnorm((1 + conf) / 2)
  ci_1 <- get_aipw_wald_ci(mia_res$mean_est_1, se[1], z)
  ci_2 <- NULL; ci_contrast <- NULL
  if (!is.null(mia_res$X_values_2)){
    ci_2 <- get_aipw_wald_ci(mia_res$mean_est_2, se[2], z)
    if (mia_res$contrast_type != 'none'){
      var_1 <- vcov_mean[1, 1]
      var_2 <- vcov_mean[2, 2]
      cov_12 <- vcov_mean[1, 2]

      if (mia_res$contrast_type == 'difference'){
        var_contrast <- var_1 + var_2 - 2 * cov_12
      } else if (mia_res$contrast_type == 'ratio'){
        if (isTRUE(mia_res$mean_est_2 == 0)){
          stop("The confidence interval for the ratio cannot be computed because the denominator is zero.", call. = FALSE)
        }
        if (!is.finite(mia_res$contrast_est)){
          stop("The confidence interval for the ratio cannot be computed because the estimated ratio is not finite.", call. = FALSE)
        }

        # Applying the delta method
        mu_1 <- mia_res$mean_est_1
        mu_2 <- mia_res$mean_est_2
        var_contrast <- var_1 / mu_2^2 +
          mu_1^2 * var_2 / mu_2^4 -
          2 * mu_1 * cov_12 / mu_2^3
      }
      se_contrast <- sqrt(var_contrast)
      se <- c(se, contrast_est = se_contrast)
      if (type == 'wald_log'){
        if (mia_res$contrast_est <= 0){
          stop("The confidence interval cannot be constructed on the log scale because the estimated ratio is not positive.", call. = FALSE)
        }
        se_log <- se_contrast / mia_res$contrast_est
        ci_contrast <- exp(get_aipw_wald_ci(log(mia_res$contrast_est), se_log, z))
      } else {
        ci_contrast <- get_aipw_wald_ci(mia_res$contrast_est, se_contrast, z)
      }
    }
  }
  names(se) <- c(mean_names, if (!is.null(ci_contrast)) 'contrast_est')
  out <- list(ci_1 = ci_1, ci_2 = ci_2, ci_contrast = ci_contrast,
              bres = NULL, n_boot = NULL, type = type, conf = conf,
              mia_res = mia_res, vcov_mean = vcov_mean,
              vcov_mean_fold = vcov_mean_fold, se = se)
  class(out) <- 'mia_ci'
  return(out)
}

# Constructing the design vector from the fitted outer regression.
get_aipw_design <- function(X_values, X_names, fit_outer){
  if (length(X_names) == 0){
    D <- matrix(1, nrow = 1, dimnames = list(NULL, '(Intercept)'))
  } else {
    df_pred <- data.frame(matrix(X_values, nrow = 1))
    colnames(df_pred) <- X_names
    terms_rhs <- stats::delete.response(stats::terms(fit_outer))
    mf <- stats::model.frame(terms_rhs, data = df_pred,
                             xlev = fit_outer$xlevels,
                             na.action = stats::na.pass)
    D <- stats::model.matrix(terms_rhs, data = mf,
                             contrasts.arg = fit_outer$contrasts)
  }
  return(D)
}

get_aipw_wald_ci <- function(est, se, z){
  return(c(lower = unname(est - z * se), upper = unname(est + z * se)))
}
