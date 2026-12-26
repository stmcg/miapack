#' Confidence intervals for MIA
#'
#' This function constructs confidence intervals around the conditional mean estimates and contrasts obtained by \code{\link{mia_nice}}, \code{\link{mia_ice}}, or \code{\link{mia_aipw}}. For the NICE and ICE approaches, this function applies nonparametric bootstrap using the \code{\link[boot]{boot}} and \code{\link[boot]{boot.ci}} functions from the \pkg{boot} package. For the AIPW approach, this function constructs Wald confidence intervals using a robust sandwich variance estimator (see Details).
#'
#' @param mia_res Output from the \code{\link{mia_nice}}, \code{\link{mia_ice}}, or \code{\link{mia_aipw}} function.
#' @param n_boot Numeric scalar specifying the number of bootstrap replicates to use. Only used for the NICE and ICE approaches.
#' @param type Character string specifying the type of confidence interval. For the NICE and ICE approaches, the options are \code{"norm"}, \code{"basic"}, \code{"perc"} (default), and \code{"bca"}. For the AIPW approach, the options are \code{"wald"} (default) and \code{"wald_log"} (see Details). If \code{NULL}, the default for the corresponding approach is used.
#' @param conf Numeric scalar specifying the level of the confidence interval. The default is \code{0.95}.
#' @param boot_args A list of additional arguments to pass to the \code{\link[boot]{boot}} function. Note that this includes parallelization options. Only used for the NICE and ICE approaches.
#' @param boot.ci_args A list of additional arguments to pass to the \code{\link[boot]{boot.ci}} function. Only used for the NICE and ICE approaches.
#' @param show_progress Logical scalar indicating whether to show a progress bar during bootstrap. Default is \code{TRUE}. The progress bar will not be displayed when parallelization is used. Only used for the NICE and ICE approaches.
#'
#' @return An object of class "mia_ci". This object is a list with the following elements:
#' \item{ci_1}{Confidence interval around the mean under \code{X_values_1}. An object of class \code{"mia_bootci"} (inheriting from \code{"bootci"}) with elements \code{lo} and \code{hi} for the lower and upper confidence limits (in addition to the standard \code{"bootci"} elements) for the NICE and ICE approaches, and a numeric vector containing the lower and upper limits for the AIPW approach.}
#' \item{ci_2}{Confidence interval around the mean under \code{X_values_2} (if applicable). Same format as \code{ci_1}.}
#' \item{ci_contrast}{Confidence interval around the contrast between the means under \code{X_values_1} and \code{X_values_2} (if applicable). Same format as \code{ci_1}.}
#' \item{bres}{An object of class "boot" containing the output of the \code{\link[boot]{boot}} function for the NICE and ICE approaches. Users can access the bootstrap replicates through the element \code{t} in this object. \code{NULL} for the AIPW approach.}
#' \item{vcov_mean}{Estimated variance-covariance matrix of the conditional mean estimate(s) (AIPW approach only).}
#' \item{vcov_mean_fold}{List of the variance-covariance matrices of the conditional mean estimate(s) within each fold (AIPW approach only).}
#' \item{se}{Named numeric vector of estimated standard errors for the conditional mean estimate(s) and contrast (if applicable) on the original scale (AIPW approach only).}
#' \item{...}{additional elements}
#'
#' @details
#' \strong{Confidence intervals for the AIPW approach:}
#'
#' Wald confidence intervals are constructed using variance estimates based on the
#' empirical second moments of the estimated influence functions. This corresponds
#' to using a sandwich variance estimator for the outer regression. The delta
#' method is used to estimate the variance of contrasts.
#'
#' Cross fitting is typically employed when estimating the nuisance functions
#' using data-adaptive methods such as SuperLearner. In this case, the
#' variance-covariance matrix of the conditional mean estimates is obtained by
#' summing the fold-specific covariance matrices and dividing by the squared
#' number of folds.
#'
#' Note that the validity of these confidence intervals relies on sufficiently fast
#' convergence of both nuisance function estimators to the true nuisance functions
#' (e.g., at rates of \eqn{o_p(n^{-1/4})} in L2 norm when cross fitting is performed),
#' in addition to other regularity conditions. See Section 4.2 of the supplement
#' of Mathur et al. (2026) for further discussion.
#'
#' When estimating a ratio, the confidence interval for the ratio can be
#' constructed on the log scale and back-transformed to the original scale
#' by specifying \code{type = "wald_log"}.
#'
#' @seealso \code{\link{mia_nice}}, \code{\link{mia_ice}}, \code{\link{mia_aipw}},
#' \code{\link{print.mia_ci}}
#'
#' @references
#' Mathur MB, Seaman S, Zhang W, McGrath S, Shpitser I. (2026). \emph{Estimating conditional means under missingness-not-at-random with incomplete auxiliary variables}. \doi{10.13140/RG.2.2.30750.19524}.
#'
#' @examples
#' set.seed(1234)
#' res <- mia_nice(data = dat.sim,
#'                 X_names = c("X1", "X2"),
#'                 X_values_1 = c(0, 1), X_values_2 = c(0, 0),
#'                 Y_model = Y ~ W + X1 + X2, W_model = W ~ X1 + X2)
#' res_ci <- get_CI(mia_res = res, n_boot = 50, type = 'perc')
#' res_ci
#'
#' ## Example with parallelization
#' res_par <- get_CI(res, n_boot = 100, type = 'perc',
#'                  boot_args = list(parallel = "snow", ncpus = 2))
#'
#' ## Confidence intervals for the AIPW approach
#' res_aipw <- mia_aipw(data = dat.sim,
#'                     X_names = c("X1", "X2"),
#'                     X_values_1 = c(0, 1), X_values_2 = c(0, 0),
#'                     Y_model = Y ~ W + X1 + X2,
#'                     pi_model = R_Y ~ W + X1 + X2,
#'                     outer_model = psi_hat ~ X1 * X2)
#' get_CI(res_aipw)
#'
#' @export
#'
get_CI <- function(mia_res, n_boot = 1000, type = NULL, conf = 0.95,
                   boot_args = list(), boot.ci_args = list(), show_progress = TRUE) {
  # Setting the default type of confidence interval based on the MIA estimator
  if (!is.null(mia_res$method) && mia_res$method == 'aipw'){
    if (is.null(type)){
      type <- 'wald'
    }
    if (!identical(type, 'wald') && !identical(type, 'wald_log')){
      stop("The argument 'type' must be set to either 'wald' or 'wald_log' for the AIPW approach.", call. = FALSE)
    }
    if (!is.numeric(conf) || length(conf) != 1 || !is.finite(conf) ||
        conf <= 0 || conf >= 1){
      stop("The argument 'conf' must be a numeric scalar between 0 and 1 (exclusive).", call. = FALSE)
    }
    return(get_aipw_CI(mia_res = mia_res, conf = conf, type = type))
  }
  if (is.null(type)){
    type <- 'perc'
  }

  # Error checking for misunderstandings about how arguments are passed into the boot and boot.ci functions
  if (length(type) > 1){
    stop("The argument 'type' must be of length 1.", call. = FALSE)
  }
  if (length(conf) > 1){
    stop("The argument 'conf' must be of length 1.", call. = FALSE)
  }
  if (!type %in% c('norm', 'basic', 'perc', 'bca')){
    stop("The argument 'type' must be set to either 'norm', 'basic', 'perc', or 'bca'.", call. = FALSE)
  }
  if ('R' %in% names(boot_args)){
    warning("The element 'R' in the argument 'boot_args' is not used. The number of bootstrap replicates is instead specified by the argument 'n_boot' in the get_CI function", call. = FALSE)
  }
  if ('type' %in% names(boot.ci_args)){
    warning("The element 'type' in the argument 'boot.ci_args' is not used. The type of confidence interval is instead specified by the argument 'type' in the get_CI function", call. = FALSE)
  }
  if ('conf' %in% names(boot.ci_args)){
    warning("The element 'conf' in the argument 'boot.ci_args' is not used. The level of confidence interval is instead specified by the argument 'conf' in the get_CI function", call. = FALSE)
  }

  # Create progress bar for bootstrap (if requested)
  parallel_enabled <- (!is.null(boot_args$parallel) &&
                         boot_args$parallel %in% c("multicore", "snow")) ||
    !is.null(boot_args$cl)

  if (show_progress && n_boot > 1 && !parallel_enabled) {
    pb <- progress::progress_bar$new(
      format = "  Bootstrapping [:bar] :percent | Elapsed: :elapsed | Time Remaining: :eta",
      total = n_boot, clear = FALSE, width = 80, show_after = 0
    )
  } else {
    pb <- NULL
  }

  boot_func <- function(data, i){
    dat_boot    <- data[i, ]
    if (!is.null(mia_res$method) && mia_res$method == 'ice'){
      fit <- mia_ice(data = dat_boot,
                     X_names = mia_res$X_names,
                     X_values_1 = mia_res$X_values_1,
                     X_values_2 = mia_res$X_values_2,
                     contrast_type = mia_res$contrast_type,
                     Y_model = mia_res$Y_model,
                     Y_type = mia_res$Y_type,
                     outer_model = mia_res$outer_model)
    } else {
      fit <- mia_nice(data = dat_boot,
                 X_names = mia_res$X_names,
                 X_values_1 = mia_res$X_values_1,
                 X_values_2 = mia_res$X_values_2,
                 contrast_type = mia_res$contrast_type,
                 Y_model = mia_res$Y_model,
                 W_model = mia_res$W_model,
                 Y_type = mia_res$Y_type, W_type = mia_res$W_type,
                 n_mc = mia_res$n_mc)
    }
    if (!is.null(mia_res$X_values_2)){
      if (mia_res$contrast_type == 'none'){
        out <- c(fit$mean_est_1, fit$mean_est_2)
      } else {
        out <- c(fit$mean_est_1, fit$mean_est_2, fit$contrast_est)
      }
    } else {
      out <- c(fit$mean_est_1)
    }

    # Update progress bar
    if (!is.null(pb) && !pb$finished) {
      pb$tick()
    }

    return(out)
  }

  boot_args$data <- mia_res$data
  boot_args$statistic <- boot_func
  boot_args$R <- n_boot
  bres <- do.call(boot::boot, boot_args)
  bres$call <- quote(do.call(boot::boot, boot_args))

  boot.ci_args$boot.out <- bres
  boot.ci_args$type <- type
  boot.ci_args$conf <- conf
  if (type == 'bca' &
      boot.ci_args$boot.out$R < nrow(boot.ci_args$boot.out$data) &
      !('L' %in% names(boot.ci_args))){
    # The default type "reg" fails in this setting. Changing to type = "jack"
    message(paste0("Using jackknife to estimate the acceleration parameter in the BCa interval because the number of bootstrap replicates is smaller than the sample size. This step can be computationally intensive. Consider increasing the number of bootstrap replicates to be larger than the sample size to avoid using jackknife."))
  }
  ci_1 <- bca_safe_ci(boot.ci_args, index = 1)
  ci_2 <- NULL; ci_contrast <- NULL
  if (!is.null(mia_res$X_values_2)){
    ci_2 <- bca_safe_ci(boot.ci_args, index = 2)
    if (mia_res$contrast_type != 'none'){
      ci_contrast <- bca_safe_ci(boot.ci_args, index = 3)
    }
  }

  out <- list(ci_1 = ci_1, ci_2 = ci_2, ci_contrast = ci_contrast, bres = bres,
              n_boot = n_boot, type = type, conf = conf, mia_res = mia_res)
  class(out) <- 'mia_ci'

  return(out)

}

bca_safe_ci <- function(boot.ci_args, index){
  boot.ci_args$index <- index

  if (boot.ci_args$type == 'bca'){
    cis <- tryCatch({
      if (boot.ci_args$boot.out$R < nrow(boot.ci_args$boot.out$data) &
          !('L' %in% names(boot.ci_args))){
        boot.ci_args$L <- boot::empinf(boot.ci_args$boot.out,
                                       type = "jack", index = index)
      }
      do.call(boot::boot.ci, boot.ci_args)
    },
    error = function(e) {
      if (index == 1){
        error_message_temp <- 'X_values_1'
      } else if (index == 2){
        error_message_temp <- 'X_values_2'
      } else if (index == 3){
        error_message_temp <- 'the contrast between X_values_1 and X_values_2'
      }
      message(paste0("Error in obtaining the adjusted bootstrap percentile (BCa) interval corresponding to ", error_message_temp, ". The percentile method will be used instead. Error message from the boot::boot.ci function: ", conditionMessage(e)))
      boot.ci_args$type <- 'perc'
      do.call(boot::boot.ci, boot.ci_args)
    })
  } else {
    cis <- do.call(boot::boot.ci, boot.ci_args)
  }
  if (is.null(cis)){
    return(NULL)
  }
  cis$call <- quote(do.call(boot::boot.ci, boot.ci_args))
  ci_bounds <- utils::tail(as.numeric(cis[[4]]), 2)
  cis$lo <- ci_bounds[1]
  cis$hi <- ci_bounds[2]
  class(cis) <- c('mia_bootci', class(cis))
  return(cis)
}
