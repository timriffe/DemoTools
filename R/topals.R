# Author: Ilya Kashnitsky
# TOPALS relational model of mortality, fit by penalized Poisson likelihood.
# Ported from https://github.com/ikashnitsky/mun-non-surv (src/1-own-functions.R),
# which in turn follows Carl Schmertmann's implementation
# https://github.com/schmert/TOPALS/blob/master/TOPALS_fitting_with_grouped_data.pdf
###############################################################################

#' Fit the TOPALS relational mortality model
#'
#' @description Estimate a smooth single-year-of-age schedule of log death rates
#' from (possibly sparse and age-grouped) death counts and exposures by modelling
#' deviations from a standard schedule as a linear spline. Designed for small
#' populations (e.g. municipalities) where raw rates are too noisy to use directly.
#'
#' @details TOPALS was introduced for fertility by \insertCite{beer2011new;textual}{DemoTools}
#' and extended to mortality by \insertCite{beer2012smoothing;textual}{DemoTools}. It models single-age log mortality as
#' \deqn{\log \mu = s + B \alpha,}{log(mu) = std + B alpha,}
#' where \eqn{s} is the standard `std`, \eqn{B} is a linear B-spline basis with knots at `knot_positions`, and
#' \eqn{\alpha} is a vector of offsets from the standard at the knots. Following
#' \insertCite{gonzaga2016estimating;textual}{DemoTools}, \eqn{\alpha} is estimated by
#' maximizing a penalized Poisson log-likelihood for the observed (possibly
#' age-grouped) deaths, where the expected rate in each age group is the
#' unweighted mean of the single-age rates it contains (i.e. exposure is assumed
#' to be uniform within groups). A quadratic penalty with precision `penalty_precision`
#' on the first differences of \eqn{\alpha} pulls the fitted schedule toward the
#' shape of the standard. The penalty does not constrain the overall level, so a
#' standard that differs from the target only by a constant on the log scale is
#' recovered exactly. Estimation is via Newton-Raphson iterations starting from
#' \eqn{\alpha = 0} (i.e. from the standard itself).
#'
#' Single ages are `0:(length(std) - 1)`. The splines boundary knots are the first
#' and last of these ages. Include `0` in `knot_positions` (as in the default) to let
#' the fit deviate from the standard at age 0; otherwise the infant rate is fixed
#' to the standard.
#'
#' Age groups with zero exposure carry no information and are dropped from the
#' likelihood (with a warning if they contain deaths).
#'
#' A common choice for `std` is a smoothed national or pooled-country schedule. The
#' standard itself can be produced by fitting TOPALS to national data with a broader
#' (e.g. multi-country) schedule as the standard, as in \insertCite{kashnitsky2025nonsurvival;textual}{DemoTools}.
#' The vignette `vignette("topals_with_demotools", package = "DemoTools")` walks through this
#' workflow for Danish municipalities (data in [dk_mun_counts] and [hmd_std_logmx]).
#' For a Bayesian version of TOPALS for areas with defective vital records, see
#' \insertCite{schmertmann2018bayesian;textual}{DemoTools}.
#'
#' @param Deaths numeric. Death counts, one per age group defined by `age_group_bounds`.
#' @param Exposures numeric. Person-years of exposure, one per age group.
#' @param std numeric. Standard schedule of single-age **log** death rates for ages `0:(length(std) - 1)`.
#' @param age_group_bounds integer. Increasing age group boundaries: group `g` covers
#'   single ages `age_group_bounds[g]` to `age_group_bounds[g + 1] - 1`. Must lie within
#'   `0:length(std)`. Default `0:length(std)`, i.e. single-year age groups.
#' @param knot_positions numeric. Ages of the linear spline knots. Default `c(0, 1, 10, 20, 40, 70)`.
#' @param penalty_precision numeric. Precision of the penalty on first differences of the
#'   spline offsets. Larger values force the fit closer to the shape of the standard. Default `2`.
#' @param max_iter integer. Maximum number of Newton-Raphson iterations. Default `50`.
#' @param alpha_tol numeric. Convergence tolerance: iterations stop once all offsets change by
#'   less than this amount. Default `5e-5`.
#'
#' @return A list with components:
#'   * `Age` integer. Single ages `0:(length(std) - 1)`.
#'   * `logmx` numeric. Fitted single-age log death rates.
#'   * `mx` numeric. Fitted single-age death rates, `exp(logmx)`.
#'   * `logmx_se` numeric. Approximate standard errors of `logmx`, from `covar`.
#'   * `alpha` numeric. Estimated offsets from the standard at the knots.
#'   * `covar` matrix. Approximate posterior covariance matrix of `alpha`.
#'   * `Qvalue` numeric. Penalized log-likelihood at the solution.
#'   * `converged` logical. Whether the convergence criterion was met.
#'   * `n_iter` integer. Number of iterations performed.
#'   * `Deaths`, `Exposures`, `std`, `age_group_bounds`, `knot_positions` echoed inputs.
#'   * `B` matrix. The linear B-spline basis (ages in rows, knots in columns).
#'
#' @references
#' \insertAllCited{}
#'
#' @importFrom splines bs
#' @export
#' @examples
#' # Standard: Swedish 2010 rates, log-linearly interpolated to single ages 0-99
#' swe   <- mA_swe[mA_swe$Date == as.Date("2010-07-01") & mA_swe$Sex == "f", ]
#' std   <- stats::approx(swe$Age, log(swe$nMx), xout = 0:99)$y
#'
#' # A small population with higher mortality than the standard
#' set.seed(1)
#' Exposures <- rep(500, 100)
#' true_mx   <- exp(std + 0.3)
#' Deaths    <- stats::rpois(100, Exposures * true_mx)
#'
#' fit <- topals_fit(Deaths, Exposures, std)
#' fit$converged
#'
#' # Same data observed in 5-year age groups
#' bounds <- seq(0, 100, by = 5)
#' grp    <- findInterval(0:99, bounds)
#' fit5   <- topals_fit(
#'   Deaths    = tapply(Deaths, grp, sum),
#'   Exposures = tapply(Exposures, grp, sum),
#'   std       = std,
#'   age_group_bounds = bounds
#' )
#'
#' \dontrun{
#' plot(0:99, log(Deaths / Exposures), pch = 16, col = "grey60",
#'      xlab = "Age", ylab = "log death rate")
#' lines(0:99, std, lty = 2)
#' lines(0:99, log(true_mx), col = "grey30")
#' lines(fit$Age, fit$logmx, col = "#33BABA", lwd = 3)
#' lines(fit5$Age, fit5$logmx, col = "#B5223B", lwd = 2)
#' legend("topleft", bty = "n", lty = c(2, 1, 1, 1), lwd = c(1, 1, 3, 2),
#'        col = c("black", "grey30", "#33BABA", "#B5223B"),
#'        legend = c("standard", "true", "TOPALS, single ages", "TOPALS, 5-year groups"))
#' }
topals_fit <- function(Deaths,
                       Exposures,
                       std,
                       age_group_bounds = 0:length(std),
                       knot_positions = c(0, 1, 10, 20, 40, 70),
                       penalty_precision = 2,
                       max_iter = 50,
                       alpha_tol = 5e-5) {

  # ---- checks ---------------------------------------------------------------
  stopifnot(
    is.numeric(std), all(is.finite(std)),
    is.numeric(Deaths), is.numeric(Exposures),
    is.numeric(age_group_bounds),
    is.numeric(knot_positions),
    is.numeric(penalty_precision), length(penalty_precision) == 1,
    penalty_precision >= 0,
    max_iter >= 1, alpha_tol > 0
  )

  # drop dims/names (e.g. 1-d arrays from tapply()) to keep algebra conformable
  Deaths    <- as.numeric(Deaths)
  Exposures <- as.numeric(Exposures)
  std       <- as.numeric(std)

  ## single years of age from 0 to (A-1)
  A   <- length(std)
  age <- 0:(A - 1)

  G <- length(age_group_bounds) - 1
  if (G < 1 || any(diff(age_group_bounds) <= 0) ||
      any(age_group_bounds != round(age_group_bounds))) {
    stop("`age_group_bounds` must be strictly increasing integers.")
  }
  if (min(age_group_bounds) < 0 || max(age_group_bounds) > A) {
    stop("`age_group_bounds` must lie within 0:length(std).")
  }
  if (length(Deaths) != G || length(Exposures) != G) {
    stop("`Deaths` and `Exposures` must have one value per age group, ",
         "i.e. length(age_group_bounds) - 1 = ", G, ".")
  }
  if (any(!is.finite(Deaths)) || any(!is.finite(Exposures))) {
    stop("`Deaths` and `Exposures` must not contain missing or infinite values.")
  }
  if (any(Deaths < 0) || any(Exposures < 0)) {
    stop("`Deaths` and `Exposures` must be non-negative.")
  }
  if (any(knot_positions < 0) || any(knot_positions >= max(age))) {
    stop("`knot_positions` must lie within [0, length(std) - 1).")
  }

  # ---- design -----------------------------------------------------------------
  ## B is an AxK matrix. Each column is a linear B-spline basis function
  B <- splines::bs(age, knots = knot_positions, degree = 1)
  B <- matrix(B, nrow = A, dimnames = list(age, NULL))
  K <- ncol(B)

  D1 <- diff(diag(K), differences = 1)
  P  <- penalty_precision * crossprod(D1)

  ## weighting matrix for mortality rates (assumes uniform
  ## distribution of single-year ages within groups)
  lower <- utils::head(age_group_bounds, -1)
  upper <- age_group_bounds[-1]
  W <- matrix(
    0,
    nrow = G,
    ncol = A,
    dimnames = list(lower, age)
  )
  for (g in seq_len(G)) {
    W[g, age >= lower[g] & age < upper[g]] <- 1 / (upper[g] - lower[g])
  }

  ## groups without exposure carry no information
  keep <- Exposures > 0
  if (!any(keep)) {
    stop("All `Exposures` are zero.")
  }
  if (any(Deaths[!keep] > 0)) {
    warning("Deaths in age groups with zero exposure are ignored.")
  }
  N  <- Exposures[keep]
  D  <- Deaths[keep]
  Wk <- W[keep, , drop = FALSE]

  ## penalized log lik function
  Q <- function(alpha) {
    M <- as.vector(Wk %*% exp(std + B %*% alpha))
    likelihood <- sum(D * log(M) - N * M)
    penalty    <- 1 / 2 * as.vector(t(alpha) %*% P %*% alpha)
    likelihood - penalty
  }

  ## next alpha vector as a function of current alpha
  next_alpha <- function(alpha) {
    mu   <- as.vector(exp(std + B %*% alpha))
    M    <- as.vector(Wk %*% mu)
    Dhat <- N * M
    X    <- Wk %*% (mu * B)          # = W diag(mu) B
    w    <- N / M                    # diagonal of the weight matrix
    y    <- (D - Dhat) / N + X %*% alpha
    as.vector(solve(crossprod(X, w * X) + P, crossprod(X, w * y)))
  }

  # ---- main iteration -------------------------------------------------------
  a         <- rep(0, K)
  n_iter    <- 0
  converged <- FALSE
  repeat {
    n_iter     <- n_iter + 1
    last_param <- a
    a          <- next_alpha(a)
    converged  <- all(abs(a - last_param) < alpha_tol)
    if (converged || n_iter >= max_iter) {
      break
    }
  }
  if (!converged) {
    warning("TOPALS did not converge within max_iter = ", max_iter,
            " iterations; consider increasing `max_iter`.")
  }

  # ---- output ----------------------------------------------------------------
  logmx <- as.vector(std + B %*% a)
  mu    <- exp(logmx)
  M     <- as.vector(Wk %*% mu)
  X     <- Wk %*% (mu * B)
  covar <- solve(crossprod(X, (N / M) * X) + P)
  logmx_se <- sqrt(rowSums((B %*% covar) * B))

  list(
    Age              = age,
    logmx            = logmx,
    mx               = mu,
    logmx_se         = logmx_se,
    alpha            = a,
    covar            = covar,
    Qvalue           = Q(a),
    converged        = converged,
    n_iter           = n_iter,
    Deaths           = Deaths,
    Exposures        = Exposures,
    std              = std,
    age_group_bounds = age_group_bounds,
    knot_positions   = knot_positions,
    B                = B
  )
}
