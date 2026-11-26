context("test-topals")

# smooth Gompertz-Makeham-like standard with an infant bump, ages 0-99
age <- 0:99
std <- log(0.0002 + 0.00003 * exp(0.1 * age) + 0.004 * exp(-1.5 * age))

test_that("topals_fit recovers a standard shifted by a constant", {
  shift     <- 0.4
  Exposures <- rep(1e6, 100)
  Deaths    <- Exposures * exp(std + shift)
  fit       <- topals_fit(Deaths, Exposures, std)

  expect_true(fit$converged)
  expect_equal(fit$logmx, std + shift, tolerance = 1e-6)
  expect_equal(fit$alpha, rep(shift, length(fit$alpha)), tolerance = 1e-6)
  expect_equal(fit$mx, exp(fit$logmx))
  expect_length(fit$logmx, 100)
  expect_equal(fit$Age, age)
})

test_that("topals_fit works with grouped data and noisy counts", {
  set.seed(42)
  bounds    <- c(0, 1, seq(5, 100, by = 5))
  grp       <- findInterval(age, bounds)
  E1        <- rep(2000, 100)
  D1        <- stats::rpois(100, E1 * exp(std + 0.2))
  Deaths    <- as.vector(tapply(D1, grp, sum))
  Exposures <- as.vector(tapply(E1, grp, sum))

  fit <- topals_fit(Deaths, Exposures, std, age_group_bounds = bounds)

  expect_true(fit$converged)
  expect_true(all(is.finite(fit$logmx)))
  expect_true(all(fit$logmx_se > 0))
  # fitted schedule is close to the true one on average
  expect_lt(mean(abs(fit$logmx - (std + 0.2))), 0.15)
  # implied grouped expected deaths add up to the observed total
  W <- outer(seq_along(Deaths), age, function(g, x) grp[x + 1] == g) /
    diff(bounds)
  expect_equal(sum(Exposures * (W %*% fit$mx)), sum(Deaths), tolerance = 1e-3)

  # 1-d arrays (as returned by tapply) are accepted
  fit_arr <- topals_fit(tapply(D1, grp, sum), tapply(E1, grp, sum), std,
                        age_group_bounds = bounds)
  expect_equal(fit_arr$logmx, fit$logmx)
})

test_that("topals_fit drops zero-exposure groups", {
  Exposures <- rep(1e5, 100)
  Deaths    <- Exposures * exp(std)
  Exposures[96:100] <- 0
  Deaths[96:100]    <- 0
  fit <- topals_fit(Deaths, Exposures, std)
  expect_true(all(is.finite(fit$logmx)))

  Deaths[100] <- 1
  expect_warning(topals_fit(Deaths, Exposures, std), "zero exposure")
})

test_that("topals_fit warns when not converged", {
  set.seed(1)
  Exposures <- rep(100, 100)
  Deaths    <- stats::rpois(100, Exposures * exp(std))
  expect_warning(
    fit <- topals_fit(Deaths, Exposures, std, max_iter = 1, alpha_tol = 1e-12),
    "did not converge"
  )
  expect_false(fit$converged)
})

test_that("topals_fit validates inputs", {
  E <- rep(100, 100)
  D <- rep(1, 100)
  expect_error(topals_fit(D[-1], E, std), "one value per age group")
  expect_error(topals_fit(-D, E, std), "non-negative")
  expect_error(topals_fit(D, E, std, age_group_bounds = 0:101), "within")
  expect_error(topals_fit(D[1:2], E[1:2], std, age_group_bounds = c(0, 50, 20)),
               "strictly increasing")
  expect_error(topals_fit(D, E, std, knot_positions = c(0, 120)), "knot_positions")
  expect_error(topals_fit(D, rep(0, 100), std), "All `Exposures` are zero")
})
