# Properties of R/family.R.
#
# Nothing here compares against the old package: these are checks against the
# definition of a multinomial, plus the invariants that make compiling a
# log-likelihood safe.

# --- Sample space -------------------------------------------------------------

test_that("a family carries the sample space its outcomes live in", {
  # Enumeration, membership and dimension belong to the space; a family only
  # holds a reference to one. Their properties live in `test-sample_space.R`.
  fam <- multinomial_family(n_trials = 4, k = 3)
  expect_identical(fam@sample_space, count_space(n_trials = 4L, k = 3L))
  expect_identical(
    gaussian_location_family(d = 2)@sample_space,
    real_region(2L)
  )
})

test_that("a family carries the parameter space its parameters live in", {
  fam <- multinomial_family(n_trials = 7, k = 5)
  expect_equal(space_dim(fam@parameter_space), 5L)
  expect_true(contains(fam@parameter_space, rep(1 / 5, 5)))
  expect_equal(space_dim(gaussian_location_family(d = 3)@parameter_space), 3L)
})

# --- Log density --------------------------------------------------------------

test_that("the multinomial pmf sums to 1 over its support", {
  fam <- multinomial_family(n_trials = 10, k = 3)
  x <- enumerate_space(fam@sample_space)
  for (theta in list(
    c(1 / 3, 1 / 3, 1 / 3),
    c(0.7, 0.2, 0.1),
    c(0.5, 0.5, 0) # a boundary parameter: log(0) = -Inf in the kernel
  )) {
    expect_equal(
      sum(exp(log_density(fam(theta), x))),
      1,
      tolerance = rounding_tol(1)
    )
  }
})

test_that("a boundary parameter gives -Inf, not NaN, off its face", {
  fam <- multinomial_family(n_trials = 4, k = 3)
  ld <- log_density(fam(c(0.5, 0.5, 0)), enumerate_space(fam@sample_space))
  expect_false(anyNA(ld))
  dead <- enumerate_space(fam@sample_space)[, 3] > 0 # positive count in the zero-probability category
  expect_true(all(ld[dead] == -Inf))
  expect_true(all(is.finite(ld[!dead])))
})

test_that("kernel_loglik_batch column c equals the density at row c", {
  fam <- multinomial_family(n_trials = 6, k = 4)
  x <- enumerate_space(fam@sample_space)
  theta_mat <- rbind(
    c(0.25, 0.25, 0.25, 0.25),
    c(0.7, 0.1, 0.1, 0.1),
    c(0.4, 0.3, 0.2, 0.1)
  )
  batched <- kernel_loglik_batch(fam, theta_mat, x)
  for (i in seq_len(nrow(theta_mat))) {
    expect_equal(batched[, i], log_density(fam(theta_mat[i, ]), x))
  }
})

test_that("a bare vector is one outcome", {
  fam <- multinomial_family(n_trials = 10, k = 2)
  expect_length(log_density(fam(c(0.5, 0.5)), c(8, 2)), 1L)
})

# --- Compiled log-likelihood --------------------------------------------------
# Compiling is a pure optimisation: it must never change an answer. These are
# what allow an engine to compile once and call the result blindly thereafter.

test_that("a compiled evaluator is reusable across different theta", {
  fam <- multinomial_family(n_trials = 8, k = 3)
  x <- enumerate_space(fam@sample_space)
  ld <- compile_loglik(fam, x)
  for (theta in list(
    c(1 / 3, 1 / 3, 1 / 3),
    c(0.8, 0.1, 0.1),
    c(0.5, 0.5, 0)
  )) {
    expect_equal(
      as.vector(ld(matrix(theta, nrow = 1L))),
      log_density(fam(theta), x)
    )
  }
})

test_that("a compiled evaluator does not alias its outcome matrix", {
  # It closes over `x`; mutating the caller's copy afterwards must not change
  # what it computes. Copy-on-modify ensures this, just including as a sanity
  # check.
  fam <- multinomial_family(n_trials = 6, k = 3)
  x <- enumerate_space(fam@sample_space)
  ld <- compile_loglik(fam, x)
  before <- ld(matrix(c(0.5, 0.3, 0.2), nrow = 1L))
  x[1L, 1L] <- 99L
  expect_equal(ld(matrix(c(0.5, 0.3, 0.2), nrow = 1L)), before)
})

test_that("a family with no compile_loglik method errors", {
  # compile_loglik is the one density method a family must supply; there is no
  # default, so an incomplete family fails loudly rather than silently.
  toy <- new_class("toy_family", parent = parametric_family)
  toy_fam <- toy(
    sample_space = real_region(1L),
    parameter_space = real_region(1L)
  )
  expect_error(compile_loglik(toy_fam, matrix(1:4, nrow = 2)))
})

# --- Score --------------------------------------------------------------------

test_that("Mnom score matches a central finite difference of the log density", {
  # Differentiated along simplex-tangent directions, since theta must stay on
  # the simplex. The score is returned in raw coordinates, so the directional
  # derivative is what lines up.
  fam <- multinomial_family(n_trials = 8, k = 3)
  x <- enumerate_space(fam@sample_space)
  theta <- c(0.45, 0.35, 0.20)
  s <- score(fam, theta, x)
  eps <- 1e-6

  for (dir in list(c(1, -1, 0), c(0, 1, -1), c(1, 0, -1))) {
    fd <- (log_density(fam(theta + eps * dir), x) -
      log_density(fam(theta - eps * dir), x)) /
      (2 * eps)
    expect_equal(as.vector(s %*% dir), fd, tolerance = 1e-5)
  }
})

test_that("Mnom score is x_j / theta_j", {
  fam <- multinomial_family(n_trials = 8, k = 3)
  theta <- c(0.45, 0.35, 0.20)
  x <- enumerate_space(fam@sample_space)
  expect_equal(score(fam, theta, x), sweep(x, 2L, theta, "/"))
})

test_that("Mnom score is 0 rather than NaN where a zero count meets zero mass", {
  fam <- multinomial_family(n_trials = 3, k = 3)
  s <- score(fam, c(0.5, 0.5, 0), enumerate_space(fam@sample_space))
  zero_count <- enumerate_space(fam@sample_space)[, 3] == 0
  expect_false(any(is.nan(s[zero_count, 3])))
  expect_true(all(s[zero_count, 3] == 0))
})

# --- Sampling -----------------------------------------------------------------

test_that("draw returns the right shape and respects the trial total", {
  n <- 12
  for (n_trials in c(1, 25, 50)) {
    for (k in 1:5) {
      fam <- multinomial_family(n_trials = n_trials, k = k)
      theta <- seq_len(k) / sum(seq_len(k))
      d <- kernel_draw(fam, matrix(theta, nrow = n, ncol = k, byrow = TRUE))
      expect_equal(dim(d), c(n, k))
      expect_true(all(rowSums(d) == n_trials))
    }
  }
})


test_that("kernel_draw draws one observation per parameter row", {
  set.seed(1)
  fam <- multinomial_family(n_trials = 20L, k = 3L)

  # Three different parameters, one draw each -- not three draws from one.
  theta <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1))
  expect_equal(kernel_draw(fam, theta), theta * 20L)

  # A bare vector is one row, so one draw.
  expect_equal(dim(kernel_draw(fam, c(0.5, 0.3, 0.2))), c(1L, 3L))
})

test_that("kernel_draw agrees in distribution with the per-row sampler", {
  # The conditional-binomial construction has to match `rmultinom()`, which is
  # what it replaced. Compared on the full sample space rather than on moments.
  set.seed(1)
  fam <- multinomial_family(n_trials = 6L, k = 3L)
  theta <- c(0.5, 0.3, 0.2)
  n <- 4e5

  outcomes <- enumerate_space(fam@sample_space)
  key <- function(m) apply(m, 1L, paste, collapse = ",")
  tally <- function(d) tabulate(match(key(d), key(outcomes)), nrow(outcomes))

  got <- tally(kernel_draw(
    fam,
    matrix(theta, nrow = n, ncol = 3L, byrow = TRUE)
  ))
  want <- n * exp(log_density(fam(theta), outcomes))
  chi <- sum((got - want)^2 / want)
  expect_gt(pchisq(chi, nrow(outcomes) - 1L, lower.tail = FALSE), 1e-4)
})

test_that("kernel_draw handles parameters with zero-probability categories", {
  # `p_j / (1 - sum p)` is 0/0 once the remaining probability is spent, which
  # a row ending in zeros reaches before its last category.
  set.seed(1)
  fam <- multinomial_family(n_trials = 8L, k = 4L)
  theta <- rbind(c(0.5, 0.5, 0, 0), c(1, 0, 0, 0), c(0, 0, 0, 1))
  d <- kernel_draw(fam, theta)

  expect_false(anyNA(d))
  expect_equal(rowSums(d), rep(8L, 3L))
  expect_equal(d[2, ], c(8L, 0L, 0L, 0L))
  expect_equal(d[3, ], c(0L, 0L, 0L, 8L))
  expect_true(all(d[1, 3:4] == 0L))
})


# --- The exponential-family record ---------------------------------------------

test_that("the record's log-likelihood agrees with each family's own", {
  # Each family keeps a tuned method; the generic formula from the record,
  # `<eta, T(x)> - A(eta) + log h(x)`, has to give the same numbers.
  mult <- multinomial_family(n_trials = 6L, k = 3L)
  x <- enumerate_space(mult@sample_space)
  theta <- rbind(c(0.5, 0.3, 0.2), c(0.1, 0.1, 0.8), c(0.5, 0.5, 0), c(1, 0, 0))
  expect_equal(
    expfam_loglik(mult, x)(theta),
    compile_loglik(mult, x)(theta),
    tolerance = 1e-9
  )

  set.seed(1)
  sigma <- rbind(c(2, 0.5), c(0.5, 1))
  gauss <- gaussian_location_family(d = 2L, sigma = sigma)
  y <- matrix(stats::rnorm(20), ncol = 2L)
  mu <- rbind(c(0, 0), c(1, -2), c(-0.5, 3))
  expect_equal(
    expfam_loglik(gauss, y)(mu),
    compile_loglik(gauss, y)(mu),
    tolerance = 1e-9
  )
})

test_that("the record's score agrees with each family's own on the tangent", {
  # The Gaussian scores agree outright. The multinomial's own score is `x /
  # theta`, the record's is `x / theta - n`: they differ by a constant vector,
  # which is normal to the simplex, so they agree along it.
  set.seed(2)
  sigma <- rbind(c(2, 0.5), c(0.5, 1))
  gauss <- gaussian_location_family(d = 2L, sigma = sigma)
  y <- matrix(stats::rnorm(20), ncol = 2L)
  expect_equal(
    expfam_score(gauss, c(1, -2), y),
    score(gauss, c(1, -2), y),
    tolerance = 1e-9
  )

  mult <- multinomial_family(n_trials = 6L, k = 3L)
  x <- enumerate_space(mult@sample_space)
  theta <- c(0.5, 0.3, 0.2)
  gap <- expfam_score(mult, theta, x) - score(mult, theta, x)
  expect_equal(gap, matrix(-6, nrow(x), 3L), tolerance = 1e-9)
})

test_that("the mean map is the gradient of A and the mean of T", {
  mult <- multinomial_family(n_trials = 6L, k = 3L)
  theta <- c(0.5, 0.3, 0.2)
  eta <- to_natural(mult, theta)
  x <- enumerate_space(mult@sample_space)
  p <- exp(as.vector(compile_loglik(mult, x)(theta)))
  expect_equal(as.numeric(mult@mean(eta)), colSums(x * p), tolerance = 1e-9)
  expect_equal(as.numeric(mult@mean(eta)), 6 * theta, tolerance = 1e-12)

  gauss <- gaussian_location_family(d = 2L, sigma = rbind(c(2, 0.5), c(0.5, 1)))
  for (fam in list(mult, gauss)) {
    eta <- to_natural(
      fam,
      if (identical(fam@name, "multinomial")) theta else c(1, -2)
    )
    h <- 1e-6
    numeric_grad <- vapply(
      seq_len(ncol(eta)),
      function(j) {
        e <- eta
        e[j] <- e[j] + h
        f <- eta
        f[j] <- f[j] - h
        (fam@log_partition(e) - fam@log_partition(f)) / (2 * h)
      },
      numeric(1L)
    )
    expect_equal(as.numeric(fam@mean(eta)), numeric_grad, tolerance = 1e-6)
  }
})

test_that("a chart inverts, and the family's parameter space is its chart's", {
  mult <- multinomial_family(n_trials = 6L, k = 3L)
  ch <- mult@charts$probabilities
  theta <- rbind(c(0.5, 0.3, 0.2), c(0.5, 0.5, 0))
  expect_equal(ch$from_natural(ch$to_natural(theta)), theta, tolerance = 1e-12)
  expect_true(is_simplex(mult@parameter_space))

  gauss <- gaussian_location_family(d = 2L, sigma = rbind(c(2, 0.5), c(0.5, 1)))
  ch <- gauss@charts$mean
  mu <- rbind(c(1, -2), c(0, 0))
  expect_equal(ch$from_natural(ch$to_natural(mu)), mu, tolerance = 1e-12)
  expect_true(is_whole_space(gauss@parameter_space))
})

test_that("the record's sampler draws from the family", {
  set.seed(3)
  mult <- multinomial_family(n_trials = 8L, k = 3L)
  theta <- c(0.5, 0.3, 0.2)
  n <- 2e4
  d <- mult@draw(to_natural(mult, matrix(theta, n, 3L, byrow = TRUE)))
  expect_equal(rowSums(d), rep(8L, n))
  expect_equal(colMeans(d), 8 * theta, tolerance = 0.02)

  gauss <- gaussian_location_family(d = 2L, sigma = rbind(c(2, 0.5), c(0.5, 1)))
  y <- gauss@draw(to_natural(gauss, matrix(c(1, -2), n, 2L, byrow = TRUE)))
  expect_equal(colMeans(y), c(1, -2), tolerance = 0.05)
  expect_equal(stats::cov(y), rbind(c(2, 0.5), c(0.5, 1)), tolerance = 0.05)
})

test_that("the ratio of two members has its expectation through A alone", {
  # `E_theta[p_mu / p_nu]`, against a sum over the sample space.
  mult <- multinomial_family(n_trials = 6L, k = 3L)
  x <- enumerate_space(mult@sample_space)
  mu <- c(0.4, 0.35, 0.25)
  nu <- c(1, 1, 1) / 3
  theta <- rbind(c(0.5, 0.3, 0.2), c(0.5, 0.5, 0), c(0, 1, 0))
  ll <- compile_loglik(mult, x)
  direct <- log(colSums(
    exp(ll(theta)) * as.vector(exp(ll(mu) - ll(nu)))
  ))
  expect_equal(
    log_ratio_expectation(mult, theta, mu, nu),
    direct,
    tolerance = 1e-10
  )

  # And against the Gaussian closed form the package already had.
  gauss <- gaussian_location_family(d = 2L, sigma = rbind(c(2, 0.5), c(0.5, 1)))
  X <- likelihood(gauss(c(1, 0))) / likelihood(gauss(c(0, 0.5)))
  at <- rbind(c(0, 0), c(0.5, 0.5), c(-3, 2))
  expect_equal(
    log_ratio_expectation(gauss, at, mu = c(1, 0), nu = c(0, 0.5)),
    log_expectation_bounds(gauss, X)(at)[, 1L],
    tolerance = 1e-10
  )
})
