# The record-only families of R/families.R, each against base R's density and
# against the definition of an exponential family.

# One member of each family, with outcomes to evaluate it at.
family_cases <- function() {
  list(
    gamma = list(
      fam = gamma_family(shape = 2.5),
      theta = 1.7,
      x = matrix(c(0.2, 1, 3.5, 9)),
      log_d = function(x) dgamma(x, shape = 2.5, rate = 1.7, log = TRUE)
    ),
    poisson = list(
      fam = poisson_family(exposure = 4),
      theta = 0.8,
      x = matrix(0:12),
      log_d = function(x) dpois(x, lambda = 3.2, log = TRUE)
    ),
    negative_binomial = list(
      fam = negative_binomial_family(size = 3),
      theta = 0.4,
      x = matrix(0:12),
      log_d = function(x) dnbinom(x, size = 3, prob = 0.4, log = TRUE)
    ),
    binomial = list(
      fam = binomial_family(n_trials = 9L),
      theta = 0.3,
      x = matrix(0:9),
      log_d = function(x) dbinom(x, size = 9, prob = 0.3, log = TRUE)
    ),
    poisson_log_rate = list(
      fam = poisson_family(exposure = 4, chart = "log_rate"),
      theta = log(0.8),
      x = matrix(0:12),
      log_d = function(x) dpois(x, lambda = 3.2, log = TRUE)
    ),
    negative_binomial_log_failure = list(
      fam = negative_binomial_family(size = 3, chart = "log_failure"),
      theta = log(0.6),
      x = matrix(0:12),
      log_d = function(x) dnbinom(x, size = 3, prob = 0.4, log = TRUE)
    ),
    binomial_log_odds = list(
      fam = binomial_family(n_trials = 9L, chart = "log_odds"),
      theta = qlogis(0.3),
      x = matrix(0:9),
      log_d = function(x) dbinom(x, size = 9, prob = 0.3, log = TRUE)
    )
  )
}

test_that("each family's log density is base R's", {
  for (case in family_cases()) {
    expect_equal(
      as.numeric(log_density(case$fam(case$theta), case$x)),
      case$log_d(case$x[, 1L]),
      tolerance = 1e-12,
      info = case$fam@name
    )
  }
})

test_that("each family's score is the derivative of its log density", {
  h <- 1e-6
  for (case in family_cases()) {
    ll <- compile_loglik(case$fam, case$x)
    numeric <- (ll(matrix(case$theta + h)) - ll(matrix(case$theta - h))) /
      (2 * h)
    expect_equal(
      score(case$fam, case$theta, case$x),
      numeric,
      tolerance = 1e-6,
      info = case$fam@name
    )
  }
})

test_that("each family's mean map is the derivative of A", {
  h <- 1e-6
  for (case in family_cases()) {
    fam <- case$fam
    eta <- to_natural(fam, case$theta)
    numeric <- vapply(
      seq_len(ncol(eta)),
      function(j) {
        e <- replace(numeric(ncol(eta)), j, h)
        (fam@log_partition(eta + e) - fam@log_partition(eta - e)) / (2 * h)
      },
      numeric(1)
    )
    expect_equal(as.numeric(fam@mean(eta)), numeric, tolerance = 1e-6)
  }
})

test_that("each chart inverts and its Jacobian is its derivative", {
  h <- 1e-6
  for (case in family_cases()) {
    chart <- case$fam@charts[[case$fam@chart]]
    eta <- chart$to_natural(matrix(case$theta))
    expect_equal(as.numeric(chart$from_natural(eta)), case$theta)
    numeric <- (chart$to_natural(matrix(case$theta + h)) -
      chart$to_natural(matrix(case$theta - h))) /
      (2 * h)
    expect_equal(
      as.numeric(chart$jacobian(case$theta)),
      as.numeric(numeric),
      tolerance = 1e-6
    )
  }
})

test_that("each sampler draws from its family", {
  set.seed(1)
  for (case in family_cases()) {
    fam <- case$fam
    x <- draw(fam(case$theta), 4000L)
    expect_equal(dim(x), c(4000L, 1L))
    expected <- fam@mean(to_natural(fam, case$theta))[1L, 1L]
    expect_equal(mean(fam@statistic(x)[, 1L]), expected, tolerance = 0.05)
  }
})

test_that("a ratio of two members has its expectation through A alone", {
  fam <- poisson_family(exposure = 2)
  x <- matrix(0:200)
  by_sum <- sum(exp(
    log_density(fam(0.7), x) +
      log_density(fam(1.5), x) -
      log_density(fam(1.1), x)
  ))
  expect_equal(
    exp(log_ratio_expectation(fam, theta = 0.7, mu = 1.5, nu = 1.1)),
    by_sum,
    tolerance = 1e-12
  )
})

test_that("a ratio's expectation is infinite outside the natural domain", {
  # `E_theta[p_mu / p_nu]` under gamma rates needs `theta + mu - nu > 0`.
  fam <- gamma_family(shape = 2)
  expect_equal(
    exp(log_ratio_expectation(fam, theta = 1, mu = 2, nu = 2.5)),
    integrate(
      function(x) {
        exp(
          dgamma(x, 2, 1, log = TRUE) +
            dgamma(x, 2, 2, log = TRUE) -
            dgamma(x, 2, 2.5, log = TRUE)
        )
      },
      0,
      Inf
    )$value,
    tolerance = 1e-6
  )
  expect_identical(log_ratio_expectation(fam, theta = 1, mu = 2, nu = 3.5), Inf)
})

test_that("the binomial has its boundary parameters as members", {
  fam <- binomial_family(n_trials = 5L)
  x <- matrix(c(0, 5))
  expect_identical(as.numeric(log_density(fam(0), x)), c(0, -Inf))
  expect_identical(as.numeric(log_density(fam(1), x)), c(-Inf, 0))
})

test_that("the gamma family covers its three stated samples", {
  set.seed(1)
  n <- 6L
  # Sum of squares of N(0, sigma^2) observations.
  sigma <- 1.5
  t_obs <- sum(rnorm(n, sd = sigma)^2)
  expect_equal(
    as.numeric(log_density(gamma_family(n / 2)(1 / (2 * sigma^2)), t_obs)),
    dchisq(t_obs / sigma^2, df = n, log = TRUE) - log(sigma^2)
  )
  # Minus the log of a Beta(a, 1) observation is exponential of rate a.
  a <- 0.4
  u <- 0.3
  expect_equal(
    as.numeric(log_density(gamma_family(1)(a), -log(u))),
    dbeta(u, a, 1, log = TRUE) + log(u)
  )
})

test_that("families refuse parameters that are not positive", {
  expect_error(gamma_family(shape = 0), "positive")
  expect_error(poisson_family(exposure = -1), "positive")
  expect_error(negative_binomial_family(size = NA), "positive")
  expect_error(binomial_family(n_trials = 0L))
})

# --- Charts -------------------------------------------------------------------

test_that("in_chart() changes coordinates and nothing else", {
  fam <- multinomial_family(n_trials = 6L, k = 3L)
  odds <- in_chart(fam, "log_odds")
  expect_identical(odds@chart, "log_odds")
  expect_identical(odds@parameter_space, real_region(2L))
  p <- c(0.5, 0.3, 0.2)
  theta <- log(p[1:2] / p[3])
  x <- enumerate_space(fam@sample_space)
  expect_equal(log_density(odds(theta), x), log_density(fam(p), x))
  expect_equal(
    odds@charts$log_odds$from_natural(to_natural(odds, theta)),
    matrix(theta, nrow = 1L)
  )
  expect_identical(in_chart(odds, "probabilities"), fam)
  expect_error(in_chart(fam, "mean"))
})

test_that("the multinomial's log-odds score is the derivative of its density", {
  fam <- multinomial_family(n_trials = 5L, k = 3L, chart = "log_odds")
  theta <- c(0.4, -0.7)
  x <- enumerate_space(fam@sample_space)
  ll <- compile_loglik(fam, x)
  h <- 1e-6
  numeric <- vapply(
    1:2,
    function(j) {
      e <- replace(numeric(2), j, h)
      (ll(matrix(theta + e, 1L)) - ll(matrix(theta - e, 1L))) / (2 * h)
    },
    numeric(nrow(x))
  )
  expect_equal(score(fam, theta, x), numeric, tolerance = 1e-6)
})

test_that("a fit in log-odds is the fit in probabilities", {
  fam <- multinomial_family(n_trials = 6L, k = 3L)
  odds <- in_chart(fam, "log_odds")
  p <- c(0.5, 0.3, 0.2)
  # The null `p_1 <= p_2`, in each chart.
  in_p <- h_region(
    a = rbind(c(1, -1, 0), -diag(nrow = 3), c(1, 1, 1)),
    b = c(0, 0, 0, 0, 1),
    eq = c(FALSE, FALSE, FALSE, FALSE, TRUE)
  )
  in_odds <- h_region(a = matrix(c(1, -1), nrow = 1L), b = 0)
  a <- ripr(fam(p), null_model(fam, in_p))
  b <- ripr(odds(log(p[1:2] / p[3])), null_model(odds, in_odds))
  expect_equal(b@kl, a@kl, tolerance = 1e-8)
})

test_that("the multinomial in log-odds goes to the d.c. enclosure", {
  odds <- multinomial_family(n_trials = 4L, k = 3L, chart = "log_odds")
  x <- likelihood(odds(c(0.5, 0))) / likelihood(odds(c(0, 0)))
  unbounded <- h_region(a = matrix(c(1, -1), nrow = 1L), b = 0)
  expect_match(bounding_method(odds, unbounded, x), "the region is unbounded")
  cell <- simplex_region(vertices = rbind(c(0, 0), c(1, 0), c(0, 1)))
  expect_true(S7::S7_inherits(bounding_method(odds, cell, x), dc_enclosure))
})

# --- Fits against closed forms ------------------------------------------------

# With a one-sided null and the alternative beyond it, the projection is the
# boundary member, by monotone likelihood ratio.

test_that("a gamma fit against a one-sided null is the boundary member", {
  fam <- gamma_family(shape = 5)
  null <- null_model(fam, polytope_region(vertices = matrix(c(0, 1))))
  fit <- ripr(fam(2), null, engine = gl_engine(40L))
  expect_equal(atoms(fit@W0), matrix(1))
  expect_equal(fit@kl, 5 * log(2) + 5 * (1 - 2) / 2, tolerance = 1e-10)
})

test_that("a Poisson fit against a one-sided null is the boundary member", {
  fam <- poisson_family(exposure = 10)
  null <- null_model(fam, polytope_region(vertices = matrix(c(0, 1))))
  fit <- ripr(fam(1.5), null, engine = truncated_engine())
  expect_equal(atoms(fit@W0), matrix(1))
  expect_equal(fit@kl, 15 * log(1.5) - 5, tolerance = 1e-10)
})

test_that("a negative binomial fit against a one-sided null is the boundary member", {
  fam <- negative_binomial_family(size = 3)
  null <- null_model(fam, polytope_region(vertices = matrix(c(0.5, 1))))
  fit <- ripr(fam(0.3), null, engine = truncated_engine())
  expect_equal(atoms(fit@W0), matrix(0.5))
  x <- 0:2000
  kl <- sum(
    dnbinom(x, 3, 0.3) *
      (dnbinom(x, 3, 0.3, log = TRUE) - dnbinom(x, 3, 0.5, log = TRUE))
  )
  expect_equal(fit@kl, kl, tolerance = 1e-10)
})

test_that("a binomial fit is the two-category multinomial fit", {
  fam <- binomial_family(n_trials = 8L)
  multi <- multinomial_family(n_trials = 8L, k = 2L)
  a <- ripr(
    fam(finite_dist(atoms = matrix(c(0.7, 0.9)), weights = c(0.5, 0.5))),
    null_model(fam, polytope_region(vertices = matrix(c(0, 0.5))))
  )
  b <- ripr(
    multi(finite_dist(
      atoms = rbind(c(0.7, 0.3), c(0.9, 0.1)),
      weights = c(0.5, 0.5)
    )),
    null_model(multi, simplex_region(vertices = rbind(c(0, 1), c(0.5, 0.5))))
  )
  expect_equal(a@kl, b@kl, tolerance = 1e-10)
})
