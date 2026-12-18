# The d.c. enclosure (R/dc_enclosure.R): the bound itself, then bound_sup()
# over bounded cells for each family, against a dense grid of values.

# Rows of the triangle with these vertex rows, on a lattice of weights.
triangle_grid <- function(V, n = 30L) {
  w <- expand.grid(a = 0:n, b = 0:n)
  w <- w[w$a + w$b <= n, ]
  w <- cbind(w$a, w$b, n - w$a - w$b) / n
  w %*% V
}

# The largest `E_theta[X]` over rows of `grid`, and the bound over `region`.
bound_and_grid <- function(fam, x, region, grid, tol = 1e-6) {
  res <- bound_sup(x, null_model(fam, region), tol = tol)
  list(res = res, grid = max(expectation_at(fam, x, grid)))
}

expect_brackets <- function(out, tol = 1e-6) {
  res <- out$res
  expect_identical(res@method, "dc")
  expect_true(all(res@status == "converged"))
  # Never below a value the grid attains, and tight at convergence.
  expect_gte(res@sup_ub, out$grid - 1e-12)
  expect_lte(res@sup_ub - res@sup_lb, tol)
  expect_gte(res@sup_ub, res@sup_lb)
}


# --- The bound ----------------------------------------------------------------

test_that("the KL term is the divergence between members", {
  gauss <- gaussian_location_family(d = 2L, sigma = rbind(c(2, 0.5), c(0.5, 1)))
  xi <- c(0.3, -0.2)
  V <- rbind(c(0, 0), c(1, 0.5), c(-0.4, 2))
  by_hand <- apply(V, 1L, function(v) {
    0.5 * sum((xi - v) * solve(gauss@params$sigma, xi - v))
  })
  expect_equal(kl_to_members(gauss, xi, V), by_hand)

  counts <- poisson_family(exposure = 3, chart = "log_rate")
  at <- matrix(0:200)
  kl <- function(a, b) {
    sum(
      exp(log_density(counts(a), at)) *
        (log_density(counts(a), at) - log_density(counts(b), at))
    )
  }
  expect_equal(
    kl_to_members(counts, 0.2, matrix(c(-0.5, 0.2, 1))),
    c(kl(0.2, -0.5), 0, kl(0.2, 1)),
    tolerance = 1e-10
  )

  # In the multinomial's log-odds chart the natural parameter is not affine
  # in the coordinates, but the divergence is still the members'.
  odds <- multinomial_family(n_trials = 5L, k = 3L, chart = "log_odds")
  p <- function(theta) exp(c(theta, 0)) / sum(exp(c(theta, 0)))
  a <- c(0.3, -0.4)
  b <- c(-1, 0.6)
  expect_equal(
    kl_to_members(odds, a, matrix(b, nrow = 1L)),
    5 * sum(p(a) * log(p(a) / p(b)))
  )
})

test_that("the bound holds at any anchor", {
  set.seed(1)
  fam <- gaussian_location_family(d = 2L)
  W <- fam(finite_dist(rbind(c(1.5, 0), c(-1.5, 0)), weights = c(0.5, 0.5)))
  x <- likelihood(fam(c(0, 0.2))) / likelihood(W)
  V <- rbind(c(-1, -1), c(1.2, -0.8), c(0.1, 1.5))
  log_g <- log(expectation_at(fam, x, V))
  inside <- max(log(expectation_at(fam, x, triangle_grid(V))))
  for (i in 1:20) {
    # Inside the simplex or not: any member will do.
    xi <- stats::rnorm(2L, sd = 2)
    expect_gte(max(log_g + kl_to_members(fam, xi, V)), inside)
  }
  # The searched anchor does no worse than the centroid.
  centroid <- max(log_g + kl_to_members(fam, colMeans(V), V))
  expect_lte(dc_upper(fam, V, log_g), centroid + 1e-12)
  expect_gte(dc_upper(fam, V, log_g), inside)
})

test_that("the bound over a single vertex is its value", {
  fam <- gamma_family(shape = 2)
  expect_identical(dc_upper(fam, matrix(1.5), log_g = -0.3), -0.3)
})


# --- Closed forms -------------------------------------------------------------

test_that("a mixture over one member is exact for every family", {
  cases <- list(
    list(
      fam = gamma_family(3),
      top = matrix(c(2, 0.8)),
      nu = 1.5,
      theta = matrix(c(1, 1.3))
    ),
    list(
      fam = poisson_family(4),
      top = matrix(c(0.5, 2)),
      nu = 1,
      theta = matrix(c(0.7, 1.4))
    ),
    list(
      fam = product_family(binomial_family(4L), gamma_family(2)),
      top = rbind(c(0.6, 2), c(0.2, 0.7)),
      nu = c(0.4, 1.5),
      theta = rbind(c(0.5, 1), c(0.3, 1.2))
    )
  )
  for (case in cases) {
    fam <- case$fam
    Q <- fam(finite_dist(atoms = case$top, weights = c(0.3, 0.7)))
    x <- likelihood(Q) / likelihood(fam(case$nu))
    by_atom <- 0.3 *
      exp(log_ratio_expectation(fam, case$theta, case$top[1L, ], case$nu)) +
      0.7 * exp(log_ratio_expectation(fam, case$theta, case$top[2L, ], case$nu))
    expect_equal(expectation_at(fam, x, case$theta), as.numeric(by_atom))
    # And the engine agrees, where there is one to ask.
    engine <- default_engine(fam)
    if (!is.null(engine)) {
      numeric <- exp(expectation_terms(fam, x, engine, case$theta[1L, ])$value)
      expect_equal(numeric, as.numeric(by_atom)[[1L]], tolerance = 1e-9)
    }
  }
})

test_that("a mixture below, or another family's member, has no closed form", {
  fam <- gamma_family(3)
  W <- fam(finite_dist(atoms = matrix(c(1, 2)), weights = c(0.5, 0.5)))
  expect_null(closed_form_log_expectation(
    fam,
    likelihood(fam(2)) / likelihood(W)
  ))
  other <- gamma_family(4)
  expect_null(
    closed_form_log_expectation(
      fam,
      likelihood(other(2)) / likelihood(other(1))
    )
  )
  expect_null(closed_form_log_expectation(fam, likelihood(fam(2))))
})


# --- bound_sup() over bounded cells -------------------------------------------

test_that("a gamma ratio is bounded over an interval of rates", {
  fam <- gamma_family(shape = 5)
  Q <- fam(finite_dist(atoms = matrix(c(0.5, 3.5)), weights = c(0.5, 0.5)))
  W <- fam(finite_dist(atoms = matrix(c(1, 2)), weights = c(0.55, 0.45)))
  out <- bound_and_grid(
    fam,
    likelihood(Q) / likelihood(W),
    polytope_region(vertices = matrix(c(1, 2))),
    grid = matrix(seq(1, 2, length.out = 401L))
  )
  expect_brackets(out)
})

test_that("a Poisson ratio is bounded over an interval of log-rates", {
  fam <- poisson_family(exposure = 10, chart = "log_rate")
  Q <- fam(finite_dist(atoms = matrix(log(c(0.4, 2))), weights = c(0.5, 0.5)))
  W <- fam(finite_dist(
    atoms = matrix(log(c(0.8, 1.2))),
    weights = c(0.46, 0.54)
  ))
  ends <- log(c(0.8, 1.2))
  out <- bound_and_grid(
    fam,
    likelihood(Q) / likelihood(W),
    polytope_region(vertices = matrix(ends)),
    grid = matrix(seq(ends[[1L]], ends[[2L]], length.out = 201L))
  )
  expect_brackets(out)
})

test_that("a negative binomial ratio is bounded in its natural chart", {
  fam <- negative_binomial_family(size = 3, chart = "log_failure")
  at <- function(p) matrix(log1p(-p))
  Q <- fam(finite_dist(atoms = at(c(0.2, 0.85)), weights = c(0.5, 0.5)))
  W <- fam(finite_dist(atoms = at(c(0.4, 0.6)), weights = c(0.67, 0.33)))
  out <- bound_and_grid(
    fam,
    likelihood(Q) / likelihood(W),
    polytope_region(vertices = at(c(0.4, 0.6))),
    grid = at(seq(0.4, 0.6, length.out = 101L))
  )
  expect_brackets(out)
})

test_that("a binomial ratio is bounded over an interval of log-odds", {
  fam <- binomial_family(n_trials = 12L, chart = "log_odds")
  W <- fam(finite_dist(atoms = matrix(c(-0.5, 0.4)), weights = c(0.5, 0.5)))
  out <- bound_and_grid(
    fam,
    likelihood(fam(1.2)) / likelihood(W),
    polytope_region(vertices = matrix(c(-2, 0.5))),
    grid = matrix(seq(-2, 0.5, length.out = 251L))
  )
  expect_brackets(out)
})

test_that("a Gaussian ratio with its maximum inside the cell is bounded", {
  fam <- gaussian_location_family(d = 2L)
  W <- fam(finite_dist(rbind(c(1.5, 0), c(-1.5, 0)), weights = c(0.5, 0.5)))
  # Largest along the line midway between the two atoms, which crosses the
  # cell away from its vertices.
  x <- likelihood(fam(c(0, 0))) / likelihood(W)
  V <- rbind(c(-1, -1), c(1, -1), c(-0.6, 1.5))
  grid <- triangle_grid(V)
  values <- expectation_at(fam, x, grid)
  # The premise: no vertex attains the maximum, so the cell must be split.
  expect_gt(max(values), max(expectation_at(fam, x, V)) + 1e-3)
  out <- bound_and_grid(fam, x, simplex_region(vertices = V), grid, tol = 1e-5)
  expect_brackets(out, tol = 1e-5)
  expect_gt(sum(out$res@iterations), 0L)
})

test_that("a fitted two-sample ratio is bounded over its null", {
  fam <- product_family(gamma_family(3), gamma_family(3))
  region <- h_region(
    a = rbind(c(1, -1), -diag(nrow = 2), diag(nrow = 2)),
    b = c(0, -1.2, -1.2, 4, 4)
  )
  null <- null_model(fam, region)
  fit <- ripr(fam(c(2, 1)), null, engine = gl_engine(30L))
  res <- bound_sup(fit, tol = 1e-4)
  expect_identical(res@method, "dc")
  expect_true(all(res@status == "converged"))
  # A converged fit is an e-variable up to its gap.
  expect_lt(res@sup_ub, 1 + 1e-3)
  expect_gt(res@sup_ub, 1 - 1e-3)
})

test_that("Bernstein in probabilities and d.c. in log-odds agree", {
  fam <- multinomial_family(n_trials = 6L, k = 3L)
  odds <- in_chart(fam, "log_odds")
  # `1/2 <= p_1 / p_3 <= 2` and the same for `p_2`: a polytope in both charts.
  in_p <- h_region(
    a = rbind(
      c(1, 0, -2),
      c(-1, 0, 0.5),
      c(0, 1, -2),
      c(0, -1, 0.5),
      c(1, 1, 1)
    ),
    b = c(0, 0, 0, 0, 1),
    eq = c(FALSE, FALSE, FALSE, FALSE, TRUE)
  )
  corners <- log(as.matrix(expand.grid(c(0.5, 2), c(0.5, 2))))
  in_odds <- polytope_region(vertices = corners)
  p <- c(0.5, 0.3, 0.2)
  W <- rbind(c(0.25, 0.5, 0.25), c(0.4, 0.4, 0.2))
  to_odds <- function(p) log(p[-3L] / p[[3L]])
  bernstein <- bound_sup(
    likelihood(fam(p)) /
      likelihood(fam(finite_dist(atoms = W, weights = c(0.5, 0.5)))),
    null_model(fam, in_p),
    tol = 1e-7
  )
  dc <- bound_sup(
    likelihood(odds(to_odds(p))) /
      likelihood(odds(finite_dist(
        atoms = rbind(to_odds(W[1L, ]), to_odds(W[2L, ])),
        weights = c(0.5, 0.5)
      ))),
    null_model(odds, in_odds),
    tol = 1e-7
  )
  expect_identical(bernstein@method, "bernstein")
  expect_identical(dc@method, "dc")
  # Two enclosures of one supremum.
  expect_lte(
    max(bernstein@sup_lb, dc@sup_lb),
    min(bernstein@sup_ub, dc@sup_ub) + 1e-12
  )
  expect_equal(dc@sup_ub, bernstein@sup_ub, tolerance = 1e-6)
})

test_that("a cell where the expectation is infinite is reported as stalled", {
  # Rates: `E_theta[p_2 / p_3.5]` needs `theta > 1.5`.
  fam <- gamma_family(shape = 3)
  W <- fam(finite_dist(atoms = matrix(c(3.5, 4)), weights = c(0.5, 0.5)))
  res <- bound_sup(
    likelihood(fam(2)) / likelihood(W),
    null_model(fam, polytope_region(vertices = matrix(c(0.5, 1))))
  )
  expect_identical(res@sup_ub, Inf)
  expect_identical(res@status, "stalled")
  expect_match(res@notes, "is infinite")
})


# --- Where it does not apply --------------------------------------------------

test_that("a chart that is not natural is refused, naming one that is", {
  fam <- poisson_family(exposure = 10)
  x <- likelihood(fam(1.5)) / likelihood(fam(1))
  interval <- polytope_region(vertices = matrix(c(0.5, 1)))
  expect_error(
    bound_sup(x, null_model(fam, interval)),
    "`rate` chart is not natural"
  )
  expect_error(bound_sup(x, null_model(fam, interval)), "`log_rate` chart")

  two <- product_family(binomial_family(3L), binomial_family(3L))
  y <- likelihood(two(c(0.6, 0.3))) / likelihood(two(c(0.4, 0.4)))
  square <- polytope_region(vertices = rbind(c(0, 0), c(0.5, 0), c(0.5, 0.5)))
  expect_error(bound_sup(y, null_model(two, square)), "Each factor")
})

test_that("the natural charts are flagged, and a product's follows its factors", {
  expect_identical(natural_charts(gamma_family(2)), "rate")
  expect_identical(natural_charts(poisson_family()), "log_rate")
  expect_identical(natural_charts(negative_binomial_family()), "log_failure")
  expect_identical(natural_charts(binomial_family(3L)), "log_odds")
  expect_identical(natural_charts(multinomial_family(3L, 3L)), "log_odds")
  expect_identical(natural_charts(gaussian_location_family(d = 2L)), "mean")
  expect_identical(
    natural_charts(product_family(gamma_family(2), poisson_family())),
    character()
  )
  expect_identical(
    natural_charts(product_family(
      gamma_family(2),
      poisson_family(chart = "log_rate")
    )),
    "product"
  )
})


# --- The trace ----------------------------------------------------------------

test_that("bound_sup_trace() records d.c. nodes, and they tile at every step", {
  fam <- gaussian_location_family(d = 2L)
  W <- fam(finite_dist(rbind(c(1.5, 0), c(-1.5, 0)), weights = c(0.5, 0.5)))
  x <- likelihood(fam(c(0, 0))) / likelihood(W)
  V <- rbind(c(-1, -1), c(1, -1), c(-0.6, 1.5))
  nodes <- bound_sup_trace(
    x,
    null_model(fam, simplex_region(vertices = V)),
    tol = 1e-3
  )
  splits <- sum(nodes$fate == "split")
  expect_gt(splits, 0L)
  expect_identical(nrow(nodes), 1L + 2L * splits)
  root <- nodes$volume[nodes$born == 0L]
  for (t in c(0L, seq_len(splits))) {
    drawn <- nodes[
      nodes$born <= t & !(nodes$fate == "split" & nodes$retired <= t),
    ]
    expect_equal(sum(drawn$volume), root)
  }

  # In one dimension the volume is the interval's length.
  line <- gamma_family(shape = 2)
  on_line <- bound_sup_trace(
    likelihood(line(1)) / likelihood(line(2)),
    null_model(line, polytope_region(vertices = matrix(c(1.5, 2.5))))
  )
  expect_equal(on_line$volume[on_line$born == 0L], 1)
})
