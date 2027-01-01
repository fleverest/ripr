# --- Tilts --------------------------------------------------------------------

# `A(eta + delta) - A(eta)` over a grid of the polyhedron `V + cone(rays)`.
tilt_on_grid <- function(family, V, rays, delta, reach = 60, n = 400L) {
  a <- family@log_partition
  t <- seq(0, 1, length.out = n)
  along <- if (nrow(V) > 1L) {
    outer(1 - t, V[1L, ]) + outer(t, V[2L, ])
  } else {
    V[rep(1L, n), , drop = FALSE]
  }
  pts <- along
  for (k in seq_len(nrow(rays))) {
    steps <- outer(reach * t^3, rays[k, ])
    pts <- do.call(
      rbind,
      lapply(seq_len(n), function(i) {
        sweep(
          pts[seq(1L, nrow(pts), length.out = 40L), , drop = FALSE],
          2L,
          steps[i, ],
          `+`
        )
      })
    )
  }
  shifted <- sweep(pts, 2L, delta, `+`)
  values <- a(shifted) - a(pts)
  max(values[is.finite(a(pts))], na.rm = TRUE)
}

test_that("a one-coordinate tilt's supremum is at an end of the range", {
  cases <- list(
    list(
      fam = gamma_family(2.5),
      V = rbind(-3, -0.7),
      rays = matrix(0, 0L, 1L)
    ),
    list(fam = gamma_family(2.5), V = rbind(-0.7), rays = rbind(-1)),
    list(
      fam = poisson_family(3, chart = "log_rate"),
      V = rbind(0.4),
      rays = rbind(-1)
    ),
    list(
      fam = poisson_family(3, chart = "log_rate"),
      V = rbind(-1, 0.4),
      rays = matrix(0, 0L, 1L)
    ),
    list(
      fam = negative_binomial_family(4, chart = "log_failure"),
      V = rbind(-0.3),
      rays = rbind(-1)
    )
  )
  for (case in cases) {
    for (delta in c(-0.9, -0.2, 0, 0.15, 0.5)) {
      ours <- tilt_sup(case$fam, case$V, case$rays, delta)
      seen <- tilt_on_grid(case$fam, case$V, case$rays, delta)
      label <- paste(case$fam@name, delta)
      if (is.finite(ours)) {
        expect_gte(ours, seen - 1e-9, label = label)
        # Along a ray the grid stops short of the limit.
        slack <- if (nrow(case$rays)) 0.05 else 1e-3
        expect_lte(ours, seen + slack * max(1, abs(seen)), label = label)
      } else {
        # Infinite only where the shift leaves the natural domain.
        expect_true(max(case$V) + delta >= 0, label = label)
      }
    }
  }
  # A rate rising without bound: the Poisson tilt has no supremum.
  po <- poisson_family(3, chart = "log_rate")
  expect_identical(tilt_sup(po, rbind(0), rbind(1), 0.2), Inf)
  expect_identical(tilt_sup(po, rbind(0), rbind(1), -0.2), 3 * expm1(-0.2))
})

test_that("the binomial tilt is a function of the log-odds", {
  fam <- binomial_family(7L, chart = "log_odds")
  eta <- function(s) to_natural(fam, rbind(s))
  for (d in list(c(0.4, -0.1), c(-0.6, 0.2), c(0.1, 0.1))) {
    V <- rbind(eta(-1), eta(2))
    ours <- tilt_sup(fam, V, matrix(0, 0L, 2L), d)
    s <- seq(-1, 2, length.out = 2001L)
    seen <- max(fam@log_partition(sweep(to_natural(fam, cbind(s)), 2L, d, `+`)))
    expect_equal(ours, seen, tolerance = 1e-6)
    # Up a ray of rising log-odds the limit is `n` times the larger shift.
    up <- tilt_sup(fam, eta(0), eta(1) - eta(0), d)
    far <- fam@log_partition(eta(40) + d) - fam@log_partition(eta(40))
    if (d[[1L]] > d[[2L]]) {
      expect_equal(up, as.numeric(far), tolerance = 1e-8)
    } else {
      expect_gte(up, as.numeric(far) - 1e-12)
    }
  }
})

test_that("the Gaussian tilt is linear: a vertex, or infinite up a ray", {
  fam <- gaussian_location_family(d = 2L, sigma = matrix(c(2, 0.5, 0.5, 1), 2L))
  V <- to_natural(fam, rbind(c(0, 0), c(1, 2)))
  ray <- to_natural(fam, rbind(c(1, 0)))
  delta <- as.numeric(to_natural(fam, rbind(c(-0.5, 0.3))))
  slope <- as.numeric(fam@mean(rbind(delta)))
  a <- fam@log_partition
  expect_equal(
    tilt_sup(fam, V, ray, delta),
    max(a(sweep(V, 2L, delta, `+`)) - a(V))
  )
  expect_lt(sum(ray * slope), 0)
  expect_identical(tilt_sup(fam, V, -ray, delta), Inf)
})

test_that("a product's tilt is the sum over its factors, and none without a rule", {
  fam <- product_family(gamma_family(2), poisson_family(1, chart = "log_rate"))
  V <- rbind(c(-2, 0.3), c(-1, -0.5))
  rays <- rbind(c(-1, 0))
  delta <- c(-0.4, 0.2)
  expect_equal(
    tilt_sup(fam, V, rays, delta),
    tilt_sup(
      gamma_family(2),
      V[, 1L, drop = FALSE],
      rays[, 1L, drop = FALSE],
      -0.4
    ) +
      tilt_sup(
        poisson_family(1, chart = "log_rate"),
        V[, 2L, drop = FALSE],
        rays[, 2L, drop = FALSE],
        0.2
      )
  )
  multi <- in_chart(multinomial_family(n_trials = 3L, k = 3L), "log_odds")
  expect_null(tilt_sup(multi, rbind(c(0, 0, 0)), matrix(0, 0L, 3L), c(0, 0, 0)))
})


# --- The tail bound ------------------------------------------------------------

test_that("the tail bound holds for any weights, at points and over tails", {
  fam <- gamma_family(shape = 2)
  top <- fam(finite_dist(atoms = rbind(0.5, 3), weights = c(0.6, 0.4)))
  bottom <- fam(finite_dist(
    atoms = rbind(1, 1.6, 2.4),
    weights = c(0.5, 0.3, 0.2)
  ))
  x <- likelihood(top) / likelihood(bottom)
  terms <- tail_terms(fam, x)
  expect_equal(terms$pi, c(0.6, 0.4))
  expect_equal(as.numeric(terms$nu), -c(1, 1.6, 2.4))
  none <- matrix(0, 0L, 1L)
  set.seed(4)
  for (trial in 1:40) {
    r <- stats::rexp(3)
    r <- r / sum(r)
    if (trial %% 5L == 0L) {
      r[[sample(3L, 1L)]] <- 0
      r <- r / sum(r)
    }
    rate <- stats::runif(1, 1, 6)
    for (i in 1:2) {
      one <- likelihood(fam(top@mixing@atoms[i, ])) / likelihood(bottom)
      truth <- log(expectation_at(fam, one, rate, engine = gl_engine(80L)))
      at_point <- tail_log_bound(fam, terms, i, r, rbind(-rate), none)
      expect_gte(at_point, truth - 1e-8)
      # Over [rate, Inf) the bound covers every point further out.
      tail <- tail_log_bound(fam, terms, i, r, rbind(-rate), rbind(-1))
      further <- tail_log_bound(fam, terms, i, r, rbind(-3 * rate), none)
      expect_gte(tail, max(at_point, further) - 1e-12)
    }
  }
  # The searched weights do no worse than any tried by hand.
  best <- tail_upper(fam, terms, rbind(-2), rbind(-1))
  by_hand <- sum(
    terms$pi *
      exp(vapply(
        1:2,
        function(i) {
          tail_log_bound(fam, terms, i, terms$w, rbind(-2), rbind(-1))
        },
        numeric(1L)
      ))
  )
  expect_lte(best, by_hand + 1e-12)
})

test_that("the tail terms need a ratio of finite mixtures of members", {
  fam <- gamma_family(shape = 2)
  expect_null(tail_terms(fam, likelihood(fam(1))))
  other <- gamma_family(shape = 3)
  expect_null(tail_terms(fam, likelihood(other(1)) / likelihood(fam(1))))
})


# --- Unbounded cells ----------------------------------------------------------

test_that("the pieces of an unbounded cell cover it", {
  base <- rbind(c(0, 0), c(1, 0))
  U <- rbind(c(0, 1), c(1, 1) / sqrt(2))
  set.seed(2)
  t <- matrix(stats::rexp(400, 0.3), ncol = 2L)
  lam <- stats::runif(200)
  pts <- cbind(1 - lam, lam) %*% base + t %*% U
  boxes <- list(
    list(lo = c(0, 0), hi = c(2, 2)),
    list(lo = c(2, 0), hi = c(Inf, 2)),
    list(lo = c(0, 2), hi = c(2, Inf)),
    list(lo = c(2, 2), hi = c(Inf, Inf))
  )
  inside <- vapply(
    boxes,
    function(b) {
      t[, 1L] >= b$lo[[1L]] &
        t[, 1L] <= b$hi[[1L]] &
        t[, 2L] >= b$lo[[2L]] &
        t[, 2L] <= b$hi[[2L]]
    },
    logical(200L)
  )
  expect_true(all(rowSums(inside) >= 1L))
  # A bounded piece's corners; an unbounded one keeps only its near corners.
  expect_equal(nrow(slab_vertices(base, U, c(0, 0), c(2, 2))), 8L)
  expect_equal(
    slab_vertices(base, U, c(2, 2), c(Inf, Inf)),
    sweep(base, 2L, 2 * colSums(U), `+`)
  )
})

test_that("a line is cut into two tails that do not overlap", {
  fam <- product_family(
    binomial_family(10L, chart = "log_odds"),
    binomial_family(15L, chart = "log_odds")
  )
  null <- null_model(fam, h_region(a = rbind(c(1, -1)), b = 0, eq = TRUE))
  cell <- null@cells[[1L]]
  geometry <- cell_geometry(fam, cell)
  expect_equal(geometry$opposite, c(2L, 1L))
  expect_equal(geometry$U[1L, ], -geometry$U[2L, ])
  # The denominator is the projection, so the supremum is one.
  x <- likelihood(fam(qlogis(c(0.3, 0.6)))) /
    likelihood(fam(qlogis(c(0.48, 0.48))))
  nodes <- bound_sup_trace(x, null, max_splits = 200L)
  b <- attr(nodes, "bound")
  expect_identical(b@status, "converged")
  expect_equal(b@sup_ub, 1, tolerance = 1e-5)
  # Each root tail has one ray, and the two point opposite ways.
  roots <- nodes[nodes$depth == 0L & lengths(nodes$rays) > 0L, ]
  expect_equal(nrow(roots), 2L)
  expect_true(all(vapply(roots$rays, nrow, integer(1L)) == 1L))
  expect_equal(roots$rays[[1L]], -roots$rays[[2L]])
  starts <- do.call(rbind, roots$vertices)
  along <- as.numeric(starts %*% geometry$U[1L, ])
  expect_lt(prod(along), 0)
  # A range with no width has one end; a split skips it.
  expect_equal(
    slab_vertices(rbind(c(0, 0)), geometry$U, lo = c(3, 0), hi = c(Inf, 0)),
    3 * geometry$U[1L, , drop = FALSE],
    ignore_attr = TRUE
  )
  grid <- cbind(seq(-6, 6, length.out = 25L), seq(-6, 6, length.out = 25L))
  expect_true(all(expectation_at(fam, x, grid) <= b@sup_ub + 1e-9))
})

test_that("a Gaussian strip: a line beside a bounded direction", {
  fam <- gaussian_location_family(d = 2L)
  strip <- null_model(
    fam,
    h_region(a = rbind(c(0, 1), c(0, -1)), b = c(1, 0))
  )
  mix <- fam(finite_dist(
    atoms = rbind(c(-1, 0), c(1, 0), c(0, 1)),
    weights = c(0.3, 0.3, 0.4)
  ))
  x <- likelihood(fam(c(0, -0.8))) / likelihood(mix)
  engine <- gh_engine(40L)
  b <- bound_sup(x, strip, tol = 1e-2, max_splits = 400L, engine = engine)
  expect_true(b@status %in% c("converged", "budget"))
  expect_true(is.finite(b@sup_ub))
  grid <- as.matrix(expand.grid(c(-9, -3, -1, 0, 1, 3, 9), c(0, 0.5, 1)))
  seen <- expectation_at(fam, x, grid, engine = engine)
  expect_true(all(seen <= b@sup_ub + 1e-6))
})

test_that("a gamma rate bounded below: the tail is discarded", {
  fam <- gamma_family(shape = 3)
  null <- null_model(fam, h_region(a = matrix(-1), b = -0.8))
  x <- likelihood(fam(0.4)) / likelihood(fam(0.8))
  b <- bound_sup(x, null, tol = 1e-6)
  expect_identical(b@method, "dc+tail")
  expect_identical(b@status, "converged")
  # The supremum is at the boundary, where the ratio's expectation is one.
  expect_equal(b@sup_lb, 1, tolerance = 1e-9)
  expect_lte(b@sup_ub, 1 + 1e-6)
  rates <- c(0.8, 1, 3, 30, 3000)
  expect_true(all(expectation_at(fam, x, cbind(rates)) <= b@sup_ub + 1e-12))
})

test_that("a mixture below: the bound covers values far out along the ray", {
  fam <- gamma_family(shape = 3)
  null <- null_model(fam, h_region(a = matrix(-1), b = -0.8))
  mix <- fam(finite_dist(atoms = rbind(0.8, 1.5), weights = c(0.7, 0.3)))
  x <- likelihood(fam(0.4)) / likelihood(mix)
  engine <- gl_engine(80L)
  b <- bound_sup(x, null, tol = 1e-4, engine = engine)
  expect_identical(b@status, "converged")
  rates <- c(0.8, 0.9, 1.2, 2, 5, 20, 200)
  seen <- expectation_at(fam, x, cbind(rates), engine = engine)
  expect_true(all(seen <= b@sup_ub + 1e-9))
  expect_gte(b@sup_lb, max(seen) - 1e-4)
})

test_that("a Poisson log-rate bounded above: the tail runs to minus infinity", {
  fam <- poisson_family(5, chart = "log_rate")
  null <- null_model(fam, h_region(a = matrix(1), b = log(2)))
  x <- likelihood(fam(log(3))) / likelihood(fam(log(2)))
  b <- bound_sup(x, null, tol = 1e-6)
  expect_identical(b@status, "converged")
  expect_equal(b@sup_ub, 1, tolerance = 1e-5)
  # Bounded below instead, the expectation grows without bound, and so does
  # every tail bound: a piece cut the most it may be says so.
  up <- null_model(fam, h_region(a = matrix(-1), b = -log(2)))
  expect_identical(bound_sup(x, up, tol = 1e-6, max_splits = 80L)@sup_ub, Inf)
  enc <- prepare_enclosure(tail_enclosure(), x, fam, list(engine = NULL))
  geometry <- cell_geometry(fam, up@cells[[1L]])
  given_up <- slab_boxes(enc, geometry, lo = 4, hi = Inf, cuts = tail_max_cuts)
  expect_identical(given_up[[1L]]$slab_ub, Inf)
  expect_match(given_up[[1L]]$final, "may be unbounded")
  expect_null(
    slab_boxes(enc, geometry, lo = 4, hi = Inf, cuts = 1L)[[1L]]$final
  )
})

test_that("a Gaussian half-line with a tie at the origin", {
  fam <- gaussian_location_family(d = 1L)
  null <- null_model(fam, h_region(a = matrix(-1), b = 0))
  mix <- fam(finite_dist(atoms = rbind(-1.5, 1.5), weights = c(0.5, 0.5)))
  x <- likelihood(fam(0)) / likelihood(mix)
  engine <- gh_engine(80L)
  b <- bound_sup(x, null, tol = 1e-4, engine = engine)
  expect_identical(b@status, "converged")
  # log E_0[X] = 0.626679 (the working note's instance).
  expect_equal(log(b@sup_lb), 0.626679, tolerance = 1e-5)
  expect_lte(b@sup_ub, b@sup_lb + 1e-4)
})

test_that("Gaussian divergence is decided exactly, on the cone and not its rays", {
  fam <- gaussian_location_family(d = 2L)
  orthant <- null_model(fam, h_region(a = -diag(nrow = 2), b = c(0, 0)))
  mix <- fam(finite_dist(atoms = diag(nrow = 2), weights = c(0.5, 0.5)))
  # Each ray alone has a negative rate; their sum has rate 0.2.
  x <- likelihood(fam(c(0.6, 0.6))) / likelihood(mix)
  terms <- tail_terms(fam, x)
  along <- gaussian_divergence(fam, terms, diag(nrow = 2))
  expect_equal(along, c(0.5, 0.5))
  b <- bound_sup(x, orthant)
  expect_identical(b@status, "diverges")
  expect_identical(b@sup_ub, Inf)
  expect_match(b@notes, "unbounded along \\(0.5, 0.5\\)")
  # The expectation does grow along it.
  far <- expectation_at(
    fam,
    x,
    rbind(c(5, 5), c(10, 10)),
    engine = gh_engine(40L)
  )
  expect_gt(far[[2L]], 2 * far[[1L]])
  # An alternative the atoms dominate in every direction of the cone.
  inside <- likelihood(fam(c(-0.5, -0.5))) / likelihood(mix)
  expect_null(gaussian_divergence(
    fam,
    tail_terms(fam, inside),
    diag(nrow = 2)
  ))
  ok <- bound_sup(inside, orthant, tol = 1e-3, engine = gh_engine(40L))
  expect_identical(ok@status, "converged")
  grid <- as.matrix(expand.grid(c(0, 0.5, 2, 8), c(0, 0.5, 2, 8)))
  seen <- expectation_at(fam, inside, grid, engine = gh_engine(40L))
  expect_true(all(seen <= ok@sup_ub + 1e-6))
})

test_that("a Gaussian slope is within its rounding error of the exact one", {
  # Fractions no double holds, far from zero so that the tilt cancels.
  q <- function(n, offset = "0") {
    x <- paste0(sample(-999L:999L, n, TRUE), "/", sample(1001L:1999L, n, TRUE))
    rcdd::qpq(x, rep(offset, n))
  }
  d <- 3L
  set.seed(1)
  for (n_atoms in c(1L, 20L)) {
    for (offset in c("0", "1000")) {
      mu <- matrix(q(d, offset), 1L)
      nu <- matrix(q(n_atoms * d, offset), n_atoms)
      u <- matrix(q(d), 1L)
      r <- matrix(rep(paste0("1/", n_atoms), n_atoms), 1L)
      root <- matrix(q(d * d), d)
      sigma <- rcdd::qmatmult(root, t(root))
      tilt <- rcdd::qmq(mu, rcdd::qmatmult(r, nu))
      exact <- rcdd::qmatmult(rcdd::qmatmult(matrix(tilt, 1L), sigma), t(u))
      fam <- gaussian_location_family(d, sigma = matrix(rcdd::q2d(sigma), d))
      mu <- rcdd::q2d(mu)
      nu <- matrix(rcdd::q2d(nu), n_atoms)
      up <- gaussian_slopes(
        leaf_factors(fam),
        as_row_matrix(mu - colMeans(nu)),
        tilt_err(abs(mu) + colMeans(abs(nu)), n_atoms),
        matrix(rcdd::q2d(u), 1L)
      )
      gap <- rcdd::qmq(rcdd::d2q(as.numeric(up$slope)), as.character(exact))
      expect_lte(abs(rcdd::q2d(gap)), as.numeric(up$err))
    }
  }
})

test_that("a growth rate of zero up to rounding is a tie, not a divergence", {
  # The denominator is the alternative's projection onto the null, so the
  # expectation is one all along it.
  tie <- function(sigma, offset, shift = 0) {
    fam <- gaussian_location_family(d = 2L, sigma = sigma)
    region <- h_region(a = rbind(c(1, -1)), b = offset, eq = TRUE)
    mu <- c(-0.5, 0.7)
    w <- solve(sigma, c(1, 1))
    nu <- sum(w * (mu - c(offset, 0))) / sum(w) + c(offset, 0) - shift
    x <- likelihood(fam(mu)) / likelihood(fam(nu))
    bound_sup(x, null_model(fam, region), tol = 1e-3)
  }
  for (sigma in list(diag(nrow = 2), matrix(c(2, 0.9, 0.9, 1), 2L))) {
    for (offset in c(0, 10)) {
      b <- tie(sigma, offset)
      expect_identical(b@status, "converged")
      expect_equal(b@sup_ub, 1, tolerance = 2e-3)
    }
    # A rate far smaller than the atoms, but no rounding error.
    expect_identical(tie(sigma, 0, shift = 1e-12)@status, "diverges")
  }
  # A product's Gaussian factors tell the two apart as well.
  one <- gaussian_location_family(d = 1L)
  fam <- product_family(one, one)
  tail <- function(shift) {
    x <- likelihood(fam(c(-0.5, 0.7))) / likelihood(fam(c(0.1, 0.1) - shift))
    tail_upper(fam, tail_terms(fam, x), rbind(c(0, 0)), rbind(c(1, 1)))
  }
  expect_equal(tail(0), 1)
  expect_identical(tail(1e-12), Inf)
})

test_that("a wedge of two gamma rates: a valid bound, and the record keeps rays", {
  fam <- product_family(gamma_family(shape = 2), gamma_family(shape = 2))
  wedge <- null_model(
    fam,
    h_region(a = rbind(c(1, -1), c(-1, 0)), b = c(0, -0.4))
  )
  mix <- fam(finite_dist(
    atoms = rbind(c(0.9, 0.9), c(1.6, 1.6), c(3, 3)),
    weights = c(0.3, 0.4, 0.3)
  ))
  x <- likelihood(fam(c(2.5, 0.8))) / likelihood(mix)
  engine <- gl_engine(30L)
  nodes <- bound_sup_trace(
    x,
    wedge,
    tol = 1e-2,
    max_splits = 60L,
    engine = engine
  )
  b <- attr(nodes, "bound")
  expect_true(b@status %in% c("converged", "budget"))
  expect_true(is.finite(b@sup_ub))
  set.seed(3)
  r1 <- 0.4 + stats::rexp(60, 0.2)
  pts <- cbind(r1, r1 + stats::rexp(60, 0.2))
  seen <- expectation_at(fam, x, pts, engine = engine)
  expect_true(all(seen <= b@sup_ub + 1e-6))
  # Unbounded pieces carry their rays and no volume.
  open <- lengths(nodes$rays) > 0L
  expect_true(any(open))
  expect_true(all(is.infinite(nodes$volume[open])))
  expect_true(all(is.finite(nodes$volume[!open])))
})

test_that("an unbounded cell is refused where there is no tail bound", {
  fam <- gamma_family(shape = 3)
  null <- null_model(fam, h_region(a = matrix(-1), b = -0.8))
  expect_match(
    bounding_method(fam, null@cells[[1L]], likelihood(fam(0.4))),
    "ratio of finite mixtures"
  )
  multi <- in_chart(multinomial_family(n_trials = 3L, k = 3L), "log_odds")
  half <- halfspace_region(normal = c(1, 0))
  x <- likelihood(multi(c(0.2, 0.1))) / likelihood(multi(c(0, 0)))
  expect_match(bounding_method(multi, half, x), "no tail bound")
})


# --- Finite suprema that a cruder bound calls infinite --------------------------

test_that("the weights are found where they lie strictly between the atoms", {
  fam <- gaussian_location_family(d = 2L)
  orthant <- null_model(fam, h_region(a = -diag(nrow = 2), b = c(0, 0)))
  engine <- gh_engine(30L)
  # Finite up both rays only for r_1 in [0.4, 0.6]: not at either atom, nor at
  # the mixture's own weights once they are unequal.
  for (w in c(0.7, 0.97)) {
    mix <- fam(finite_dist(atoms = diag(nrow = 2), weights = c(w, 1 - w)))
    x <- likelihood(fam(c(0.4, 0.4))) / likelihood(mix)
    r <- flattest_weights(fam, tail_terms(fam, x), 1L, diag(nrow = 2))
    expect_equal(r, c(0.5, 0.5))
    b <- bound_sup(x, orthant, tol = 1e-2, max_splits = 400L, engine = engine)
    expect_identical(b@status, "converged")
    grid <- as.matrix(expand.grid(c(0, 1, 3, 10), c(0, 1, 3, 10)))
    seen <- expectation_at(fam, x, grid, engine = engine)
    expect_true(all(seen <= b@sup_ub + 1e-6))
  }
})

test_that("flattest_weights() covers Poisson coordinates that rise", {
  one <- poisson_family(1, chart = "log_rate")
  fam <- product_family(one, one)
  mix <- fam(finite_dist(atoms = 2 * diag(nrow = 2), weights = c(0.9, 0.1)))
  terms <- tail_terms(fam, likelihood(fam(c(0.8, 0.8))) / likelihood(mix))
  V <- rbind(c(1, 1))
  expect_equal(
    flattest_weights(fam, terms, 1L, diag(nrow = 2)),
    c(0.5, 0.5)
  )
  expect_true(is.finite(tail_upper(fam, terms, V, diag(nrow = 2))))
  expect_null(flattest_weights(fam, terms, 1L, -diag(nrow = 2)))
})

test_that("two or more Poisson samples of equal rate: the tilts cancel", {
  equal_rates <- function(k) {
    a <- cbind(1, -diag(nrow = k - 1L))
    h_region(a = a, b = rep(0, k - 1L), eq = rep(TRUE, k - 1L))
  }
  cases <- list(
    list(exposure = c(1, 1), rates = c(1, 3)),
    list(exposure = c(1, 1), rates = c(0.3, 0.9)),
    list(exposure = c(2, 5), rates = c(1, 3)),
    list(exposure = c(1, 1, 1), rates = c(1, 3, 2.3))
  )
  for (case in cases) {
    k <- length(case$rates)
    fam <- product_family(lapply(
      case$exposure,
      poisson_family,
      chart = "log_rate"
    ))
    pooled <- sum(case$exposure * case$rates) / sum(case$exposure)
    x <- likelihood(fam(log(case$rates))) / likelihood(fam(log(rep(pooled, k))))
    b <- bound_sup(x, null_model(fam, equal_rates(k)), tol = 1e-4)
    # The expectation is one all along the null.
    expect_identical(b@status, "converged")
    expect_equal(b@sup_lb, 1, tolerance = 1e-6)
    expect_equal(b@sup_ub, 1, tolerance = 2e-4)
  }
  # A denominator below the pooled rate: this one does diverge.
  fam <- product_family(
    poisson_family(1, chart = "log_rate"),
    poisson_family(1, chart = "log_rate")
  )
  x <- likelihood(fam(log(c(1, 3)))) / likelihood(fam(log(c(1.9, 1.9))))
  b <- bound_sup(x, null_model(fam, equal_rates(2L)), tol = 1e-4)
  expect_identical(b@sup_ub, Inf)
  expect_identical(b@status, "stalled")
  expect_true(is.finite(b@sup_lb))
  expect_true(nzchar(b@notes))
})

test_that("a flat cell's pieces keep its dimension under rounding", {
  one <- poisson_family(1, chart = "log_rate")
  fam <- product_family(one, one, one)
  # A line, and a plane, neither through the origin.
  equalities <- list(rbind(c(1, -1, 0), c(0, 1, -1)), rbind(c(1, -1, 0)))
  for (a in equalities) {
    region <- h_region(
      a = a,
      b = log(c(1.3, 3.7))[seq_len(nrow(a))],
      eq = rep(TRUE, nrow(a))
    )
    geometry <- cell_geometry(fam, null_model(fam, region)@cells[[1L]])
    p <- nrow(geometry$U)
    V <- slab_vertices(geometry$base, geometry$U, numeric(p), rep(1.7, p))
    pieces <- triangulate_flat(V, geometry$coords)
    expect_true(all(vapply(pieces, nrow, integer(1L)) == 4L - nrow(a)))
    expect_false(anyNA(unlist(pieces)))
  }
})

test_that("Poisson rates in a fixed ratio cancel, whatever the rounding", {
  one <- poisson_family(1, chart = "log_rate")
  fam <- product_family(one, one)
  for (ratio in c(1.3, 2, 3.7, 10)) {
    null <- null_model(
      fam,
      h_region(a = rbind(c(1, -1)), b = log(ratio), eq = TRUE)
    )
    below <- log(4 / (1 + ratio) * c(ratio, 1))
    x <- likelihood(fam(log(c(1, 3)))) / likelihood(fam(below))
    b <- bound_sup(x, null, tol = 1e-4)
    expect_identical(b@status, "converged")
    expect_equal(b@sup_ub, 1, tolerance = 2e-4)
    expect_lt(b@iterations, 1000L)
  }
})

test_that("a one-sided Poisson null, and Gaussian factors, cancel too", {
  one <- poisson_family(1, chart = "log_rate")
  fam <- product_family(one, one)
  x <- likelihood(fam(log(c(1, 3)))) / likelihood(fam(log(c(2, 2))))
  null <- null_model(fam, h_region(a = rbind(c(-1, 1)), b = 0))
  b <- bound_sup(x, null, tol = 1e-3)
  expect_identical(b@status, "converged")
  expect_equal(b@sup_ub, 1, tolerance = 2e-3)

  line <- gaussian_location_family(d = 1L)
  fam <- product_family(line, line)
  x <- likelihood(fam(c(-0.5, 0.7))) / likelihood(fam(c(0.1, 0.1)))
  null <- null_model(fam, h_region(a = rbind(c(1, -1)), b = 0, eq = TRUE))
  b <- bound_sup(x, null, tol = 1e-4)
  expect_identical(b@status, "converged")
  expect_equal(b@sup_ub, 1, tolerance = 2e-4)
})

test_that("the joint Poisson bound holds, with and without rays", {
  set.seed(1)
  finite <- 0L
  for (trial in 1:500) {
    k <- sample(2:4, 1L)
    coef <- stats::rnorm(k) * exp(stats::rnorm(k))
    V <- matrix(stats::rnorm(3L * k), 3L)
    n_rays <- sample(0:2, 1L)
    rays <- matrix(sample(-1:2, n_rays * k, replace = TRUE), n_rays, k)
    bound <- poisson_tilt_sup(coef, V, rays)
    if (!is.finite(bound)) {
      next
    }
    finite <- finite + 1L
    lambda <- matrix(stats::rexp(120), 40L)
    t <- matrix(stats::rexp(40L * n_rays, 0.3), 40L, n_rays)
    at <- rbind(V, (lambda / rowSums(lambda)) %*% V + t %*% rays)
    seen <- max(exp(at) %*% coef)
    expect_lte(seen, bound + 1e-9 * max(1, abs(seen)))
  }
  expect_gt(finite, 100L)
})

test_that("a vertex value lost to rounding is not used", {
  one <- poisson_family(1, chart = "log_rate")
  fam <- product_family(one, one)
  x <- likelihood(fam(log(c(1, 3)))) / likelihood(fam(log(c(2, 2))))
  value <- vertex_evaluator(fam, x, NULL)
  expect_equal(value(c(5, 5))$value, 0, tolerance = 1e-9)
  # Every one of these is one; computed at 40 it overflows.
  expect_identical(value(c(40, 40))$value, NaN)
  expect_match(value(c(40, 40))$why, "lost to rounding")
})
