# Exact rational input to the region constructors, and `rationalise()`.

# The K-candidate plurality alternative {theta_1 >= every theta_j}, triangulated
# into one simplex per ordering of the rivals. Its vertices are 1/m on the top
# m candidates, so for K >= 3 some are not doubles.
plurality_alternative <- function(k, exact) {
  perms <- function(v) {
    if (length(v) <= 1L) {
      return(list(v))
    }
    do.call(
      c,
      lapply(seq_along(v), \(i) {
        lapply(perms(v[-i]), \(p) c(v[i], p))
      })
    )
  }
  Reduce(
    `|`,
    lapply(perms(2:k), function(s) {
      ord <- c(1L, s)
      v <- t(vapply(
        seq_len(k),
        function(m) {
          x <- numeric(k)
          x[ord[seq_len(m)]] <- 1 / m
          x
        },
        numeric(k)
      ))
      simplex_region(vertices = if (exact) rationalise(v) else v)
    })
  )
}


test_that("rationalise reads doubles as the fractions they round", {
  expect_identical(rationalise(1 / 3), "1/3")
  expect_identical(rationalise(1 - 2 / 3), "1/3")
  expect_identical(rationalise(0.1), "1/10")
  expect_identical(rationalise(-2 / 7), "-2/7")
  expect_identical(rationalise(0.5), "1/2")
  expect_identical(rationalise(3), "3")
  expect_identical(rationalise(0), "0")
  # The exact double when no simple fraction explains it.
  expect_identical(rationalise(sqrt(2)), rcdd::d2q(sqrt(2)))
  expect_identical(rationalise(pi), rcdd::d2q(pi))
  # Shape is kept.
  m <- matrix(c(1, 1, 1, 0) / 3, 2, 2, dimnames = list(c("a", "b"), NULL))
  r <- rationalise(m)
  expect_identical(dim(r), dim(m))
  expect_identical(dimnames(r), dimnames(m))
  expect_identical(unname(r[2, 2]), "0")
  # Always within the tolerance of the input.
  x <- c(1 / 3, 5 / 12, 1 / 6, sqrt(3), 1e-300, 123456.789)
  expect_true(all(
    abs(rcdd::q2d(rationalise(x)) - x) <=
      8 * .Machine$double.eps * pmax(1, abs(x))
  ))
})


test_that("rationalise rejects what has no rational form", {
  expect_error(rationalise(NA_real_), "finite")
  expect_error(rationalise(Inf), "finite")
  expect_error(rationalise("1/3"), "numeric")
  expect_error(rationalise(0.5, tol = -1), "tol")
  expect_error(rationalise(0.5, max_denominator = 0), "max_denominator")
})


test_that("as_qmatrix takes rational strings exactly, in lowest terms", {
  expect_identical(as_qmatrix("1/3"), "1/3")
  expect_identical(as_qmatrix(c("2/4", "3/1", "-0")), c("1/2", "3", "0"))
  m <- matrix(c("1/3", "2/3"), 1, 2)
  expect_identical(dim(as_qmatrix(m)), c(1L, 2L))
  # Checked before GMP sees it: a zero denominator would end the session.
  expect_error(as_qmatrix("1/0"), "q != 0")
  expect_error(as_qmatrix("0.5"), "rationals")
  expect_error(as_qmatrix("abc"), "rationals")
})


test_that("simplex_region keeps exact rational vertices exact", {
  v <- rbind(c(1, 0, 0), c(1, 1, 0) / 2, c(1, 1, 1) / 3)
  exact <- simplex_region(vertices = rationalise(v))
  qv <- exact@hv@qv[, -(1:2), drop = FALSE]
  expect_true(any(apply(qv, 1L, \(r) all(r == "1/3"))))
  # The doubles are derived from the rationals, so they match the input.
  expect_equal(exact@vertices[order(exact@vertices[, 3]), ], v[order(v[, 3]), ])
  # Character vertices may also be written by hand.
  by_hand <- simplex_region(
    vertices = rbind(
      c("1", "0", "0"),
      c("1/2", "1/2", "0"),
      c("1/3", "1/3", "1/3")
    )
  )
  expect_identical(by_hand@hv@qh, exact@hv@qh)
  expect_error(
    simplex_region(vertices = matrix(c("1/0", "0", "0", "1"), 2)),
    "q != 0"
  )
})


test_that("exact vertices lie exactly in the simplex, rounded ones do not", {
  space <- simplex_region(vertices = diag(nrow = 3))
  v <- rbind(c(1, 0, 0), c(1, 1, 0) / 2, c(1, 1, 1) / 3)
  expect_false(region_subset(simplex_region(vertices = v), space))
  expect_true(region_subset(simplex_region(vertices = rationalise(v)), space))
})


test_that("a truncated Dirichlet over exact alternative cells is a mixing measure", {
  for (k in 3:4) {
    fam <- multinomial_family(n_trials = 4L, k = k)
    w_exact <- truncated_dirichlet(
      alpha = k:1,
      region = plurality_alternative(k, exact = TRUE)
    )
    q <- fam(w_exact)
    expect_true(S7::S7_inherits(q, mixture))
  }
})


test_that("rounded vertices draw an error that says so", {
  fam <- multinomial_family(n_trials = 4L, k = 3L)
  w_rounded <- truncated_dirichlet(
    alpha = 3:1,
    region = plurality_alternative(3L, exact = FALSE)
  )
  expect_error(fam(w_rounded), "rationalise")
})


test_that("a genuinely outside mixing measure keeps the original error", {
  fam <- multinomial_family(n_trials = 4L, k = 3L)
  outside <- simplex_region(
    vertices = rbind(
      c(1, 0, 0),
      c(0, 1, 0),
      c(0.6, 0.6, -0.2)
    )
  )
  expect_error(
    fam(truncated_dirichlet(alpha = c(1, 1, 1), region = outside)),
    "outside the family's parameter space|outside|simplex"
  )
})
