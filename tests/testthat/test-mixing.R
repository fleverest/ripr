# Properties of R/mixing.R.
#
# A mixing measure is a law over the parameter space and knows nothing of a
# sample space, so nothing here evaluates a density---that is test-mixture.R.

# --- Construction and validation ----------------------------------------------

test_that("finite_dist rejects weights that are not a probability vector", {
  comp <- rbind(c(0.5, 0.5), c(0.2, 0.8))
  expect_error(
    finite_dist(atoms = comp, weights = c(0.5, 0.6)),
    "sum to 1"
  )
  expect_error(
    finite_dist(atoms = comp, weights = c(1.2, -0.2)),
    "non-negative"
  )
  expect_error(
    finite_dist(atoms = comp, weights = 1),
    "one entry per row"
  )
})

test_that("finite_dist rejects atoms that are not a matrix", {
  expect_error(
    finite_dist(atoms = c(0.5, 0.5), weights = 1),
    "must be a matrix"
  )
})

test_that("finite_dist accepts a zero weight on a live atom", {
  # Frank-Wolfe drives weights to zero without removing atoms, so this state is
  # reachable mid-fit and must not error.
  m <- finite_dist(
    atoms = rbind(c(0.5, 0.5), c(0.1, 0.9)),
    weights = c(1, 0)
  )
  expect_equal(n_atoms(m), 2L)
})

# --- Accessors ----------------------------------------------------------------

test_that("atoms always returns a matrix, including for a point mass", {
  # Callers index atoms by row unconditionally; a dropped dimension here
  # would surface much later as a confusing subscript error.
  p <- dirac(theta = c(0.25, 0.75))
  expect_true(is.matrix(atoms(p)))
  expect_equal(atoms(p)[1L, ], c(0.25, 0.75))
})

test_that("dirac() is a one-atom finite_dist, not a class of its own", {
  p <- dirac(theta = c(0.25, 0.75))
  expect_true(S7::S7_inherits(p, finite_dist))
  expect_identical(attr(S7::S7_class(p), "name"), "finite_dist")
  expect_equal(n_atoms(p), 1L)
  expect_identical(
    p,
    finite_dist(atoms = rbind(c(0.25, 0.75)), weights = 1)
  )
  expect_error(dirac("a"), "numeric")
  expect_error(dirac(numeric()), "non-empty")
})

test_that("a single atom is drawn without consuming the random stream", {
  set.seed(1)
  before <- .Random.seed
  d <- draw(dirac(theta = c(0.5, 0.3, 0.2)), 3L)
  expect_identical(.Random.seed, before)
  expect_equal(d, matrix(c(0.5, 0.3, 0.2), 3L, 3L, byrow = TRUE))
})

test_that("weights dispatches on mixing measures without breaking stats", {
  f <- finite_dist(
    atoms = rbind(c(0.5, 0.5), c(0.1, 0.9)),
    weights = c(0.3, 0.7)
  )
  expect_identical(weights(f), stats::weights(f))
  expect_equal(weights(dirac(theta = c(0.5, 0.5))), 1)
  # The generic still works on the objects it was written for.
  expect_null(weights(stats::lm(mpg ~ wt, data = datasets::mtcars)))
})

# --- Pruning ------------------------------------------------------------------

test_that("prune drops small atoms and renormalises", {
  m <- finite_dist(
    atoms = rbind(c(0.5, 0.5), c(0.1, 0.9), c(0.2, 0.8)),
    weights = c(0.6, 1e-9, 0.4 - 1e-9)
  )
  p <- prune(m, threshold = 1e-6)
  expect_equal(n_atoms(p), 2L)
  expect_equal(sum(weights(p)), 1)
  expect_equal(p@atoms[1, ], c(0.5, 0.5))
})

test_that("prune keeps everything when nothing is below the threshold", {
  m <- finite_dist(
    atoms = rbind(c(0.5, 0.5), c(0.1, 0.9)),
    weights = c(0.4, 0.6)
  )
  expect_equal(prune(m, threshold = 1e-6), m)
})

test_that("prune errors rather than returning an empty mixing measure", {
  m <- finite_dist(
    atoms = rbind(c(0.5, 0.5), c(0.1, 0.9)),
    weights = c(0.5, 0.5)
  )
  expect_error(prune(m, threshold = 0.9), "no atom has weight above")
})

test_that("prune never merges coincident atoms", {
  # Pruning is by weight alone. Two atoms at the same parameter both survive,
  # which matters because Frank-Wolfe can add an atom where one already sits.
  theta <- c(0.5, 0.5)
  m <- finite_dist(
    atoms = rbind(theta, theta),
    weights = c(0.5, 0.5)
  )
  expect_equal(n_atoms(prune(m, threshold = 1e-6)), 2L)
})

# --- The reference point ------------------------------------------------------
#
# `ripr_init()` starts each part at the projection of a reference point: the
# mixing measure's own when the alternative is a mixture, the family's
# otherwise. Over a null that is the whole simplex the projection moves
# nothing, so the starting atom is the reference point itself.

start_from <- function(alternative, fam) {
  whole <- null_model(fam, simplex_region(vertices = diag(nrow = 3)))
  atoms(ripr_init(alternative, whole)@mixing)[1L, ]
}

test_that("the reference point lands inside the support, mode or not", {
  fam <- multinomial_family(n_trials = 4L, k = 3L)
  simplex <- simplex_region(vertices = diag(nrow = 3))
  ref <- function(W) start_from(mixture(fam, W), fam)

  # Concentrations above 1: the interior mode.
  expect_equal(ref(dirichlet(alpha = c(4, 3, 2))), c(3, 2, 1) / 6)
  # Below 1 the mode is on the boundary or undefined, so it falls back to
  # the mean.
  expect_equal(
    ref(dirichlet(alpha = c(0.5, 0.5, 0.5))),
    c(0.5, 0.5, 0.5) / 1.5
  )

  for (w in list(
    dirichlet(alpha = c(4, 3, 2)),
    dirichlet(alpha = c(1, 1, 1)),
    dirichlet(alpha = c(1, 5, 1))
  )) {
    expect_true(contains(simplex, ref(w)))
  }

  # A finite_dist offers its heaviest atom.
  w <- finite_dist(
    atoms = rbind(c(0.6, 0.2, 0.2), c(0.2, 0.2, 0.6)),
    weights = c(0.3, 0.7)
  )
  expect_equal(ref(w), atoms(w)[2L, ], tolerance = rounding_tol(1))
  expect_equal(ref(dirac(theta = c(0.5, 0.3, 0.2))), c(0.5, 0.3, 0.2))
})

test_that("a family has a reference point too, so ripr_init always has one", {
  # When the alternative is not a mixture there is no measure to take a point
  # from, and the family's own space answers instead, with its centroid. No
  # distribution the package ships over counts is anything but a mixture, so
  # the alternative here is one a user might write: uniform over the outcomes.
  fam <- multinomial_family(n_trials = 4L, k = 3L)
  flat <- S7::new_class(
    "flat_counts",
    parent = distribution,
    package = NULL
  )
  n_outcomes <- nrow(enumerate_space(fam@sample_space))
  S7::method(log_density, flat) <- function(dist, x) {
    rep(-log(n_outcomes), NROW(x))
  }
  p <- start_from(flat(sample_space = fam@sample_space), fam)
  expect_true(contains(fam@parameter_space, p))
  expect_equal(p, rep(1 / 3, 3))
})


# --- discretise ---------------------------------------------------------------

test_that("discretise turns any distribution into equally weighted atoms", {
  set.seed(1)
  W <- dirichlet(alpha = c(4, 3, 2))
  a <- discretise(W, 500L)

  expect_true(S7::S7_inherits(a, finite_dist))
  expect_equal(n_atoms(a), 500L)
  expect_equal(weights(a), rep(1 / 500, 500L))
  # Atoms are draws from W, so they lie in its support.
  expect_equal(rowSums(atoms(a)), rep(1, 500L))
})

test_that("discretise unblocks a pairing that has no induced density", {
  # A Dirichlet over a Gaussian family: the spaces are compatible (the simplex
  # sits inside R^3), so the mixture builds
  set.seed(1)
  fam <- gaussian_location_family(d = 3L)
  W <- dirichlet(alpha = c(4, 3, 2))

  expect_error(log_density(fam(W), c(0, 0, 0)), "no induced density")
  expect_error(log_density(fam(W), c(0, 0, 0)), "discretise")

  # Discretised, every family can mix over it.
  approx <- log_density(fam(discretise(W, 200L)), c(0.5, 0.3, 0.2))
  expect_true(is.finite(approx))
})

test_that("a discretised mixture approaches the exact one, and is not it", {
  # Where the exact mixture does exist, the discretised one is near it rather
  # than equal to it.
  set.seed(1)
  fam <- multinomial_family(n_trials = 6L, k = 3L)
  W <- dirichlet(alpha = c(4, 3, 2))
  x <- enumerate_space(fam@sample_space)
  exact <- exp(log_density(fam(W), x))

  err <- vapply(
    c(200L, 20000L),
    function(n) {
      max(abs(exp(log_density(fam(discretise(W, n)), x)) - exact))
    },
    numeric(1)
  )

  expect_gt(err[1], 1e-4) # not equal, at any n
  expect_lt(err[2], err[1] / 2) # but converging
  # And it is a proper distribution in its own right at every n.
  expect_equal(sum(exp(log_density(fam(discretise(W, 200L)), x))), 1)
})


# --- Printing -----------------------------------------------------------------

test_that("a mixing measure prints a summary, not a property dump", {
  expect_equal(
    format(dirac(theta = c(0.5, 0.3, 0.2))),
    "finite_dist: 1 atom in R^3"
  )
  out <- paste(
    capture.output(print(dirac(theta = c(0.5, 0.3, 0.2)))),
    collapse = "\n"
  )
  expect_match(out, "1 atom in R^3", fixed = TRUE)
  expect_no_match(out, "@")

  small <- finite_dist(
    atoms = rbind(c(0.6, 0.2, 0.2), c(0.2, 0.6, 0.2)),
    weights = c(0.3, 0.7)
  )
  expect_equal(format(small), "finite_dist: 2 atoms in R^3")
  out <- paste(capture.output(print(small)), collapse = "\n")
  expect_match(out, "<finite_dist>", fixed = TRUE)
  expect_match(out, "2 atoms in R^3", fixed = TRUE)
  # A small support is shown in full, atoms beside their weights.
  expect_match(out, "weight", fixed = TRUE)
  expect_match(out, "0.7", fixed = TRUE)
  expect_no_match(out, "@")
})

test_that("a large finite_dist prints its heaviest atom instead of a table", {
  big <- finite_dist(
    atoms = matrix(rep(c(0.6, 0.4), 12L), ncol = 2L, byrow = TRUE),
    weights = c(0.23, rep(0.07, 11L))
  )
  out <- paste(capture.output(print(big)), collapse = "\n")
  expect_match(out, "12 atoms in R^2", fixed = TRUE)
  expect_match(out, "heaviest atom (0.6, 0.4) with weight 0.23", fixed = TRUE)
  expect_no_match(out, "@")
})
