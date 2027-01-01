# The enclosure interface, exercised by a method that is not Bernstein: a
# standalone Lipschitz bound on a function `g`.

lipschitz_enclosure <- S7::new_class(
  "lipschitz_enclosure",
  parent = enclosure,
  properties = list(g = S7::class_function, L = S7::class_numeric),
  constructor = function(g, L) {
    S7::new_object(
      S7::S7_object(),
      label = "lipschitz",
      g = g,
      L = L
    )
  }
)

g_at_vertices <- function(enc, box) apply(box$V, 1L, enc@g)

S7::method(enclosure_roots, lipschitz_enclosure) <- function(enclosure, cell) {
  list(list(V = cell@vertices))
}

# Every point of a simplex is within its diameter of a vertex.
S7::method(enclosure_upper, lipschitz_enclosure) <- function(enclosure, box) {
  diameter <- max(stats::dist(box$V))
  max(g_at_vertices(enclosure, box)) + enclosure@L * diameter
}

S7::method(enclosure_best, lipschitz_enclosure) <- function(enclosure, box) {
  values <- g_at_vertices(enclosure, box)
  j <- which.max(values)
  list(value = values[[j]], theta = box$V[j, ])
}

S7::method(enclosure_split, lipschitz_enclosure) <- function(
  enclosure,
  box,
  edge
) {
  mid <- colMeans(box$V[edge, , drop = FALSE])
  lapply(edge, function(i) {
    V <- box$V
    V[i, ] <- mid
    list(V = V)
  })
}


test_that("bnb brackets the supremum with the new method", {
  # g(theta) = `-|theta - c|^2` peaks (at zero) in the interior of the
  # simplex. The gradient is bounded by `2 sqrt(2)` on the simplex.
  centre <- c(0.2, 0.3, 0.5)
  enc <- lipschitz_enclosure(
    g = function(theta) -sum((theta - centre)^2),
    L = 2 * sqrt(2)
  )
  roots <- enclosure_roots(enc, simplex_region(vertices = diag(nrow = 3)))
  res <- branch_and_bound(enc, roots, tol = 1e-2, max_iter = 20000L)

  expect_identical(res$status, "converged")
  expect_gte(res$bound, 0)
  expect_lte(res$bound - res$incumbent, 1e-2)
  expect_lte(res$incumbent, 0)
  expect_gt(res$iterations, 0L)

  # The leaves tile the original simplex:
  area <- function(V) abs(det(cbind(V[, 1:2], 1))) / 2
  leaves <- Filter(function(b) b$fate != "split", res$history)
  expect_equal(
    sum(vapply(leaves, function(b) area(b$V), numeric(1L))),
    area(diag(nrow = 3)),
    tolerance = 1e-12
  )
})

test_that("the default edge is the longest", {
  enc <- lipschitz_enclosure(g = function(theta) 0, L = 0)
  V <- diag(nrow = 3)
  V[1L, ] <- c(0.5, 0.5, 0)
  expect_identical(enclosure_edge(enc, list(V = V)), c(2L, 3L))
})

test_that("bounding_method() says why a pair cannot be bounded", {
  fam <- gaussian_location_family(d = 2L)
  cell <- simplex_region(vertices = rbind(c(0, 0), c(1, 0), c(0, 1)))
  x <- random_variable(function(z) rep(1, nrow(z)), fam@sample_space)
  why <- bounding_method(fam, cell, x)
  expect_type(why, "character")
  expect_match(why, "cannot bound gaussian_location_family expectations")
  expect_match(why, "never negative")
  # A family that is not an exponential family has no method beyond points.
  bare <- parametric_family(
    sample_space = count_space(n_trials = 4L, k = 3L),
    parameter_space = simplex_region(vertices = diag(nrow = 3))
  )
  y <- random_variable(function(z) rep(1, nrow(z)), bare@sample_space)
  expect_match(
    bounding_method(bare, simplex_region(vertices = diag(nrow = 3)), y),
    "No bounding method is implemented"
  )
})

test_that("bounding_method() selects bernstein for multinomial simplices", {
  # A point goes to the point method, as for every family.
  fam <- multinomial_family(n_trials = 4L, k = 3L)
  x <- likelihood(fam(c(0.5, 0.3, 0.2)))
  expect_true(S7::S7_inherits(
    bounding_method(fam, simplex_region(vertices = diag(nrow = 3)), x),
    bernstein_enclosure
  ))
  expect_true(S7::S7_inherits(
    bounding_method(fam, point_region(theta = c(0.5, 0.3, 0.2)), x),
    point_enclosure
  ))
})

test_that("a family with no enclosure of its own gets point evaluation", {
  # Enumerable sample space and no method registered: only points can be
  # bounded, by exact evaluation.
  fam <- parametric_family(
    sample_space = count_space(n_trials = 4L, k = 3L),
    parameter_space = simplex_region(vertices = diag(nrow = 3))
  )
  x <- random_variable(function(z) rep(1, nrow(z)), fam@sample_space)
  expect_true(S7::S7_inherits(
    bounding_method(fam, point_region(theta = c(0.5, 0.3, 0.2)), x),
    point_enclosure
  ))
  expect_match(
    bounding_method(fam, simplex_region(vertices = diag(nrow = 3)), x),
    "No bounding method is implemented"
  )
})

test_that("a point enclosure bounds a point by its exact value", {
  fam <- multinomial_family(n_trials = 4L, k = 3L)
  outcomes <- enumerate_space(fam@sample_space)
  x <- likelihood(fam(c(0.5, 0.3, 0.2))) / likelihood(fam(c(0.2, 0.5, 0.3)))
  theta <- c(0.4, 0.35, 0.25)
  enc <- prepare_enclosure(
    point_enclosure(),
    x,
    fam,
    list(engine = exact_engine())
  )
  root <- enclosure_roots(enc, point_region(theta = theta))[[1L]]
  direct <- sum(exp(log_density(fam(theta), outcomes)) * x(outcomes))
  expect_equal(enclosure_upper(enc, root), direct)
  expect_equal(enclosure_best(enc, root)$value, direct)
  expect_error(enclosure_split(enc, root, c(1L, 1L)), "cannot be split")
})


# --- Several roots, and boxes the method declares final -----------------------

# The Lipschitz toy again, on the two halves of the simplex, with a say over
# which boxes are final.
halves_enclosure <- S7::new_class(
  "halves_enclosure",
  parent = lipschitz_enclosure,
  properties = list(mark = S7::class_function),
  constructor = function(g, L, mark = identity) {
    S7::new_object(lipschitz_enclosure(g = g, L = L), mark = mark)
  }
)

S7::method(enclosure_roots, halves_enclosure) <- function(enclosure, cell) {
  V <- cell@vertices
  mid <- (V[1L, ] + V[2L, ]) / 2
  lapply(
    list(rbind(V[1L, ], mid, V[3L, ]), rbind(mid, V[2L, ], V[3L, ])),
    function(v) enclosure@mark(list(V = v))
  )
}

halves_run <- function(mark = identity, ...) {
  centre <- c(0.2, 0.3, 0.5)
  enc <- halves_enclosure(
    g = function(theta) -sum((theta - centre)^2),
    L = 2 * sqrt(2),
    mark = mark
  )
  roots <- enclosure_roots(enc, simplex_region(vertices = diag(nrow = 3)))
  branch_and_bound(enc, roots, tol = 0.25, ...)
}

test_that("a search over several roots covers all of them", {
  res <- halves_run(max_iter = 20000L)
  expect_identical(res$status, "converged")
  expect_gte(res$bound, 0)
  expect_lte(res$bound - res$incumbent, 0.25)
  expect_identical(sum(is.na(vapply(res$history, `[[`, 1L, "parent"))), 2L)
})

test_that("a final box is never split, and stalls the search if it must be", {
  final <- function(box) c(box, list(final = "cannot refine this box"))
  res <- halves_run(mark = final, max_iter = 20000L)
  expect_identical(res$status, "stalled")
  expect_identical(res$note, "cannot refine this box")
  expect_identical(res$iterations, 0L)
  # The bound is still the roots' bound.
  expect_gte(res$bound, 0)
})

test_that("the search stalls only when a final box holds the gap open", {
  reason <- function(bound, open_bound, it = 0L) {
    stop_reason(2L, bound, open_bound, incumbent = 1, tol = 0.1, it, 10L)
  }
  # Within `tol` whatever is final.
  expect_identical(reason(bound = 1.05, open_bound = 1), "converged")
  # Only the final boxes are above the incumbent.
  expect_identical(reason(bound = 5, open_bound = 1.05), "stalled")
  expect_identical(reason(bound = Inf, open_bound = -Inf), "stalled")
  # An open box is still above it: go on, until the budget.
  expect_null(reason(bound = 5, open_bound = 2))
  expect_identical(reason(bound = 5, open_bound = 2, it = 10L), "budget")
})

test_that("a diverging box ends the search with an infinite bound", {
  diverging <- function(box) c(box, list(diverges = c(1, 0, -1)))
  res <- halves_run(mark = diverging, max_iter = 20000L)
  expect_identical(res$status, "diverges")
  expect_identical(res$bound, Inf)
  expect_match(res$note, "unbounded along \\(1, 0, -1\\)")
})

test_that("a search that runs out of splits says so", {
  res <- halves_run(max_iter = 3L)
  expect_identical(res$status, "budget")
  expect_identical(res$iterations, 3L)
})

# The Lipschitz toy with a valid bound that loosens as boxes shrink.
loosening_enclosure <- S7::new_class(
  "loosening_enclosure",
  parent = lipschitz_enclosure,
  constructor = function() {
    S7::new_object(lipschitz_enclosure(g = function(theta) 0, L = 0))
  }
)

S7::method(enclosure_upper, loosening_enclosure) <- function(enclosure, box) {
  1 / min(stats::dist(box$V))
}

test_that("splitting never loosens the bound", {
  enc <- loosening_enclosure()
  roots <- enclosure_roots(enc, simplex_region(vertices = diag(nrow = 3)))
  res <- branch_and_bound(enc, roots, tol = 0.1, max_iter = 20L)
  root_ub <- enclosure_upper(enc, roots[[1L]])

  expect_identical(res$bound, root_ub)
  expect_identical(res$trace, rep(root_ub, 20L))
  expect_lte(max(vapply(res$history, `[[`, numeric(1L), "ub")), root_ub)
})
