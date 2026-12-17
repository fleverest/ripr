# Tests for the polyhedron base class in R/region.R.
#
# Every implemented convex region is a polyhedron, and the base coordinate map is
# written once against the generator triple. Coordinates are the generator
# weights themselves (barycentric on the vertices, non-negative ray
# coefficients and free lineality coords) so the map is linear and the
# constraints are handed to the optimiser explicitly through `lower` and `heq`.

# Check a coordinate matrix against the coordinates' own constraint declaration.
expect_feasible <- function(ch, u_mat) {
  expect_true(all(
    u_mat >=
      matrix(
        ch$lower,
        nrow(u_mat),
        ncol(u_mat),
        byrow = TRUE
      )
  ))
  if (!is.null(ch$heq)) {
    for (i in seq_len(nrow(u_mat))) {
      expect_equal(ch$heq(u_mat[i, ]), 0, tolerance = rounding_tol(1))
    }
  }
}

# --- The coordinate identity -------------------------------------------------------

test_that("the coordinates are the linear generator map on a polytope", {
  square <- polytope_region(
    vertices = rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1))
  )
  vertices <- square@vertices

  ch <- search_coords(square)
  # One coordinate per vertex: the simplex constraint is declared, not
  # substituted out.
  expect_identical(ch$n_par, 4L)
  expect_identical(ch$lower, rep(0, 4L))
  set.seed(1)
  u_mat <- ch$seed(50L)
  expect_feasible(ch, u_mat)
  for (i in seq_len(nrow(u_mat))) {
    u <- u_mat[i, ]
    expect_equal(ch$to_theta(u), as.vector(u %*% vertices))
    # The map is linear, so the jacobian is the generator matrix itself,
    # one generator per column as a Jacobian has it.
    expect_equal(ch$jacobian(u), t(vertices))
  }
  expect_equal(ch$to_theta_batch(u_mat), u_mat %*% vertices)
  # Barycentric coordinates hit the vertices exactly.
  for (j in 1:4) {
    expect_identical(ch$to_theta(diag(nrow = 4)[j, ]), vertices[j, ])
  }
})


test_that("the coordinates anchor a halfspace and free its hyperplane", {
  for (space in list(
    halfspace_region(normal = c(1, -1), offset = 0),
    halfspace_region(normal = c(1, -1, 0), offset = 2),
    halfspace_region(normal = c(2, 1, -1), offset = -1)
  )) {
    g <- space@generators
    d <- ncol(g$v)
    anchor <- as.numeric(g$v)
    basis <- g$l
    unit <- -as.numeric(g$r)
    # Coordinates are (z, c): the position on the bounding hyperplane and the
    # distance inward along the one ray. A lone vertex contributes no
    # coordinate of its own.
    to_theta <- function(u) {
      anchor + as.vector(u[-d] %*% basis) - u[d] * unit
    }

    ch <- search_coords(space)
    expect_identical(ch$n_par, d)
    expect_identical(ch$lower, c(rep(-Inf, d - 1L), 0))
    expect_null(ch$heq)
    set.seed(3)
    u_mat <- ch$seed(50L)
    expect_feasible(ch, u_mat)
    for (i in seq_len(nrow(u_mat))) {
      expect_equal(ch$to_theta(u_mat[i, ]), to_theta(u_mat[i, ]))
      expect_equal(ch$jacobian(u_mat[i, ]), cbind(t(basis), -unit))
    }
  }
})


test_that("the coordinates of a point region are empty", {
  theta <- c(0.5, 0.3, 0.2)
  space <- point_region(theta = theta)

  ch <- search_coords(space)
  expect_identical(ch$n_par, 0L)
  expect_identical(ch$to_theta(numeric(0)), theta)
  expect_identical(ch$jacobian(numeric(0)), matrix(0, 3L, 0L))
  expect_identical(ch$from_theta(theta), numeric(0))
  expect_identical(dim(ch$seed(5L)), c(5L, 0L))
})


test_that("the coordinates of an unconstrained region are the identity", {
  space <- real_region(3L)

  ch <- search_coords(space)
  expect_identical(ch$n_par, 3L)
  expect_identical(ch$lower, rep(-Inf, 3L))
  expect_null(ch$heq)
  set.seed(4)
  u_mat <- ch$seed(50L)
  for (i in seq_len(nrow(u_mat))) {
    expect_equal(ch$to_theta(u_mat[i, ]), u_mat[i, ])
    expect_equal(ch$jacobian(u_mat[i, ]), diag(nrow = 3L))
  }
  expect_equal(ch$to_theta_batch(u_mat), u_mat)
})


test_that("from_theta returns feasible coordinates, exactly at a vertex", {
  # The optimiser is seeded from `from_theta` of the current atoms, so the
  # coordinates must satisfy the declared constraints; SLSQP starts from them.
  s <- simplex_region(
    vertices = rbind(c(0.5, 0.5, 0), c(0, 1, 0), c(0, 0, 1))
  )
  ch <- search_coords(s)
  interior <- as.vector(c(0.2, 0.5, 0.3) %*% s@vertices)
  expect_feasible(ch, matrix(ch$from_theta(interior), nrow = 1L))

  # A vertex is recovered exactly, up to the floating point of the
  # least-squares solve.
  vertex <- s@vertices[2L, ]
  u <- ch$from_theta(vertex)
  expect_equal(u, c(0, 1, 0), tolerance = rounding_tol(1))
  expect_equal(ch$to_theta(u), vertex, tolerance = rounding_tol(1))
  expect_feasible(ch, matrix(u, nrow = 1L))
})


# --- Generators and facets ----------------------------------------------------

test_that("declared facets are stored exactly; derived facets describe the hull", {
  h <- halfspace_region(normal = c(1, -1, 0), offset = 2)
  expect_identical(
    h@facets,
    list(a = matrix(c(1, -1, 0), nrow = 1L), b = 2, eq = FALSE)
  )

  p <- point_region(theta = c(0.5, 0.3, 0.2))
  expect_identical(p@facets$eq, rep(TRUE, 3L))
  expect_identical(p@facets$b, c(0.5, 0.3, 0.2))

  expect_identical(nrow(real_region(3L)@facets$a), 0L)

  # A polytope derives its facets once at construction: the unit square has
  # four, and they cut out exactly the square.
  square <- polytope_region(
    vertices = rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1))
  )
  expect_identical(nrow(square@facets$a), 4L)
  expect_true(contains(square, c(0.5, 0.5)))
  expect_true(contains(square, c(0, 0)))
  expect_false(contains(square, c(1.1, 0.5)))
  expect_false(contains(square, c(0.5, -0.1)))
})


# --- The new constructors -----------------------------------------------------

test_that("polyhedron_region() builds from generators", {
  # The halfspace `{theta_1 <= 0}` in R^2, by hand.
  space <- polyhedron_region(
    vertices = matrix(c(0, 0), nrow = 1L),
    rays = matrix(c(-1, 0), nrow = 1L),
    lines = matrix(c(0, 1), nrow = 1L)
  )
  expect_true(S7_inherits(space, polyhedron_region))
  expect_identical(space_dim(space), 2L)
  expect_false(is_bounded(space))
  expect_true(contains(space, c(-3, 5)))
  expect_false(contains(space, c(1, 0)))

  # A cone with no vertices is anchored at the origin.
  cone <- polyhedron_region(rays = rbind(c(1, 0), c(0, 1)))
  expect_identical(cone@generators$v, matrix(0, 1L, 2L))
  expect_true(contains(cone, c(2, 3)))
  expect_false(contains(cone, c(-1, 1)))

  expect_error(polyhedron_region(), "cannot all be NULL")
  expect_error(
    polyhedron_region(vertices = rbind(c(0, Inf))),
    "finite"
  )
})


test_that("h_region() builds from the half-space form and keeps the rows", {
  square <- h_region(
    a = rbind(diag(nrow = 2), -diag(nrow = 2)),
    b = c(1, 1, 0, 0)
  )
  expect_true(S7_inherits(square, polyhedron_region))
  expect_true(is_bounded(square))
  v <- square@generators$v
  expect_identical(nrow(v), 4L)
  expect_true(contains(square, c(0.5, 0.5)))
  expect_false(contains(square, c(1.5, 0.5)))
  # The declared rows are the facets, untouched.
  expect_identical(square@facets$b, c(1, 1, 0, 0))

  half <- h_region(a = matrix(c(1, -1), nrow = 1L), b = 0)
  expect_false(is_bounded(half))
  expect_true(contains(half, c(-1, 1)))

  # Infeasible constraints are refused rather than fabricating an anchor.
  expect_error(
    h_region(a = rbind(c(1, 0), c(-1, 0)), b = c(0, -1)),
    "no common solution"
  )
})


test_that("the parent validator runs through every subclass constructor", {
  # S7 skips recursive validation at construction when the parent class is
  # concrete, assuming the parent's constructor already validated its part.
  # That holds only because every subclass constructor delegates to
  # `polyhedron_region()`; built directly on `new_object(S7_object(), ...)`,
  # a logical vertex matrix would slip through unvalidated.
  expect_error(polytope_region(vertices = diag(nrow = 2) > 0), "numeric matrix")
  expect_error(simplex_region(vertices = diag(nrow = 2) > 0), "numeric matrix")
  expect_error(
    polyhedron_region(vertices = diag(nrow = 2) > 0),
    "numeric matrix"
  )

  # Integer matrices are numeric already and flow through as they are.
  square <- polytope_region(
    vertices = matrix(
      c(0L, 0L, 1L, 0L, 1L, 1L, 0L, 1L),
      nrow = 4L,
      byrow = TRUE
    )
  )
  expect_identical(nrow(square@facets$a), 4L)
})


# --- from_theta: the constrained recovery -------------------------------------

test_that("the coordinates round-trip both ways on a full polyhedron", {
  # One region exercising every generator block at once: four vertices, two
  # rays and two lines in R^7, in general position so the seven free
  # directions are independent and the coordinates are identifiable. That
  # makes the round-trip two-sided: coordinates survive to_theta then
  # from_theta, and points survive from_theta then to_theta.
  set.seed(5)
  space <- polyhedron_region(
    vertices = matrix(round(stats::rnorm(7 * 4), 1), ncol = 7, byrow = TRUE),
    rays = matrix(round(stats::rnorm(7 * 2), 1), ncol = 7, byrow = TRUE),
    lines = matrix(round(stats::rnorm(7 * 2), 1), ncol = 7, byrow = TRUE)
  )
  ch <- search_coords(space)
  expect_identical(ch$n_par, 8L)

  u_mat <- ch$seed(20L)
  expect_feasible(ch, u_mat)
  for (i in seq_len(nrow(u_mat))) {
    u <- u_mat[i, ]
    theta <- ch$to_theta(u)
    u_rt <- ch$from_theta(theta)
    expect_equal(u_rt, u, tolerance = 1e-9)
    expect_equal(ch$to_theta(u_rt), theta, tolerance = 1e-9)
  }
})


test_that("from_theta of an outside point recovers the projection", {
  # The recovery minimises the distance to the region, so the
  # recovered coordinates map to the Euclidean projection.
  square <- polytope_region(
    vertices = rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1))
  )
  ch <- search_coords(square)
  outside <- c(2, 0.5)
  expect_equal(
    ch$to_theta(ch$from_theta(outside)),
    c(1, 0.5),
    tolerance = 1e-6
  )
  expect_equal(project(square, outside), c(1, 0.5), tolerance = 1e-6)
})


# --- Printing -----------------------------------------------------------------

test_that("regions print a geometric summary, not a property dump", {
  square <- polytope_region(
    vertices = rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1))
  )
  expect_output(print(square), "4 vertices in R\\^2")
  expect_output(print(square), "facets: 4 inequalities")
  expect_output(print(square), "vertices:")

  h <- halfspace_region(normal = c(1, -1, 0), offset = 2)
  expect_output(print(h), "unbounded")
  expect_output(print(h), "facets: 1 inequality")

  p <- point_region(theta = c(0.5, 0.3, 0.2))
  expect_output(print(p), "the point \\(0.5, 0.3, 0.2\\)")
  expect_output(print(p), "facets: 3 equalities")

  expect_output(print(real_region(3L)), "all of R\\^3")
  expect_output(print(real_region(3L)), "facets: none")

  expect_match(
    format(simplex_region(vertices = diag(nrow = 3))),
    "3 vertices in R\\^3"
  )
})


test_that("facets cannot be declared, only derived", {
  tri_v <- rbind(c(0, 0), c(1, 0), c(0, 1))
  expect_error(
    polytope_region(vertices = tri_v, facets = list(a = 1)),
    "unused argument"
  )
  # The derived views are read-only, so the halves cannot desync after
  # construction.
  tri <- polytope_region(vertices = tri_v)
  expect_error(tri@facets <- list(a = 1), "read-only")
  expect_error(tri@generators <- list(), "read-only")
  expect_error(tri@hv <- list(), "must be <ripr::hv_region>")
  # And the internal door takes only the record type.
  expect_error(
    polyhedron_region(.hv = list(h = NULL, v = list())),
    "must be <ripr::hv_region>"
  )
  expect_error(
    polyhedron_region(vertices = tri_v, .hv = tri@hv),
    "cannot both be given"
  )
})


test_that("a large generator count still derives its facets at construction", {
  # 101 vertices on a circle: the record holds the exact H-side however many
  # generators there are.
  angle <- 2 * pi * seq_len(101L) / 101
  many <- polytope_region(vertices = cbind(cos(angle), sin(angle)))

  h <- many@facets
  expect_identical(nrow(h$a), 101L)
  # Every declared vertex satisfies every derived facet.
  expect_true(all(tcrossprod(h$a, many@vertices) <= h$b + rounding_tol(1)))
  expect_output(print(many), "facets: 101 inequalities")

  # A large simplex validates from its derived equality rows.
  s101 <- simplex_region(vertices = diag(nrow = 101))
  expect_identical(sum(s101@facets$eq), 1L)
})


test_that("constructors refuse malformed input by name", {
  expect_error(polyhedron_region(rays = c(1, 0)), "must be matrices")
  expect_error(h_region(a = c(1, -1), b = 0), "numeric matrix")
  expect_error(
    h_region(a = matrix(c(1, -1), nrow = 1L), b = c(0, 1)),
    "one entry per row"
  )
  expect_error(
    h_region(a = matrix(c(1, -1), nrow = 1L), b = 0, eq = NA),
    "TRUE or FALSE"
  )
  expect_error(point_region(theta = c(0.5, Inf)), "finite numeric vector")
})


test_that("a one-dimensional halfspace works without a basis", {
  # `d = 1` leaves no hyperplane basis to derive; the constructor must not
  # index one into existence.
  h <- halfspace_region(normal = 2, offset = 1)
  expect_identical(space_dim(h), 1L)
  expect_true(contains(h, 0))
  expect_false(contains(h, 1))
})

test_that("an equality written as two inequalities is canonicalised", {
  seg <- h_region(
    a = rbind(c(1, 1), c(-1, -1), c(-1, 0), c(1, 0)),
    b = c(1, -1, 0, 1)
  )
  expect_equal(sum(q_hrep(seg)[, 1L] == "1"), 1L)
})

test_that("zero rays and lines are refused", {
  expect_error(polyhedron_region(rays = rbind(c(0, 0))), "nonzero")
  expect_error(
    polyhedron_region(vertices = rbind(c(0, 0)), lines = rbind(c(0, 0))),
    "nonzero"
  )
})
