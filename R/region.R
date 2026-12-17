#' @include space.R
NULL

# --- The region hierarchy -----------------------------------------------------

#' Regions of a parameter space
#'
#' A `region` is a subset of \eqn{\mathbb{R}^d}{R^d} with convex geometry: a
#' null hypothesis, a family's parameter space, or a truncated prior's support.
#' Unlike a [count_space], it can be given search coordinates, projected onto and combined with
#' the set algebra.
#'
#' `region` is abstract. A [polyhedron_region] carries the geometry
#' ([space_dim()], [contains()], [project()], [search_coords()]); a [union_region] is a
#' finite union of convex regions and need not be convex. Every region answers
#' [parts()] (the convex regions it was declared as) and [cells()] (the convex
#' regions the algorithms decompose it into); these differ once a region is
#' triangulated.
#' @examples
#' # Every polyhedron_region is a region:
#' s <- simplex_region(vertices = diag(nrow = 3))
#' S7::S7_inherits(s, region)
#' S7::S7_inherits(s, polyhedron_region)
#'
#' # A union of them is a region, but not a convex one:
#' u <- union_region(s, halfspace_region(normal = c(1, -1, 0)))
#' S7::S7_inherits(u, region)
#' S7::S7_inherits(u, polyhedron_region)
#' @export
region <- new_class("region", parent = space, abstract = TRUE)


#' The convex regions a region was declared as
#'
#' What was originally constructed, unchanged; a convex region is its own only
#' part. Use [cells()] instead when feeding an optimiser or for visualisation.
#' @param space A [region].
#' @return A list of [polyhedron_region] objects.
#' @examples
#' s <- simplex_region(vertices = diag(nrow = 3))
#' parts(s)
#' parts(union_region(s, halfspace_region(normal = c(1, -1, 0))))
#' @export
parts <- new_generic("parts", "space", function(space) S7::S7_dispatch())


method(parts, region) <- function(space) list(space)


#' Number of convex regions a region was declared as
#' @keywords internal
#' @noRd
n_parts <- function(space) length(parts(space))


#' The convex regions a region decomposes into for optimisation
#'
#' A union returns its pieces and a triangulable geometry its triangulation;
#' any other region is its own only cell. Cells may overlap.
#' Contrast [parts()], which is what the region was declared as.
#' @param space A [region].
#' @param max_cells The number of simplices triangulation may produce before
#'   giving up. Defaults to the `ripr.max_cells` option, or `1000L` when that
#'   is unset.
#' @param .budget Internal: the shared budget a union hands its parts. Leave
#'   it `NULL`.
#' @return A list of [polyhedron_region] objects whose union is `space`.
#' @examples
#' cells(simplex_region(vertices = diag(nrow = 3)))
#' @export
cells <- new_generic(
  "cells",
  "space",
  function(
    space,
    max_cells = getOption("ripr.max_cells", 1000L),
    .budget = NULL
  ) {
    S7::S7_dispatch()
  }
)


#' The simplex budget one `cells()` call runs under
#' @keywords internal
#' @noRd
cell_budget <- function(max_cells) {
  budget <- new.env(parent = emptyenv())
  budget$left <- max_cells
  budget$max_cells <- max_cells
  budget
}


method(cells, region) <- function(
  space,
  max_cells = getOption("ripr.max_cells", 1000L),
  .budget = NULL
) {
  list(space)
}


# --- Generics on convex regions ------------------------------------------------

#' Search coordinates for a region
#'
#' Closures mapping between the parameter space and a coordinate space, with
#' the coordinate constraints stated so a constrained optimiser (SLSQP) can run
#' on the set.
#' @param space A [polyhedron_region].
#' @return A list comprising:
#' \describe{
#'   \item{`n_par`}{dimension of the coordinate space.}
#'   \item{`to_theta(u)`}{maps coordinates to the parameter vector.}
#'   \item{`to_theta_batch(u_mat)`}{`(N, n_par)` coordinates, one point per
#'   row, to `(N, d)` parameters.}
#'   \item{`from_theta(theta)`}{Coordinates for a point in the parameter space,
#'   satisfying the constraints.}
#'   \item{`jacobian(u)`}{`(d, n_par)` derivative of `to_theta` at `u`.}
#'   \item{`lower`}{length-`n_par` lower bounds on the coordinates; `-Inf`
#'   where a coordinate is free.}
#'   \item{`heq(u)`, `heqjac(u)`}{equality constraint (`heq(u) = 0` on the
#'   feasible set) and its Jacobian, or `NULL` when there is none.}
#'   \item{`seed(n)`}{`(n, n_par)` random feasible coordinates, one point per
#'   row, for a multi-start search, drawn to suit the space's own geometry.}
#' }
#' @examples
#' # One part of the K = 3 plurality null: `theta_1 <= theta_2` in the simplex.
#' s <- simplex_region(vertices = rbind(c(0.5, 0.5, 0), c(0, 1, 0), c(0, 0, 1)))
#' ch <- search_coords(s)
#' ch$n_par
#'
#' # Coordinates are barycentric weights over the three vertices ...
#' ch$to_theta(c(1 / 2, 1 / 4, 1 / 4))
#' ch$from_theta(c(0.1, 0.6, 0.3))
#'
#' # ... constrained to the simplex.
#' ch$lower
#' ch$heq(c(1 / 2, 1 / 4, 1 / 4))
#'
#' # An unbounded region also has lineality and cone coordinates. The halfspace
#' # `{theta_1 <= theta_2}` has one on its bounding hyperplane and one for the
#' # distance inward, the latter bounded below:
#' ch <- search_coords(halfspace_region(normal = c(1, -1), offset = 0))
#' ch$lower
#' ch$to_theta(c(0, sqrt(2)))
#' @export
search_coords <- new_generic("search_coords", "space", function(space) {
  S7::S7_dispatch()
})


#' Euclidean projection onto a parameter space
#'
#' The closest point of the space to `theta`. Idempotent up to tolerance, and
#' its output always satisfies [contains()].
#' @param space A [polyhedron_region].
#' @param theta Parameter vector.
#' @return A parameter vector in the space.
#' @examples
#' s <- simplex_region(vertices = diag(nrow = 3))
#' project(s, c(2, -1, 0))
#' @export
project <- new_generic(
  "project",
  "space",
  function(space, theta) S7::S7_dispatch()
)


#' A starting atom in a parameter space
#'
#' Defaults to projecting a reference point, e.g. the alternative's mean.
#' @keywords internal
#' @noRd
init_point <- new_generic(
  "init_point",
  "space",
  function(space, ref) S7::S7_dispatch()
)


# --- Predicates ---------------------------------------------------------------

#' Is a region empty?
#'
#' Decided by an exact rational LP feasibility check (`rcdd`). A [union_region]
#' is empty when all its `parts()` are.
#' @param space A [region].
#' @return `TRUE` or `FALSE`.
#' @examples
#' # The K = 3 plurality cell `{theta_1 <= theta_2}` is not empty:
#' is_empty(simplex_region(vertices = rbind(c(0.5, 0.5, 0), c(0, 1, 0), c(0, 0, 1))))
#'
#' # Nor is a single point, or the whole space:
#' is_empty(point_region(theta = c(0.5, 0.3, 0.2)))
#' is_empty(real_region(3L))
#' @export
is_empty <- new_generic(
  "is_empty",
  "space",
  function(space) S7::S7_dispatch()
)


#' Is a region bounded?
#'
#' Bounded means no rays and no lineality; a [union_region] is bounded when
#' all its `parts()` are.
#' @param space A [region].
#' @return `TRUE` or `FALSE`.
#' @examples
#' is_bounded(simplex_region(vertices = diag(nrow = 3)))
#' is_bounded(halfspace_region(normal = c(1, -1, 0)))
#' @export
is_bounded <- new_generic("is_bounded", "space", function(space) {
  S7::S7_dispatch()
})


#' What kind of polyhedron is a region?
#'
#' Read off the region itself, however it was built: the result of an
#' intersection that happens to be a simplex is one.
#' @param space A [region].
#' @return `TRUE` or `FALSE`, always `FALSE` for a [union_region] or the empty
#'   region; for `region_kind()`, a string.
#' @examples
#' is_simplex(simplex_region(vertices = diag(nrow = 3)))
#' is_simplex(h_region(a = rbind(diag(nrow = 2), -diag(nrow = 2)), b = c(1, 1, 0, 0)))
#' is_point(point_region(theta = c(0.5, 0.3, 0.2)))
#' is_halfspace(halfspace_region(normal = c(1, -1)))
#' is_whole_space(real_region(2L))
#' region_kind(h_region(a = rbind(diag(nrow = 2), -diag(nrow = 2)), b = c(1, 1, 0, 0)))
#' @name region_kinds
NULL

#' @describeIn region_kinds A single point. Every point is a simplex.
#' @export
is_point <- function(space) {
  S7_inherits(space, polyhedron_region) &&
    is_bounded(space) &&
    nrow(space@generators$v) == 1L
}

#' @describeIn region_kinds A bounded region with affinely independent
#'   vertices.
#' @export
is_simplex <- function(space) {
  S7_inherits(space, polyhedron_region) &&
    is_bounded(space) &&
    is.null(simplex_defect(space@hv))
}

#' @describeIn region_kinds No constraints at all: the whole of `R^d`.
#' @export
is_whole_space <- function(space) {
  S7_inherits(space, polyhedron_region) && nrow(space@facets$a) == 0L
}

#' @describeIn region_kinds One inequality and nothing else.
#' @export
is_halfspace <- function(space) {
  S7_inherits(space, polyhedron_region) &&
    nrow(space@facets$a) == 1L &&
    !space@facets$eq
}

#' @describeIn region_kinds The name of the most specific kind that holds,
#'   as a string such as `"simplex_region"`; a [union_region] or the empty
#'   region is named by its class. It is what messages and `print()` call the
#'   region.
#' @export
region_kind <- function(space) {
  if (!S7_inherits(space, polyhedron_region)) {
    return(attr(S7_class(space), "name"))
  }
  if (is_point(space)) {
    "point_region"
  } else if (is_simplex(space)) {
    "simplex_region"
  } else if (is_bounded(space)) {
    "polytope_region"
  } else if (is_whole_space(space)) {
    "real_region"
  } else if (is_halfspace(space)) {
    "halfspace_region"
  } else {
    "polyhedron_region"
  }
}
