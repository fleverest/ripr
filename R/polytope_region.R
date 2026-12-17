#' @include polyhedron_region.R
NULL

# --- Polytope region ----------------------------------------------------------

#' Convex hull of a set of vertices
#'
#' A bounded polytope given by its vertices, parametrised by convex
#' combinations of them; e.g. the plurality region
#' \eqn{\{\theta : \theta_1 \le \theta_j\}}{{theta : theta_1 <= theta_j}}
#' in the standard simplex. Use [simplex_region()] when the vertices are
#' affinely independent. [cells()] triangulates a polytope into simplices,
#' which is what [bound_sup()] works on.
#' @param vertices `(V, d)` matrix, one vertex per row: numeric, read as the
#'   doubles given, or character, read as exact rationals such as `"1/3"` (see
#'   [rationalise()]).
#' @return A bounded [polyhedron_region()].
#' @examples
#' # A square in R^2
#' polytope_region(vertices = rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1)))
#' @export
polytope_region <- function(vertices) {
  if (!is.matrix(vertices) || nrow(vertices) == 0L) {
    stop(
      "`vertices` must be a matrix with one vertex per row.",
      call. = FALSE
    )
  }
  if (is.character(vertices)) {
    vertices <- as_qmatrix(vertices)
  } else if (!all(is.finite(vertices))) {
    stop("`vertices` must all be finite.", call. = FALSE)
  }
  polyhedron_region(vertices = vertices)
}
