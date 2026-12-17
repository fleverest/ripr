#' @include polytope_region.R space.R
NULL

# --- Simplex region ----------------------------------------------------------

#' A simplex: an affinely independent vertex set
#'
#' A [polytope_region()] whose vertices are affinely independent, so the hull
#' is a simplex of dimension `nrow(vertices) - 1`.
#'
#' The Bernstein enclosure in [bound_sup()] needs every vertex inside the
#' standard simplex (the tetrahedron below fails this), but [null_model()]
#' clips a multinomial null to the simplex first, so such a part is bounded as
#' its intersection with the simplex.
#'
#' @inheritParams polytope_region
#' @return A [polyhedron_region()] for which [is_simplex()] holds.
#' @examples
#' # The 2-simplex in R^3, e.g. the entire multinomial parameter space:
#' simplex_region(vertices = diag(nrow = 3))
#'
#' # The plurality region `{theta : theta_1 <= theta_2}` within it:
#' simplex_region(vertices = rbind(c(0.5, 0.5, 0), c(0, 1, 0), c(0, 0, 1)))
#'
#' # A tetrahedron in R^3, e.g. a piece of a triangulated Gaussian null:
#' simplex_region(
#'   vertices = rbind(c(0, 0, 0), c(1, 0, 0), c(0, 1, 0), c(0, 0, 1))
#' )
#' @export
simplex_region <- function(vertices) {
  region <- polytope_region(vertices)
  defect <- simplex_defect(region@hv)
  if (!is.null(defect)) {
    stop("not a simplex: ", defect, ".", call. = FALSE)
  }
  region
}


#' Why a vertex set is not a simplex, or `NULL` if it is
#'
#' Exact: `scdd()` gives the affine hull as equality rows, so hull dimension is
#' `d - sum(eq)`. Behind [is_simplex()].
#' @keywords internal
#' @noRd
simplex_defect <- function(hv) {
  n_v <- nrow(hv@v$v)
  d <- ncol(hv@v$v)
  if (n_v > d + 1L) {
    return(paste0(
      "at most ",
      d + 1L,
      " points can be affinely independent in ",
      d,
      " dimensions; got ",
      n_v,
      ". A hull of more vertices is a `polytope_region`"
    ))
  }
  hull_dim <- d - sum(hv@h$eq)
  if (n_v > 1L && hull_dim != n_v - 1L) {
    return(paste0(
      "the vertices are affinely dependent: the ",
      n_v,
      " vertices span a hull of dimension ",
      hull_dim,
      " rather than ",
      n_v - 1L
    ))
  }
  NULL
}
