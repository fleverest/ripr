#' @include polyhedron_region.R region.R space.R
NULL

# --- Halfspace region --------------------------------------------------------

#' Halfspace given by a normal and an offset
#'
#' The unbounded case:
#'   \eqn{\{\theta : a^\top \theta \le b\}}{{theta : a'theta <= b}}
#' (H-representation). The plurality region
#' \eqn{\{\theta : \theta_1 \le \theta_j\}}{{theta : theta_1 <= theta_j}} is
#' `normal = e_1 - e_j`, `offset = 0`.
#'
#' Coordinates are `(z, c)`: `z` positions a point on the bounding hyperplane
#' in an orthonormal basis, and `c >= 0` is the distance inward.
#'
#' @param normal Normal vector `a`; must be non-zero.
#' @param offset Offset `b`.
#' @return A [polyhedron_region()] with one inequality.
#' @examples
#' # `{theta : theta_1 <= theta_2}`
#' halfspace_region(normal = c(1, -1), offset = 0)
#' @export
halfspace_region <- function(normal, offset = 0) {
  normal <- as.numeric(normal)
  if (all(normal == 0)) {
    stop("`normal` must be a non-zero vector.", call. = FALSE)
  }
  offset <- as.numeric(offset)
  d <- length(normal)
  nrm <- sqrt(sum(normal^2))
  unit <- normal / nrm
  anchor <- offset * normal / nrm^2
  # An orthonormal basis of the bounding hyperplane, one direction per row.
  basis <- if (d >= 2L) {
    t(qr.Q(qr(cbind(unit, diag(nrow = d))))[, 2:d, drop = FALSE])
  }
  polyhedron_region(
    .hv = hv_fill(
      h = list(a = matrix(normal, nrow = 1L), b = offset, eq = FALSE),
      # Given directly: a cddlib-derived V-rep in doubles can drift from
      # the H-rep by rounding.
      v = make_generators(
        vertices = matrix(anchor, nrow = 1L),
        rays = matrix(-unit, nrow = 1L),
        lines = basis
      )
    )
  )
}
