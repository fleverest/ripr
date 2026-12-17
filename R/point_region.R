#' @include polyhedron_region.R region.R space.R
NULL

# --- Point region --------------------------------------------------------

#' A single parameter point
#'
#' The degenerate convex set \eqn{\{\theta\}}{{theta}}, e.g. the null for
#' which a likelihood ratio \eqn{Q / P_\theta}{Q / P_theta} is an e-variable.
#' It is the 0-simplex; [bound_sup()] handles it by direct evaluation.
#'
#' @param theta The parameter vector.
#' @return A [polyhedron_region()] for which [is_point()] holds.
#' @examples
#' point_region(theta = c(0.5, 0.3, 0.2))
#' @export
point_region <- function(theta) {
  theta <- as.numeric(theta)
  if (length(theta) == 0L || !all(is.finite(theta))) {
    stop("`theta` must be a finite numeric vector.", call. = FALSE)
  }
  d <- length(theta)
  polyhedron_region(
    .hv = hv_fill(
      h = list(a = diag(nrow = d), b = theta, eq = rep(TRUE, d)),
      v = make_generators(matrix(theta, nrow = 1L), NULL, NULL)
    )
  )
}
