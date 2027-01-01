# Internal numerics: log-space reductions and an -Inf-safe matrix product.
#
# Dimension convention, used throughout the package: every collection of points
# is a matrix with one point per row (outcomes and quadrature nodes `(M, K)`,
# atoms `(C, d)`, vertices and generators `(V, d)`, search coordinates
# `(N, n_par)`). A bare vector is one point, i.e. one row (`as_row_matrix()`).
#
#   M | #outcomes, or quadrature nodes
#   C | mixture components (#atoms), or parameter points in a batch
#   K | outcome dimension (for multinomial, #categories)
#   d | parameter dimension
#
# The exception is the log-density matrix `compile_loglik(family, x)(theta_mat)`,
# which is `(M, C)`: its columns are indexed by the rows of `theta_mat`.

# ---- Internal tolerances -----------------------------------------------------
# User-facing ones are arguments, or live in `ripr_control()`. Internal ones
# sit on three levels, each well clear of the next:
#
#   1e-12  rounding: noise in a sum of thousands of doubles (a few ulps each)
#   1e-9   equality: exact geometry and normalisation agree to better than
#          this; optimiser output (resolution about 1e-8) does not
#   1e-8   optimiser resolution: sqrt(.Machine$double.eps), `search_xtol`

# Rounding level.
# Relative rise in an objective that counts as no rise.
tol_rounding <- 1e-12
# Relative ridge on a singular quadratic term: invisible at every other level.
tol_ridge <- 1e-12
# Bounding: a vertex coordinate this far below zero is a rounded zero.
tol_simplex_neg <- 1e-12
# Absolute term of the line search, small so Brent's relative floor governs.
tol_line_search <- 1e-12

# Equality level.
# Bounding: a vertex's coordinates sum to one.
tol_simplex_sum <- 1e-9
# A generator or cell lies on a region.
tol_on_region <- 1e-9
# Weights sum to one.
tol_weight_sum <- 1e-9
# A concentration is an integer.
tol_integer <- 1e-9

# Off the ladder.
# A closed-form `log E_theta[X]` is a difference of log-partitions, wrong by
# about a rounding of their size: past this size, by more than 1e-6.
max_log_partition <- 1e-6 / .Machine$double.eps
# The largest log of a value a double can hold.
max_log_value <- log(.Machine$double.xmax)
# Sign test on one multiplier: a few ulps, far below `weight_sqp_tol`.
tol_multiplier <- 1e-15
# Generator weights dropped before the exact re-solve, which verifies the
# result, so this affects speed only.
tol_generator_weight <- 1e-7
# Armijo sufficient-decrease constant (N&W eq. 3.4), the textbook value.
armijo_c1 <- 1e-4

# Nodes per dimension of the default Gauss rules behind a vertex value.
vertex_gh_nodes <- 20L
vertex_gl_nodes <- 60L

# The d.c. bound's anchor search: stop when its duality gap is this share of
# the bound's slack over the best vertex, or after this many steps. Any anchor
# gives a valid bound, so these affect speed only.
dc_anchor_share <- 0.1
dc_anchor_steps <- 25L

# The bound on tails. A difference of two rates along a ray, or what is left of
# a cancelled Poisson coefficient, is rounding below `tol_ray_rise` (Gaussian
# slopes have their own, from `tilt_err()`). The first cut along each ray is at
# `tail_first_cut` times the reach of the atoms and vertices; a cell may
# have `tail_max_rays` rays, and an unbounded piece still infinite after
# `tail_max_cuts` cuts along rays is given up. The weights start from
# `tail_vertex_starts` vertices' `tail_fixed_point_steps` fixed-point
# steps, are floored at `tail_weight_floor` and polished for
# `tail_polish_steps` steps an atom.
tol_ray_rise <- 1e-12
tail_first_cut <- 1
tail_max_rays <- 6L
tail_max_cuts <- 30L
tail_vertex_starts <- 4L
tail_fixed_point_steps <- 25L
tail_weight_floor <- 1e-8
tail_polish_steps <- 40L


#' Replace NaN entries with zero
#'
#' `0 / 0` arises where a zero count meets a zero probability; that outcome has
#' probability zero, so its contribution is zero, not undefined.
#' @keywords internal
#' @noRd
nan_to_zero <- function(x) {
  if (!anyNA(x)) {
    return(x)
  }
  x[is.nan(x)] <- 0
  x
}


#' Offset column `j` of `mat` by `w[j]`
#'
#' On an `(M, C)` log-density matrix this adds a per-parameter constant; on a
#' point matrix it translates every point by `w`.
#' @keywords internal
#' @noRd
add_by_col <- function(mat, w) {
  stopifnot(
    "`w` must have one entry per column of `mat`" = length(w) == ncol(mat)
  )
  mat + rep(w, each = nrow(mat))
}


#' Divide column `j` of `mat` by `w[j]`
#' @keywords internal
#' @noRd
div_by_col <- function(mat, w) {
  stopifnot(
    "`w` must have one entry per column of `mat`" = length(w) == ncol(mat)
  )
  mat / rep(w, each = nrow(mat))
}


#' Log-sum-exp of each row of an `(M, C)` matrix; length `M`
#' @keywords internal
#' @noRd
row_logsumexp <- function(mat) {
  matrixStats::rowLogSumExps(as.matrix(mat))
}


#' Log-sum-exp of each column of an `(M, C)` matrix; length `C`
#' @keywords internal
#' @noRd
col_logsumexp <- function(mat) {
  matrixStats::colLogSumExps(as.matrix(mat))
}


#' `tcrossprod()` treating `0 * -Inf` as `0`
#'
#' `(M, K)` non-negative `a` by `(C, K)` `b` gives `(M, C)`. A zero weight on a
#' `-Inf` log-probability contributes zero; a positive weight still gives
#' `-Inf`. The second product that finds those entries is skipped when `b` has
#' no `-Inf`.
#' @keywords internal
#' @noRd
tcrossprod_0_ninf <- function(a, b) {
  a <- as_row_matrix(a)
  b <- as_row_matrix(b)
  neg_inf <- is.infinite(b) & b < 0
  if (!any(neg_inf)) {
    return(tcrossprod(a, b))
  }
  b_safe <- b
  b_safe[neg_inf] <- 0
  out <- tcrossprod(a, b_safe)
  out[tcrossprod(a != 0, neg_inf) > 0] <- -Inf
  out
}


#' Coerce a point, or points, to a one-point-per-row matrix
#' @keywords internal
#' @noRd
as_row_matrix <- function(x) {
  if (is.null(dim(x))) matrix(x, nrow = 1L) else as.matrix(x)
}
