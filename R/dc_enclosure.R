#' @include family.R random_variable.R enclosure.R
NULL

# The d.c. enclosure: the bound for exponential families over simplices in
# natural coordinates.

# --- Closed forms -------------------------------------------------------------

#' `log E_theta[X]` in closed form, as a function of rows of `theta`, or
#' `NULL` where the family has none for this `x`
#' @keywords internal
#' @noRd
closed_form_log_expectation <- new_generic(
  "closed_form_log_expectation",
  c("family", "x"),
  function(family, x) S7::S7_dispatch()
)

method(
  closed_form_log_expectation,
  list(parametric_family, random_variable)
) <- function(family, x) NULL


#' The atoms and weights of a finite mixture of members of `family`, else `NULL`
#' @keywords internal
#' @noRd
members_of <- function(dist, family) {
  if (
    S7_inherits(dist, mixture) &&
      S7_inherits(dist@mixing, finite_dist) &&
      identical(dist@family, family)
  ) {
    dist@mixing
  }
}


# A ratio of a finite mixture to one member: a sum of `log_ratio_expectation()`.
method(
  closed_form_log_expectation,
  list(exponential_family, likelihood_ratio)
) <- function(family, x) {
  top <- members_of(x@numerator, family)
  bottom <- members_of(x@denominator, family)
  if (is.null(top) || is.null(bottom) || nrow(bottom@atoms) != 1L) {
    return(NULL)
  }
  function(theta) {
    theta <- as_row_matrix(theta)
    terms <- vapply(
      seq_len(nrow(top@atoms)),
      function(i) {
        log(top@weights[[i]]) +
          log_ratio_expectation(
            family,
            theta,
            mu = top@atoms[i, ],
            nu = bottom@atoms[1L, ]
          )
      },
      numeric(nrow(theta))
    )
    matrixStats::rowLogSumExps(matrix(terms, nrow = nrow(theta)))
  }
}


# --- The enclosure ------------------------------------------------------------

#' The d.c. enclosure, for likelihood ratios under an exponential family
#'
#' For a nonnegative random variable `X`, `log E_theta[X]` is a difference of
#' two convex functions of the natural coordinates \eqn{\theta}{theta}:
#' \deqn{\log E_\theta[X] = A_X(\theta) - A(\theta),}{log E_theta[X] = A_X(theta) - A(theta),}
#' where \eqn{A}{A} is the family's log-partition function and
#' \eqn{A_X}{A_X} is the tilted one, the log-partition function of the family
#' with its base measure multiplied by `X`.
#'
#' Branch and bound for functions of this form (difference of convex, or
#' d.c.) over simplices replaces the convex part \eqn{A_X}{A_X} by the plane
#' through its values at the vertices, which lies above it, and the concave
#' part \eqn{-A}{-A} by its tangent plane at a point \eqn{\xi}{xi}, which
#' also lies above it (Horst and Tuy, 1996, Section X.2). The sum of the two
#' planes is largest at a vertex, so with vertices
#' \eqn{v_1, \dots, v_m}{v_1, ..., v_m},
#' \deqn{\sup_{\theta \in \mathrm{conv}(v_1, \dots, v_m)} \log E_\theta[X]
#'   \le \max_k \left\{ \log E_{v_k}[X] +
#'   \mathrm{KL}(P_\xi \,\|\, P_{v_k}) \right\}.}{sup over the simplex of log E_theta[X] <= max_k { log E_(v_k)[X] + KL(P_xi || P_(v_k)) }.}
#' The tangent plane bounds the concave part everywhere, whatever
#' \eqn{\xi}{xi}: the choice affects the tightness of the bound and never its
#' validity. The best \eqn{\xi}{xi} makes the largest term as small as
#' possible; it is sought by Frank--Wolfe steps on the weights
#' \eqn{\lambda}{lambda} of
#' \eqn{\xi = \sum_k \lambda_k v_k}{xi = sum_k lambda_k v_k}, whose duality
#' gap is the largest term less the \eqn{\lambda}{lambda}-weighted mean of
#' the terms.
#'
#' [bound_sup()] uses it for a [likelihood_ratio] under an
#' [exponential_family] in a natural chart (see [family_chart()]), over the
#' bounded cells of the null. The values at vertices come from
#' [expectation_at()].
#' @param family,log_value Filled in when [bound_sup()] prepares the method;
#'   leave unset.
#' @return A `dc_enclosure`, an [enclosure] reported as method `"dc"`.
#' @references
#'   \insertRef{HorstTuy1996}{ripr}
#' @examples
#' # Two gamma samples: the fitted ratio, bounded over the null it was fitted to.
#' fam <- product_family(gamma_family(3), gamma_family(3))
#' null <- null_model(
#'   fam,
#'   h_region(
#'     a = rbind(c(1, -1), -diag(nrow = 2), diag(nrow = 2)),
#'     b = c(0, -1.2, -1.2, 4, 4)
#'   )
#' )
#' x <- likelihood(fam(c(2, 1))) / likelihood(fam(c(1.4, 1.4)))
#' bound_sup(x, null, tol = 1e-4)
#' @export
dc_enclosure <- new_class(
  "dc_enclosure",
  parent = enclosure,
  properties = list(family = class_any, log_value = class_any),
  constructor = function(family = NULL, log_value = NULL) {
    new_object(
      S7_object(),
      label = "dc",
      family = family,
      log_value = log_value
    )
  }
)


method(prepare_enclosure, dc_enclosure) <- function(
  enclosure,
  x,
  family,
  control
) {
  dc_enclosure(
    family = family,
    log_value = vertex_evaluator(family, x, control$engine)
  )
}


#' `log E_theta[X]` at one point, for a vertex of a cell
#'
#' Returns a function of `theta` giving `list(value, why)`: `why` is empty
#' unless the value is infinite or could not be had, and then says which.
#' @keywords internal
#' @noRd
vertex_evaluator <- function(family, x, engine) {
  closed <- closed_form_log_expectation(family, x)
  log_scale <- has_log_form(x)
  function(theta) {
    at <- paste0("(", toString(signif(theta, 4L)), ")")
    if (!is.null(closed)) {
      # `A(eta + delta) - A(eta)` is wrong by about the rounding in `A(eta)`.
      size <- abs(family@log_partition(to_natural(family, theta)))
      if (is.finite(size) && size > max_log_partition) {
        return(list(
          value = NaN,
          why = paste0("the expectation at ", at, " is lost to rounding")
        ))
      }
      value <- closed(theta)
    } else if (isFALSE(ratio_integrable(family, x, theta))) {
      # A Gauss rule returns a finite number for an infinite integral.
      return(list(
        value = Inf,
        why = if (space_dim(family@natural_domain) == 1L) {
          paste0("the expectation at ", at, " is infinite")
        } else {
          paste0(
            "no denominator atom makes the ratio integrable at ",
            at,
            ", so its expectation may be infinite"
          )
        }
      ))
    } else {
      if (is.null(engine)) {
        stop_no_engine(family)
      }
      # TODO(brackets): a numerical integral taken as exact. With a bracket
      # on it, a bound takes its upper end and the attained value its lower.
      # For a ratio of mixtures, tilting by one denominator atom leaves an
      # integrand in (0, 1], so a region left out costs at most its mass
      # under the tilted member: for counts, the partial sum plus a `ppois()`
      # or `pnbinom()` tail.
      value <- expectation_terms(family, x, engine, theta)$value
      if (!log_scale) {
        value <- log(value)
      }
    }
    why <- if (is.nan(value)) {
      paste0("the expectation at ", at, " could not be computed")
    } else if (value == Inf) {
      paste0("the expectation at ", at, " is infinite")
    } else if (value > max_log_value) {
      value <- Inf
      paste0("the expectation at ", at, " is too large to represent")
    } else {
      ""
    }
    list(value = value, why = why)
  }
}


#' `KL(P_xi || P_v)` for each row `v` of `V`, in chart coordinates
#' @keywords internal
#' @noRd
kl_to_members <- function(family, xi, V) {
  a <- family@log_partition
  eta_xi <- to_natural(family, xi)
  eta_v <- to_natural(family, V)
  step <- eta_v - eta_xi[rep(1L, nrow(eta_v)), , drop = FALSE]
  # `0 * Inf`: a coordinate the anchor never produces.
  moved <- step * family@mean(eta_xi)[rep(1L, nrow(eta_v)), , drop = FALSE]
  moved[is.nan(moved)] <- 0
  a(eta_v) - a(eta_xi) - rowSums(moved)
}


#' The d.c. bound on `log E_theta[X]` over the simplex with vertex rows `V`
#'
#' Frank--Wolfe on the anchor's weights, keeping the best bound seen. Stops
#' when the anchor's duality gap is a small share of the bound's own slack
#' over the best vertex value.
#' @keywords internal
#' @noRd
dc_upper <- function(family, V, log_g) {
  m <- nrow(V)
  best_vertex <- max(log_g)
  if (m == 1L || !is.finite(best_vertex)) {
    return(best_vertex)
  }
  lambda <- rep(1 / m, m)
  bound <- Inf
  for (step in seq_len(dc_anchor_steps)) {
    terms <- log_g + kl_to_members(family, colSums(lambda * V), V)
    if (anyNA(terms)) {
      break
    }
    bound <- min(bound, max(terms))
    gap <- max(terms) - sum(lambda * terms)
    if (gap <= dc_anchor_share * (bound - best_vertex)) {
      break
    }
    toward <- which.max(terms)
    rate <- 2 / (step + 2)
    lambda <- (1 - rate) * lambda
    lambda[[toward]] <- lambda[[toward]] + rate
  }
  bound
}


#' A box of the d.c. enclosure: vertices, their log values, and whether the
#' method can go on
#' @keywords internal
#' @noRd
dc_box <- function(V, log_g, why) {
  box <- list(V = V, log_g = log_g)
  bad <- which(nzchar(why))
  if (length(bad)) {
    box$final <- why[[bad[[1L]]]]
  }
  box
}


method(enclosure_roots, dc_enclosure) <- function(enclosure, cell) {
  V <- cell@vertices
  at <- lapply(seq_len(nrow(V)), function(k) enclosure@log_value(V[k, ]))
  list(dc_box(
    V,
    vapply(at, function(v) v$value, numeric(1L)),
    vapply(at, function(v) v$why, character(1L))
  ))
}


method(enclosure_upper, dc_enclosure) <- function(enclosure, box) {
  if (!is.null(box$final)) {
    return(Inf)
  }
  exp(dc_upper(enclosure@family, box$V, box$log_g))
}


method(enclosure_best, dc_enclosure) <- function(enclosure, box) {
  finite <- which(is.finite(box$log_g) | box$log_g == -Inf)
  if (!length(finite)) {
    return(list(value = -Inf, theta = NULL))
  }
  k <- finite[[which.max(box$log_g[finite])]]
  list(value = exp(box$log_g[[k]]), theta = box$V[k, ])
}


# The midpoint is the one new vertex, shared by both halves.
method(enclosure_split, dc_enclosure) <- function(enclosure, box, edge) {
  mid <- colMeans(box$V[edge, , drop = FALSE])
  at <- enclosure@log_value(mid)
  lapply(edge, function(k) {
    V <- box$V
    log_g <- box$log_g
    V[k, ] <- mid
    log_g[[k]] <- at$value
    dc_box(V, log_g, replace(character(nrow(V)), k, at$why))
  })
}
