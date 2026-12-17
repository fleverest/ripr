#' @include space.R family.R
NULL

#' Distributions over a space
#'
#' A `distribution` is a law over a [space]: the type the RIPr problem
#' consumes as the alternative \eqn{Q}{Q} and returns as
#' \eqn{\widehat{P}^*}{P_star_hat}. It implements [log_density()] and [draw()]
#' over the points in its `sample_space`.
#' @param sample_space The [space] this is a law over.
#' @examples
#' # `distribution` is abstract; mixture() subclasses it, e.g.
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' Q <- fam(c(0.5, 0.3, 0.2))
#' S7::S7_inherits(Q, distribution)
#' @export
distribution <- new_class(
  "distribution",
  abstract = TRUE,
  properties = list(sample_space = space)
)


#' Log density of a distribution
#'
#' The density or mass of a distribution at points of its sample space. See
#' [compile_loglik()] to vary \eqn{\theta}{theta} at fixed outcomes instead.
#' @param dist A [distribution].
#' @param x `(M, K)` matrix of outcomes, or a length-`K` vector for one outcome.
#' @return Length-`M` numeric vector.
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' log_density(fam(c(0.5, 0.3, 0.2)), c(2L, 1L, 1L))
#' @export
log_density <- new_generic("log_density", "dist", function(dist, x) {
  S7::S7_dispatch()
})


#' Draw outcomes from a distribution
#' @param dist A [distribution].
#' @param n Number of draws.
#' @return `(n, K)` numeric matrix.
#' @examples
#' set.seed(1)
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' draw(fam(c(0.5, 0.3, 0.2)), n = 3L)
#' @export
draw <- new_generic("draw", "dist", function(dist, n) {
  S7::S7_dispatch()
})


#' The family a distribution was induced from, if any
#'
#' Returns `NULL` for a distribution not induced from a family.
#' @param object A [distribution].
#' @param ... Ignored.
#' @return A [parametric_family], or `NULL`.
#' @name family.distribution
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' family(fam(c(0.5, 0.3, 0.2)))
NULL


method(family, distribution) <- function(object, ...) NULL


#' The distribution `P_W` induced by a mixing measure `W` and a family
#'
#' The law of `X` when \eqn{\theta \sim W}{theta ~ W} and
#' \eqn{X \sim P_\theta}{X ~ P_theta}. Both the alternative
#' \eqn{Q = P_{W_1}}{Q = P_W1} and the fitted
#' \eqn{\widehat{P}^* = P_{\widehat{W}_0}}{P_star_hat} are of this form.
#'
#' A bare parameter vector is taken as a point mass. Calling the family,
#' `fam(theta)` or `fam(W)`, is the usual shorthand.
#'
#' @param family The [parametric_family] the mixing measure is pushed through.
#' @param mixing A [distribution] over its parameter space, or a parameter
#'   vector for a point mass.
#' @return A `mixture`.
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' mixture(fam, c(0.5, 0.3, 0.2))
#' mixture(fam, finite_dist(
#'   atoms = rbind(c(0.6, 0.2, 0.2), c(0.2, 0.6, 0.2)),
#'   weights = c(0.5, 0.5)
#' ))
#' @export
mixture <- new_class(
  "mixture",
  parent = distribution,
  properties = list(family = parametric_family, mixing = distribution),
  validator = function(self) {
    mixes_over_problem(self@mixing, self@family@parameter_space)
  },
  constructor = function(family, mixing) {
    if (!S7_inherits(mixing, distribution)) {
      mixing <- dirac(theta = as.numeric(mixing))
    }
    new_object(
      S7_object(),
      sample_space = family@sample_space,
      family = family,
      mixing = mixing
    )
  }
)


#' A parameter vector as a printable tuple, e.g. "(0.5, 0.3, 0.2)"
#' @keywords internal
#' @noRd
theta_label <- function(theta) {
  paste0("(", toString(signif(theta, 3L)), ")")
}


#' @description `print()` and `format()` summarise a distribution on one line.
#' @rdname distribution
#' @usage NULL
method(print, distribution) <- function(x, ...) {
  cat(format(x), "\n", sep = "")
  invisible(x)
}


#' @rdname distribution
#' @usage NULL
method(format, distribution) <- function(x, ...) {
  sprintf(
    "%s over %s",
    class_name(x),
    space_label(x@sample_space)
  )
}


#' Check that a distribution is supported inside a space
#' @param dist A [distribution] over a parameter space.
#' @param space The [space] it must be supported in.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
supported_in <- new_generic("supported_in", "dist", function(dist, space) {
  S7::S7_dispatch()
})


#' @description The declared space must lie inside the target, decided exactly.
#' @rdname supported_in
#' @usage NULL
method(supported_in, distribution) <- function(dist, space) {
  tryCatch(region_subset(dist@sample_space, space), error = function(e) FALSE)
}


#' [mixture()]'s validator: a message, or `NULL` when the pairing is sound.
#' @keywords internal
#' @noRd
mixes_over_problem <- function(mixing, parameter_space) {
  if (isTRUE(supported_in(mixing, parameter_space))) {
    return(NULL)
  }
  # Only to make the error message precise.
  mixing_dim <- tryCatch(
    space_dim(mixing@sample_space),
    error = function(e) NA_integer_
  )
  if (!is.na(mixing_dim) && mixing_dim != space_dim(parameter_space)) {
    return(paste0(
      "`mixing` is over ",
      mixing_dim,
      " dimensions but the family's parameters have ",
      space_dim(parameter_space),
      "."
    ))
  }
  if (inside_up_to_rounding(mixing@sample_space, parameter_space)) {
    return(paste0(
      "`mixing` lies in the family's parameter space only up to rounding: ",
      "its region has coordinates given as doubles, such as `1/3`, that are ",
      "not exactly the fractions meant, and the support check is exact. Give ",
      "them exactly, e.g. `simplex_region(vertices = rationalise(v))`, or ",
      "build the region by set algebra on exact regions."
    ))
  }
  paste0(
    "`mixing` puts mass outside the family's parameter space, where the ",
    "family is not defined. A mixture over it would not be a distribution."
  )
}


#' Is every generator of `region` within `tol` of `space`?
#' @keywords internal
#' @noRd
inside_up_to_rounding <- function(region, space, tol = tol_on_region) {
  tryCatch(
    all(vapply(
      parts(region),
      function(p) {
        g <- p@generators
        nrow(g$r) == 0L &&
          nrow(g$l) == 0L &&
          all(apply(g$v, 1L, \(theta) contains(space, theta, tol = tol)))
      },
      logical(1)
    )),
    error = function(e) FALSE
  )
}


method(family, mixture) <- function(object, ...) object@family


method(log_density, mixture) <- function(dist, x) {
  mixture_log_density(dist@mixing, dist@family, x)
}


method(draw, mixture) <- function(dist, n) {
  mixture_draw(dist@mixing, dist@family, n)
}


#' @rdname mixture
#' @usage NULL
method(print, mixture) <- function(x, ...) {
  cat("<mixture>", format(x), "\n")
  invisible(x)
}


#' @description `format()` names the family and how it was mixed, distinguishing
#'   a point mass from a genuine mixture.
#' @rdname mixture
#' @usage NULL
method(format, mixture) <- function(x, ...) {
  name <- class_name(x@family)
  n <- n_atoms(x@mixing)
  detail <- if (identical(n, 1L)) {
    paste0("at theta = ", theta_label(atoms(x@mixing)[1L, ]))
  } else if (is.na(n)) {
    paste0("mixed over ", class_name(x@mixing))
  } else {
    paste0("mixed over ", n, " atoms")
  }
  paste(name, detail)
}


# --- Induced-mixture formulas: double dispatch on (mixing, family) -----------

#' Induced log density `log int dP_theta(x) dW(theta)`
#' @param mixing A [distribution] over the parameter space.
#' @param family A [parametric_family].
#' @param x `(M, K)` matrix of outcomes.
#' @return Length-`M` numeric vector.
#' @keywords internal
mixture_log_density <- new_generic(
  "mixture_log_density",
  c("mixing", "family"),
  function(mixing, family, x) S7::S7_dispatch()
)


#' Draw from the induced mixture
#' @param mixing A [distribution] over the parameter space.
#' @param family A [parametric_family].
#' @param n Number of draws.
#' @return `(n, K)` numeric matrix.
#' @keywords internal
mixture_draw <- new_generic(
  "mixture_draw",
  c("mixing", "family"),
  function(mixing, family, n) S7::S7_dispatch()
)


#' @description Draws parameters from the mixing measure, then one outcome
#'   from the family at each.
#' @rdname mixture_draw
#' @usage NULL
method(mixture_draw, list(distribution, parametric_family)) <- function(
  mixing,
  family,
  n
) {
  draw_at(family, draw(mixing, n))
}
