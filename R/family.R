#' @include space.R region.R polyhedron_region.R
NULL

#' Parametric families
#'
#' A `parametric_family` is the model \eqn{p_\theta(x)}{p_theta(x)}: a
#' parameter space \eqn{\Theta}{Theta} (a [polyhedron_region]), a sample [space],
#' and the map \eqn{\theta \mapsto p_\theta}{theta -> p_theta} between them.
#' It provides a log-likelihood compiler, score and sampler.
#'
#' Families are callable: `fam(theta)` is the [distribution]
#' \eqn{p_\theta}{p_theta}, and `fam(W)` for a [distribution] `W` over the
#' parameter space is the [mixture()] \eqn{P_W}{P_W}.
#'
#' This is effectively an abstract class. It has no [compile_loglik()] method,
#' so use a concrete family instead. To add a family, extend
#' [exponential_family] if it is one, and this class otherwise.
#'
#' @param sample_space The [space] that outcomes belong to.
#' @param parameter_space The [polyhedron_region] that parameter lives in. For
#'   instance, the standard simplex for Multinomial proportions, or all of R^d
#'   for a Gaussian location family.
#' @return A callable `parametric_family`.
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' S7::S7_inherits(fam, parametric_family)
#'
#' # The map theta -> p_theta, and its extension to mixing measures.
#' fam(c(0.5, 0.3, 0.2))
#' fam(finite_dist(
#'   atoms = rbind(c(0.6, 0.2, 0.2), c(0.2, 0.6, 0.2)),
#'   weights = c(0.5, 0.5)
#' ))
#'
#' # Properties and other generics are unaffected by being callable.
#' enumerate_space(fam@sample_space)
#' @export
parametric_family <- new_class(
  "parametric_family",
  parent = class_function,
  properties = list(
    sample_space = space,
    parameter_space = polyhedron_region
  ),
  constructor = function(sample_space, parameter_space) {
    new_object(
      at_theta,
      sample_space = sample_space,
      parameter_space = parameter_space
    )
  }
)


#' The map `theta -> p_theta`, shared by every family. Defined at namespace
#' level, not in a constructor, so a family does not serialise a copy of the
#' constructor's frame; `sys.function()` recovers the family being called.
#' @keywords internal
#' @noRd
at_theta <- function(at) {
  mixture(sys.function(), at)
}


#' @rdname parametric_family
#' @usage NULL
method(print, parametric_family) <- function(x, ...) {
  cat("<", class_name(x), ">\n", sep = "")
  cat("  parameters ", space_label(x@parameter_space), "\n", sep = "")
  cat("  outcomes   ", space_label(x@sample_space), "\n", sep = "")
  invisible(x)
}


#' @description `format()` gives the two spaces on one line, without the class
#'   banner `print()` adds.
#' @rdname parametric_family
#' @usage NULL
method(format, parametric_family) <- function(x, ...) {
  sprintf(
    "%s: %s -> %s",
    class_name(x),
    class_name(x@parameter_space),
    class_name(x@sample_space)
  )
}


#' Compile the log-likelihood function for a fixed set of outcomes
#'
#' The density method that a [parametric_family] implements. Compiling lets the
#' family precompute whatever depends on `x`. For the density at one parameter,
#' use `log_density(family(theta), x)`.
#' @param family A [parametric_family].
#' @param x `(M, K)` matrix of outcomes, where `M` is the number of outcomes and
#'   `K` the dimension of the sample space.
#' @return A function of `theta_mat`, a `(C, d)` matrix with one parameter
#'   vector per row, returning the `(M, C)` matrix of log densities at `x`:
#'   one row per outcome, one column per parameter.
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' x <- rbind(c(2L, 1L, 1L), c(4L, 0L, 0L))
#' ll <- compile_loglik(fam, x)
#' ll(rbind(c(0.5, 0.3, 0.2), c(0.25, 0.25, 0.5)))
#' @export
compile_loglik <- new_generic("compile_loglik", "family", function(family, x) {
  S7::S7_dispatch()
})

#' `(M, C)` log densities at `x` for each row of `theta_mat`. Recompiles on
#' every call; in a loop, call [compile_loglik()] once instead.
#' @keywords internal
#' @noRd
loglik_batch <- function(family, theta_mat, x) {
  compile_loglik(family, x)(theta_mat)
}


#' Score `d log P_theta(x) / d theta`
#'
#' Per-outcome contributions in the family's own parameter coordinates, with no
#' constraint projection applied.
#' @param family A [parametric_family].
#' @param theta Parameter vector.
#' @param x `(M, K)` matrix of outcomes.
#' @return `(M, d)` matrix.
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' score(fam, c(0.5, 0.3, 0.2), c(2L, 1L, 1L))
#' @export
score <- new_generic("score", "family", function(family, theta, x) {
  S7::S7_dispatch()
})


#' Compile the weighted density gradient at fixed outcomes
#'
#' Returns `function(theta_mat, log_m)` giving the `(C, d)` matrix whose row
#' `c` is \eqn{\sum_x e^{m(x)} \nabla_\theta p_{\theta_c}(x)}{sum_x exp(m(x))
#' grad p_theta_c(x)}, for `log_m` a length-`M` vector over the rows of `x`.
#'
#' The default goes through [score()], as \eqn{p_\theta s_\theta}{p_theta
#' s_theta}, skipping outcomes of zero density. That is exact wherever the
#' density is positive, but drops one-sided terms on a boundary where it
#' vanishes, so a family with such boundaries (the multinomial on a face of
#' the simplex) supplies its own method.
#' @param family A [parametric_family].
#' @param x `(M, K)` matrix of outcomes.
#' @return A function of `(theta_mat, log_m)`.
#' @keywords internal
#' @noRd
compile_density_grad <- new_generic(
  "compile_density_grad",
  "family",
  function(family, x) {
    S7::S7_dispatch()
  }
)

method(compile_density_grad, parametric_family) <- function(family, x) {
  density_grad_by_score(family, x)
}

density_grad_by_score <- function(family, x) {
  x <- as_row_matrix(x)
  ll <- compile_loglik(family, x)
  function(theta_mat, log_m) {
    theta_mat <- as_row_matrix(theta_mat)
    ld <- ll(theta_mat)
    rows <- lapply(seq_len(nrow(theta_mat)), function(i) {
      # Compute the density
      wt <- exp(log_m + ld[, i])
      keep <- wt > 0
      # Grad = density * score
      as.vector(crossprod(
        score(family, theta_mat[i, ], x[keep, , drop = FALSE]),
        wt[keep]
      ))
    })
    matrix(unlist(rows), nrow = nrow(theta_mat), byrow = TRUE)
  }
}


#' Draw one observation from `P_theta` per parameter
#'
#' One draw per row of `theta_mat`. Repeat rows for repeated draws. Usually
#' reached through `draw(fam(theta), n)`.
#' @param family A [parametric_family].
#' @param theta_mat `(M, d)` matrix with one parameter vector per row; a
#'   length-`d` vector is taken as a single row.
#' @return `(M, K)` numeric matrix, one observation per row, drawn from the
#'   parameter in the matching row of `theta_mat`.
#' @examples
#' set.seed(1)
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#'
#' # Five draws from one parameter: repeat it across five rows.
#' draw_at(fam, matrix(c(0.5, 0.3, 0.2), nrow = 5L, ncol = 3L, byrow = TRUE))
#'
#' # One draw from each of three different parameters.
#' draw_at(fam, rbind(c(0.5, 0.3, 0.2), c(0.2, 0.2, 0.6), c(0.9, 0.05, 0.05)))
#' @seealso [compile_loglik()], the density half of the same pair.
#' @export
draw_at <- new_generic(
  "draw_at",
  "family",
  function(family, theta_mat) {
    S7::S7_dispatch()
  }
)


# --- Exponential families -----------------------------------------------------

#' Exponential families
#'
#' A family with densities
#' \eqn{p_\eta(x) = h(x) \exp\{\langle \eta, T(x) \rangle - A(\eta)\}}{p_eta(x) = h(x) exp(<eta, T(x)> - A(eta))},
#' written in terms of the natural parameter \eqn{\eta}{eta}. From
#' \eqn{T}{T}, \eqn{h}{h}, \eqn{A}{A} and the mean map, the package derives
#' what fitting and bounding need: the log-likelihood, the score, and the null
#' expectation of a ratio of two members, which is closed form in the log
#' partition \eqn{A}{A}.
#'
#' When users do not wish to work in the natural parametrisation, e.g. using
#' probabilities for the multinomial rather than log-probabilities, we may hide
#' it behind a *chart*: coordinates \eqn{\theta}{theta} with a map to the
#' natural parameter. A family carries one working chart, and its
#' `parameter_space` is that chart's.
#'
#' The families provided are listed in [families]. A family may
#' override a generic formula with its own method,
#' where it has a faster one or one that is exact on the boundary of the
#' parameter space.
#'
#' @param name A label, such as `"multinomial"`.
#' @param params A named list of the family's constants.
#' @param sample_space The [space] that outcomes belong to.
#' @param statistic `function(x)`: `(M, K)` outcomes to the `(M, p)` sufficient
#'   statistic \eqn{T(x)}{T(x)}.
#' @param log_base `function(x)`: the log base measure \eqn{\log h(x)}{log h(x)},
#'   length `M`.
#' @param log_partition `function(eta)`: \eqn{A}{A} at each row of a `(C, p)`
#'   matrix of natural parameters.
#' @param mean `function(eta)`: the gradient of \eqn{A}{A}, the mean of
#'   \eqn{T}{T}, as a `(C, p)` matrix.
#' @param natural_domain The [polyhedron_region] on which \eqn{A}{A} is finite.
#' @param draw `function(eta)`: one outcome per row of `eta`.
#' @param charts A named list of charts, each from [family_chart()].
#' @param chart The name of a chart: the working chart of a new family (the
#'   first by default), or the one for `in_chart()` to switch to.
#' @return A callable `exponential_family`, which is a [parametric_family].
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' fam@name
#' fam@params
#' names(fam@charts)
#'
#' # The natural parameter of a point in the working chart, and back.
#' eta <- to_natural(fam, c(0.5, 0.3, 0.2))
#' fam@charts$probabilities$from_natural(eta)
#'
#' # A is the log-partition function; its gradient is the mean of T.
#' fam@log_partition(eta)
#' fam@mean(eta)
#'
#' # The same family with log-odds against the last category as coordinates.
#' in_chart(fam, "log_odds")
#' @export
exponential_family <- new_class(
  "exponential_family",
  parent = parametric_family,
  properties = list(
    name = class_character,
    params = class_list,
    statistic = class_function,
    log_base = class_function,
    log_partition = class_function,
    mean = class_function,
    natural_domain = polyhedron_region,
    draw = class_function,
    charts = class_list,
    chart = class_character
  ),
  constructor = function(
    name,
    params,
    sample_space,
    statistic,
    log_base,
    log_partition,
    mean,
    natural_domain,
    draw,
    charts,
    chart = names(charts)[[1L]]
  ) {
    if (!chart %in% names(charts)) {
      stop("`chart` must name one of `charts`.", call. = FALSE)
    }
    new_object(
      parametric_family(
        sample_space = sample_space,
        parameter_space = charts[[chart]]$space
      ),
      name = name,
      params = params,
      statistic = statistic,
      log_base = log_base,
      log_partition = log_partition,
      mean = mean,
      natural_domain = natural_domain,
      draw = draw,
      charts = charts,
      chart = chart
    )
  }
)


#' A chart of an exponential family
#'
#' Coordinates for a family's parameter, with their map onto the natural
#' parameter.
#' @param to_natural `function(theta)`: `(C, d)` chart coordinates to `(C, p)`
#'   natural parameters.
#' @param from_natural `function(eta)`: the inverse.
#' @param jacobian `function(theta)`: the `(p, d)` derivative of `to_natural`
#'   at one point.
#' @param space The [polyhedron_region] of valid coordinates.
#' @param natural Are the coordinates natural: is the log density, up to a
#'   term in `x` alone, a linear function of `theta` less a function of
#'   `theta`? [bound_sup()] bounds over polytopes in natural charts only.
#' @return A list of the five.
#' @examples
#' fam <- gaussian_location_family(d = 2L)
#' fam@charts$mean$jacobian(c(0, 0))
#' @export
family_chart <- function(
  to_natural,
  from_natural,
  jacobian,
  space,
  natural = FALSE
) {
  list(
    to_natural = to_natural,
    from_natural = from_natural,
    jacobian = jacobian,
    space = space,
    natural = natural
  )
}


#' The family's charts whose coordinates are natural, by name
#' @keywords internal
#' @noRd
natural_charts <- function(family) {
  names(Filter(function(chart) isTRUE(chart$natural), family@charts))
}


#' @describeIn exponential_family The same family in another of its charts.
#' @export
in_chart <- function(family, chart) {
  chart <- rlang::arg_match0(chart, names(family@charts))
  S7::props(family) <- list(
    chart = chart,
    parameter_space = family@charts[[chart]]$space
  )
  family
}


#' @describeIn exponential_family The natural parameter of each row of
#'   `theta`, given in the family's working chart.
#' @param family An `exponential_family`.
#' @param theta A point, or a matrix of one point per row, in the working
#'   chart.
#' @export
to_natural <- function(family, theta) {
  family@charts[[family@chart]]$to_natural(as_row_matrix(theta))
}


#' The generic log-likelihood, `<eta, T(x)> - A(eta) + log h(x)`
#'
#' The product treats `0 * -Inf` as `0`: a statistic of zero against a natural
#' parameter of minus infinity (a zero count of a category of probability
#' zero) contributes nothing.
#' @keywords internal
#' @noRd
expfam_loglik <- function(family, x) {
  x <- as_row_matrix(x)
  t_x <- family@statistic(x)
  log_h <- family@log_base(x)
  function(theta_mat) {
    eta <- to_natural(family, theta_mat)
    add_by_col(tcrossprod_0_ninf(t_x, eta), -family@log_partition(eta)) + log_h
  }
}

method(compile_loglik, exponential_family) <- function(family, x) {
  expfam_loglik(family, x)
}


#' The generic score in chart coordinates, `(T(x) - mean(eta)) J(theta)`
#' @keywords internal
#' @noRd
expfam_score <- function(family, theta, x) {
  eta <- to_natural(family, theta)
  centred <- add_by_col(
    family@statistic(as_row_matrix(x)),
    -as.numeric(family@mean(eta))
  )
  centred %*% family@charts[[family@chart]]$jacobian(as.numeric(theta))
}

method(score, exponential_family) <- function(family, theta, x) {
  expfam_score(family, theta, x)
}


method(draw_at, exponential_family) <- function(family, theta_mat) {
  family@draw(to_natural(family, theta_mat))
}


#' `log E_theta[p_mu / p_nu]` for members of one exponential family
#'
#' Closed form through the log-partition function alone:
#' `A(eta + mu - nu) - A(eta) - A(mu) + A(nu)`, with every parameter natural.
#' Infinite where `eta + mu - nu` leaves the natural domain.
#' @param family An [exponential_family].
#' @param theta,mu,nu Parameters in the working chart: `theta` one point per
#'   row, `mu` and `nu` one point each.
#' @return One value per row of `theta`.
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' log_ratio_expectation(
#'   fam,
#'   theta = c(0.5, 0.5, 0),
#'   mu = c(0.4, 0.35, 0.25),
#'   nu = c(1, 1, 1) / 3
#' )
#' @export
log_ratio_expectation <- function(family, theta, mu, nu) {
  a <- family@log_partition
  eta <- to_natural(family, theta)
  mu <- to_natural(family, mu)
  nu <- to_natural(family, nu)
  shift <- as.numeric(mu - nu)
  shifted <- add_by_col(eta, shift)
  # A category the null parameter never produces keeps its `-Inf`: the ratio
  # is only ever evaluated at outcomes that have it at zero.
  shifted[is.nan(shifted)] <- -Inf
  a(shifted) - a(eta) - a(mu) + a(nu)
}
