#' @include family.R distribution.R
NULL

#' Quadrature rule for expectations under the alternative
#'
#' Every quantity the optimiser needs (objective, oracle, EM responsibilities,
#' gap) is an expectation under Q; an engine is nodes `(M, K)` with log weights
#' `log_w` (summing to 1) approximating it. `log_q`, the alternative's log
#' density at the nodes, equals `log_w` only for the exact engine. Build with
#' `resolve_engine()`, which checks the weights.
#' @keywords internal
#' @noRd
quadrature <- new_class(
  "quadrature",
  properties = list(
    nodes = class_any,
    log_w = class_numeric,
    log_q = class_numeric,
    family = parametric_family,
    deterministic = class_logical
  ),
  validator = function(self) {
    if (!is.matrix(self@nodes)) {
      return("`nodes` must be a matrix with one outcome per row")
    }
    if (nrow(self@nodes) != length(self@log_w)) {
      return("`log_w` needs one weight per node")
    }
    if (nrow(self@nodes) != length(self@log_q)) {
      return("`log_q` needs one log_q per node")
    }
    NULL
  }
)


#' @noRd
#' @export
method(print, quadrature) <- function(x, ...) {
  cat("<", class_name(x), ">\n", sep = "")
  cat("  ", format(x@family), "\n", sep = "")
  cat(
    "  ",
    n_nodes(x),
    ngettext(n_nodes(x), " node", " nodes"),
    ", ",
    if (deterministic(x)) "deterministic" else "stochastic",
    "\n",
    sep = ""
  )
  invisible(x)
}


#' @noRd
#' @export
method(format, quadrature) <- function(x, ...) {
  sprintf(
    "%s: %d nodes over %s, %s",
    class_name(x),
    n_nodes(x),
    class_name(x@family),
    if (deterministic(x)) "deterministic" else "stochastic"
  )
}


#' Number of quadrature nodes
#' @keywords internal
#' @noRd
n_nodes <- function(engine) nrow(engine@nodes)


#' Is this rule free of sampling error?
#'
#' `FALSE` only for Monte Carlo. A deterministic rule may still be biased, but
#' no standard error describes that.
#' @keywords internal
#' @noRd
deterministic <- function(engine) isTRUE(engine@deterministic)


#' Compile the family's log-likelihood at the engine's nodes
#'
#' Returns a function of `theta_mat` giving the `(M, C)` log densities. Compile
#' once per step and reuse.
#' @keywords internal
#' @noRd
compile_engine <- function(engine) {
  compile_loglik(engine@family, engine@nodes)
}


#' The engine's `compile_density_grad()`, at its nodes
#' @keywords internal
#' @noRd
compile_engine_grad <- function(engine) {
  compile_density_grad(engine@family, engine@nodes)
}


#' `E_Q[v]` for length-`M` values `v` at the nodes, which may be negative
#' @keywords internal
#' @noRd
expect_q <- function(engine, v) {
  sum(exp(engine@log_w) * v)
}


#' `log E_Q[v]` from `log_v`, for `v >= 0`
#' @keywords internal
#' @noRd
log_expect_q <- function(engine, log_v) {
  matrixStats::logSumExp(log_v + engine@log_w)
}


# --- Specs --------------------------------------------------------------------

#' A recipe for a quadrature rule, resolved once the alternative is known
#'
#' Re-resolving draws a fresh sample, which bounding relies on. `resolve`
#' is a function of `(alternative, family)`.
#' @keywords internal
#' @noRd
engine_spec <- new_class(
  "engine_spec",
  properties = list(
    label = class_character,
    resolve = class_function,
    deterministic = S7::new_property(class_logical, default = TRUE),
    # Optional `function(alternative, family, log_x)`: the rule for one
    # integrand, where the nodes should depend on it.
    resolve_for = S7::new_property(NULL | class_function, default = NULL)
  ),
  validator = function(self) {
    if (length(self@label) != 1L || is.na(self@label)) {
      return("`label` must be a single string")
    }
    if (!identical(names(formals(self@resolve)), c("alternative", "family"))) {
      return("`resolve` must be a function of `(alternative, family)`")
    }
    NULL
  }
)


#' @noRd
#' @export
method(format, engine_spec) <- function(x, ...) x@label


#' @noRd
#' @export
method(print, engine_spec) <- function(x, ...) {
  cat("<", class_name(x), "> ", format(x), "\n", sep = "")
  invisible(x)
}


#' Exact enumeration over a finite sample space
#'
#' Nodes are the family's full sample space, weighted by the alternative's
#' probabilities, so expectations are exact. Needs an enumerable sample space.
#' Outcomes with zero probability are dropped.
#' @return An engine spec, to pass as the `engine` argument of [ripr_init()].
#' @examples
#' fam <- multinomial_family(n_trials = 3L, k = 2L)
#' null <- null_model(fam, simplex_region(vertices = rbind(c(0.5, 0.5), c(0, 1))))
#' ripr_init(fam(c(0.6, 0.4)), null, engine = exact_engine())
#' @export
exact_engine <- function() {
  resolve <- function(alternative, family) {
    nodes <- enumerate_space(family@sample_space)
    log_q <- log_density(alternative, nodes)
    live <- is.finite(log_q)
    quadrature(
      nodes = nodes[live, , drop = FALSE],
      log_w = log_q[live],
      log_q = log_q[live],
      family = family,
      deterministic = TRUE
    )
  }
  engine_spec(label = "exact_engine()", resolve = resolve)
}


#' Monte Carlo integration against draws from the alternative
#'
#' Nodes are `n` draws from the alternative with equal weights, fixed for the
#' fit (reproducible under `set.seed()`). Bounding re-resolves the spec to
#' get an independent sample.
#' @param n Number of draws.
#' @return An engine spec, to pass as the `engine` argument of [ripr_init()].
#' @examples
#' set.seed(1)
#' fam <- multinomial_family(n_trials = 3L, k = 2L)
#' null <- null_model(fam, simplex_region(vertices = rbind(c(0.5, 0.5), c(0, 1))))
#' ripr_init(fam(c(0.6, 0.4)), null, engine = mc_engine(200L))
#' @export
mc_engine <- function(n) {
  rlang::check_number_whole(n, min = 1)
  n <- as.integer(n)
  resolve <- function(alternative, family) {
    nodes <- draw(alternative, n)
    quadrature(
      nodes = nodes,
      log_w = rep(-log(n), n),
      log_q = log_density(alternative, nodes),
      family = family,
      deterministic = FALSE
    )
  }
  engine_spec(
    label = sprintf("mc_engine(%d)", n),
    resolve = resolve,
    deterministic = FALSE
  )
}


#' Resolve an engine spec against an alternative and a family
#'
#' Errors unless the weights sum to one (within `tol`): that identity gives
#' `sum_j w_j E_theta_j[Q / P] = 1` for any mixture, which keeps the duality gap
#' non-negative. Every spec must satisfy it.
#' @keywords internal
#' @noRd
resolve_engine <- function(
  spec,
  alternative,
  family,
  tol = tol_weight_sum
) {
  if (!S7_inherits(spec, engine_spec)) {
    stop(
      "`spec` must be an engine spec, e.g. `exact_engine()` or `mc_engine(n)`.",
      call. = FALSE
    )
  }
  engine <- spec@resolve(alternative, family)
  total <- sum(exp(engine@log_w))
  if (!is.finite(total) || abs(total - 1) > tol) {
    stop(
      "quadrature weights must sum to 1, but sum to ",
      format(total, digits = 8),
      ". Every expectation, and the duality gap with them, depends on this.",
      call. = FALSE
    )
  }
  engine
}


# --- Gauss-Hermite ------------------------------------------------------------

#' Gaussian components of the induced mixture, when it is a Gaussian mixture
#'
#' Used by [gh_engine()]. These describe \eqn{P_W}{P_W}, not \eqn{W}{W}
#' (e.g. covariance \eqn{\Sigma + V}{sigma + V} for a Gaussian prior on a
#' Gaussian mean). `NULL` for any mixture that is not a finite mixture of
#' Gaussians.
#'
#' @param mixing A [distribution] over the family's parameter space.
#' @param family A [parametric_family].
#' @return A list of components, each `list(mean = , cov = , weight = )` with
#'   the weights summing to one, or `NULL`.
#' @keywords internal
mixture_gaussian_components <- new_generic(
  "mixture_gaussian_components",
  c("mixing", "family"),
  function(mixing, family) S7::S7_dispatch()
)

method(
  mixture_gaussian_components,
  list(distribution, parametric_family)
) <- function(mixing, family) {
  NULL
}


#' Gauss-Hermite quadrature against a Gaussian alternative
#'
#' A deterministic rule for continuous families, applicable only when the
#' alternative is Gaussian or a finite mixture of Gaussians (as decided by
#' [mixture_gaussian_components()]). Each component gets an affine image of a
#' tensor-product Gauss-Hermite grid, weighted by the component's weight, so
#' the rule is exact for polynomials of degree up to `2 * n_nodes - 1` under
#' each component.
#'
#' The grid has `n_nodes^d` points per component, so it suits only a few
#' dimensions. Its error is bias, not variance: raise `n_nodes` and compare.
#'
#' @param n_nodes Univariate nodes per dimension.
#' @param max_nodes Refuse grids larger than this.
#' @return An engine spec, to pass as the `engine` argument of [ripr_init()].
#' @references
#'   \insertRef{GolubWelsch1969}{ripr}
#' @examples
#' fam <- gaussian_location_family(d = 2L)
#' null <- null_model(fam, halfspace_region(normal = c(1, -1)))
#' ripr_init(fam(c(1, 0)), null, engine = gh_engine(n_nodes = 10L))
#'
#' # A finite mixture alternative gets one grid per atom.
#' Q <- fam(finite_dist(atoms = rbind(c(1, 0), c(0, -1)), weights = c(0.7, 0.3)))
#' ripr_init(Q, null, engine = gh_engine(n_nodes = 10L))
#' @export
gh_engine <- function(n_nodes, max_nodes = 1e6) {
  n_nodes <- as.integer(n_nodes)
  if (length(n_nodes) != 1L || is.na(n_nodes) || n_nodes <= 0L) {
    stop("`n_nodes` must be a single positive integer.", call. = FALSE)
  }

  resolve <- function(alternative, family) {
    components <- if (S7_inherits(alternative, mixture)) {
      mixture_gaussian_components(alternative@mixing, alternative@family)
    }
    if (is.null(components)) {
      stop(
        "Gauss-Hermite quadrature needs a Gaussian alternative, or a finite ",
        "mixture of Gaussians. Use `mc_engine()` instead.",
        call. = FALSE
      )
    }
    d <- length(components[[1L]]$mean)
    total <- length(components) * n_nodes^d
    if (total > max_nodes) {
      stop(
        "a ",
        n_nodes,
        "-point grid in ",
        d,
        " dimensions over ",
        count_label(length(components), "component"),
        " needs ",
        total,
        " nodes, above `max_nodes` (",
        max_nodes,
        "). Lower `n_nodes` or use ",
        "`mc_engine()`.",
        call. = FALSE
      )
    }

    # A standard normal grid, one affine image of it per component, weighted
    # by the component.
    grid <- tensor_rule(rep(list(gauss_normal(n_nodes)), d))
    nodes <- do.call(
      rbind,
      lapply(components, function(comp) {
        add_by_col(grid$nodes %*% chol(comp$cov), comp$mean)
      })
    )
    log_w <- unlist(lapply(components, function(comp) {
      grid$log_w + log(comp$weight)
    }))
    live <- is.finite(log_w)
    nodes <- nodes[live, , drop = FALSE]
    quadrature(
      nodes = nodes,
      log_w = log_w[live],
      log_q = log_density(alternative, nodes),
      family = family,
      deterministic = TRUE
    )
  }
  engine_spec(label = sprintf("gh_engine(%d)", n_nodes), resolve = resolve)
}


# --- Truncated sums -----------------------------------------------------------

#' Summation over a countable sample space, cut off in the tail
#'
#' For families of unbounded counts, such as [poisson_family()] and
#' [negative_binomial_family()], and products with them. Nodes are the outcomes
#' with each unbounded count at most `m`, weighted by the alternative's
#' probabilities, with `m` doubled until the alternative's mass beyond the
#' nodes is at most `tail`. The least probable nodes are then dropped while
#' the omitted mass stays within `tail`.
#'
#' Expectations are sums over the kept nodes only, so they omit at most
#' `tail` of the alternative's mass.
#' @param tail The alternative's mass that may be left out, at most `1e-9`.
#' @param max_nodes Refuse sums larger than this.
#' @return An engine spec, to pass as the `engine` argument of [ripr_init()].
#' @examples
#' fam <- poisson_family(exposure = 10)
#' null <- null_model(fam, polytope_region(vertices = matrix(c(0, 1))))
#' ripr_init(fam(1.5), null, engine = truncated_engine())
#' @export
truncated_engine <- function(tail = 1e-12, max_nodes = 1e6) {
  if (
    !is.numeric(tail) ||
      length(tail) != 1L ||
      is.na(tail) ||
      tail <= 0 ||
      tail > tol_weight_sum
  ) {
    stop(
      "`tail` must be a single positive number, at most ",
      tol_weight_sum,
      ".",
      call. = FALSE
    )
  }
  # With `log_x`, the cut-off must also leave out a negligible share of
  # `E[X]`: `X` can grow in the tail faster than the mass there falls.
  resolve_for <- function(alternative, family, log_x = NULL) {
    space <- family@sample_space
    m <- 16
    previous <- -Inf
    repeat {
      nodes <- enumerate_upto(space, m)
      if (nrow(nodes) > max_nodes) {
        stop(
          "leaving out at most ",
          format(tail),
          " of the alternative",
          if (!is.null(log_x)) " and a negligible share of the expectation",
          " needs more than `max_nodes` (",
          max_nodes,
          ") outcomes. Raise `tail` or use `mc_engine()`.",
          call. = FALSE
        )
      }
      log_q <- log_density(alternative, nodes)
      # Summed smallest first, so the omitted mass is not lost to rounding.
      by_mass <- order(log_q)
      below <- cumsum(exp(log_q[by_mass]))
      omitted <- 1 - below[[length(below)]]
      settled <- TRUE
      if (!is.null(log_x)) {
        has_mass <- is.finite(log_q)
        total <- matrixStats::logSumExp(
          log_q[has_mass] + log_x(nodes[has_mass, , drop = FALSE])
        )
        # Doubling the cut-off no longer moves the sum, or the sum is
        # infinite, or it is zero.
        settled <- !is.finite(total) ||
          total - previous <= 2 * .Machine$double.eps
        previous <- total
      }
      if (is_finite_space(space) || (omitted <= tail / 2 && settled)) {
        break
      }
      m <- 2 * m
    }
    live <- if (is.null(log_x)) {
      by_mass[below > tail / 2 & is.finite(log_q[by_mass])]
    } else {
      which(is.finite(log_q))
    }
    live <- sort(live)
    quadrature(
      nodes = nodes[live, , drop = FALSE],
      log_w = log_q[live],
      log_q = log_q[live],
      family = family,
      deterministic = TRUE
    )
  }
  engine_spec(
    label = sprintf("truncated_engine(%s)", format(tail)),
    resolve = function(alternative, family) resolve_for(alternative, family),
    resolve_for = resolve_for
  )
}


# --- Gauss-Laguerre -----------------------------------------------------------

#' The shapes of a gamma family or a product of them, else `NULL`
#' @keywords internal
#' @noRd
gamma_shapes <- function(family) {
  if (!S7_inherits(family, exponential_family)) {
    return(NULL)
  }
  if (identical(family@name, "gamma")) {
    return(family@params$shape)
  }
  if (identical(family@name, "product")) {
    shapes <- lapply(family@params$factors, gamma_shapes)
    if (!any(vapply(shapes, is.null, logical(1)))) {
      return(unlist(shapes))
    }
  }
  NULL
}


#' Gauss-Laguerre quadrature against a gamma alternative
#'
#' A deterministic rule for [gamma_family()] and products of gamma families,
#' applicable when the alternative is a member or a finite mixture of members.
#' Under \eqn{X \sim \mathrm{Gamma}(a, r)}{X ~ Gamma(a, r)},
#' \deqn{E f(X) = \frac{1}{\Gamma(a)} \int_0^\infty t^{a-1} e^{-t} f(t / r)\,dt
#'   \approx \sum_{i=1}^n \frac{w_i}{\Gamma(a)} f(t_i / r),}{E f(X) = 1/Gamma(a) int_0^Inf t^(a-1) exp(-t) f(t / r) dt ~ sum_i w_i / Gamma(a) f(t_i / r),}
#' where \eqn{t_i}{t_i} and \eqn{w_i}{w_i} are the nodes and weights of the
#' `n`-point Gauss rule for the weight \eqn{t^{a-1} e^{-t}}{t^(a-1) exp(-t)}
#' on the half-line: the \eqn{t_i}{t_i} are the zeros of the generalised
#' Laguerre polynomial \eqn{L_n^{(a-1)}}{L_n^(a-1)}. The error is a multiple
#' of the derivative \eqn{f^{(2n)}}{f^(2n)} at some point, so the rule is
#' exact when \eqn{f}{f} is a polynomial of degree up to `2 * n_nodes - 1`.
#' For \eqn{a = 1}{a = 1} the formula, weights and error term are equation
#' 25.4.45 on page 890 of Abramowitz and Stegun (1964); for general
#' \eqn{a}{a} they are the unnumbered formula and equations (1) to (3) on
#' pages 245 and 246 of Concus et al. (1963), whose \eqn{\beta}{beta} is
#' \eqn{a - 1}{a - 1}.
#'
#' Each mixture component gets its own rule, weighted by the component, and a
#' product family gets the tensor product over its factors.
#'
#' The integrands of a fit are not polynomials: a likelihood ratio between
#' members grows or decays exponentially in `x`. The error is bias, not
#' variance: raise `n_nodes` and compare.
#'
#' The nodes and weights come from `statmod::gauss.quad.prob()`, which finds
#' them as the eigenvalues and eigenvectors of the Jacobi matrix of the
#' recurrence (Golub and Welsch, 1969).
#' @param n_nodes Univariate nodes per dimension.
#' @param max_nodes Refuse grids larger than this.
#' @return An engine spec, to pass as the `engine` argument of [ripr_init()].
#' @references
#'   \insertRef{AbramowitzStegun1964}{ripr}
#'
#'   \insertRef{ConcusEtAl1963}{ripr}
#'
#'   \insertRef{GolubWelsch1969}{ripr}
#' @examples
#' # Five exponential observations of rate 2, against the null `rate <= 1`.
#' fam <- gamma_family(shape = 5)
#' null <- null_model(fam, polytope_region(vertices = matrix(c(0, 1))))
#' ripr_init(fam(2), null, engine = gl_engine(n_nodes = 40L))
#' @export
gl_engine <- function(n_nodes, max_nodes = 1e6) {
  n_nodes <- as.integer(n_nodes)
  if (length(n_nodes) != 1L || is.na(n_nodes) || n_nodes <= 0L) {
    stop("`n_nodes` must be a single positive integer.", call. = FALSE)
  }

  resolve <- function(alternative, family) {
    shapes <- gamma_shapes(family)
    mixing <- if (S7_inherits(alternative, mixture)) alternative@mixing
    if (is.null(shapes) || !S7_inherits(mixing, finite_dist)) {
      stop(
        "Gauss-Laguerre quadrature needs a gamma family, or a product of ",
        "them, and an alternative that is a member or a finite mixture of ",
        "members. Use `mc_engine()` instead.",
        call. = FALSE
      )
    }
    rates <- -to_natural(family, mixing@atoms)
    total <- nrow(rates) * n_nodes^length(shapes)
    if (total > max_nodes) {
      stop(
        "a ",
        n_nodes,
        "-point grid in ",
        length(shapes),
        " dimensions over ",
        count_label(nrow(rates), "component"),
        " needs ",
        total,
        " nodes, above `max_nodes` (",
        max_nodes,
        "). Lower `n_nodes` or use `mc_engine()`.",
        call. = FALSE
      )
    }
    # One rule per component: the factors' rules for a unit rate, scaled.
    grid <- tensor_rule(lapply(shapes, function(a) {
      statmod::gauss.quad.prob(n_nodes, dist = "gamma", alpha = a, beta = 1)
    }))
    nodes <- do.call(
      rbind,
      lapply(seq_len(nrow(rates)), function(i) {
        sweep(grid$nodes, 2L, rates[i, ], `/`)
      })
    )
    log_w <- as.numeric(outer(grid$log_w, log(mixing@weights), `+`))
    live <- is.finite(log_w)
    nodes <- nodes[live, , drop = FALSE]
    quadrature(
      nodes = nodes,
      log_w = log_w[live],
      log_q = log_density(alternative, nodes),
      family = family,
      deterministic = TRUE
    )
  }
  engine_spec(label = sprintf("gl_engine(%d)", n_nodes), resolve = resolve)
}


# --- Defaults -----------------------------------------------------------------

#' Can the space be listed, at least up to a cut-off?
#' @keywords internal
#' @noRd
is_countable_space <- function(space) {
  is_finite_space(space) ||
    S7_inherits(space, integer_space) ||
    (S7_inherits(space, product_space) &&
      all(vapply(space@factors, is_countable_space, logical(1))))
}


#' The deterministic engine a family's expectations are taken with by default
#'
#' Exact where the sample space is finite, a truncated sum for unbounded
#' counts, Gauss-Laguerre for gamma families and Gauss-Hermite for the
#' Gaussian. `NULL` where there is no default, as for a product mixing these.
#' @keywords internal
#' @noRd
default_engine <- function(family) {
  space <- family@sample_space
  if (is_finite_space(space)) {
    exact_engine()
  } else if (is_countable_space(space)) {
    truncated_engine()
  } else if (!is.null(gamma_shapes(family))) {
    gl_engine(vertex_gl_nodes)
  } else if (S7_inherits(family, gaussian_location_family)) {
    gh_engine(vertex_gh_nodes)
  }
}
