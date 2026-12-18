#' @include random_variable.R null.R
NULL

# Bounds on the expectation of a random variable under a null. `estimate_sup()`
# searches for the supremum via local gradient ascent (yielding a lower bound),
# while `bound_sup()` encloses the supremum over regions, by branch and bound
# over each cell with whichever `enclosure` `bounding_method()` picks for it
# (see `enclosure.R` and `bounding_methods.R`).

#' The value(s) that `bound_sup()`'s `incumbent_at` seeds the search with
#' @keywords internal
#' @noRd
seed_incumbents <- function(x, null, at, engine) {
  regions <- parts(null@region)
  at <- seed_matrix(at, null)
  if (is.null(at)) {
    return(rep(-Inf, length(regions)))
  }
  points <- lapply(seq_len(nrow(at)), function(i) at[i, ])
  inside <- vapply(
    points,
    function(theta) vapply(regions, contains, logical(1L), theta = theta),
    logical(length(regions))
  )
  inside <- matrix(inside, nrow = length(regions))
  outside <- which(colSums(inside) == 0L)
  if (length(outside)) {
    stop(
      "`incumbent_at` must lie in the null, but row ",
      paste(outside, collapse = ", "),
      " lies in no part of it.",
      call. = FALSE
    )
  }
  values <- expectation_at(null@family, x, at, engine = engine)
  if (any(!is.finite(values))) {
    stop(
      "`incumbent_at` row ",
      paste(which(!is.finite(values)), collapse = ", "),
      " gives a non-finite expectation, so it cannot seed the search.",
      call. = FALSE
    )
  }
  vapply(
    seq_along(regions),
    function(p) max(values[inside[p, ]], -Inf),
    numeric(1L)
  )
}


#' `incumbent_at` as a matrix with one point per row, or `NULL`
#' @keywords internal
#' @noRd
seed_matrix <- function(at, null) {
  if (is.null(at)) {
    return(NULL)
  }
  if (is.numeric(at) && is.null(dim(at))) {
    at <- matrix(at, nrow = 1L)
  }
  d <- space_dim(null@region)
  if (!is.matrix(at) || !is.numeric(at) || ncol(at) != d || anyNA(at)) {
    stop(
      "`incumbent_at` must be a parameter vector of length ",
      d,
      ", or a matrix of them with one per row.",
      call. = FALSE
    )
  }
  at
}


#' `E_theta[X]` and its gradient as an [objective()], under the rule `spec`
#' resolves to at `P_theta`; on log scale when `x` has a log form.
#' @keywords internal
#' @noRd
expectation_objective <- function(family, x, spec) {
  terms <- memoise_last(function(theta) {
    expectation_terms(family, x, spec, theta)
  })

  objective(
    value = function(theta) terms(theta)$value,
    grad = function(theta) {
      at <- terms(theta)
      as.vector(crossprod(score(family, theta, at$nodes), at$weight))
    }
  )
}


#' `E_theta[X]` under the rule `spec` resolves to at `P_theta`: its value (a
#' log when `x` has a log form), and each node with its share of it
#' @keywords internal
#' @noRd
expectation_terms <- function(family, x, spec, theta) {
  engine <- if (!S7_inherits(spec, engine_spec) || is.null(spec@resolve_for)) {
    resolve_engine(spec, family(theta), family)
  } else {
    log_x <- if (has_log_form(x)) x@log_f else function(at) log(abs(x(at)))
    spec@resolve_for(family(theta), family, log_x)
  }
  nodes <- engine@nodes
  if (has_log_form(x)) {
    log_terms <- engine@log_w + x@log_f(nodes)
    value <- matrixStats::logSumExp(log_terms)
    weight <- if (is.finite(value)) {
      exp(log_terms - value)
    } else {
      numeric(length(log_terms))
    }
  } else {
    weight <- exp(engine@log_w) * x(nodes)
    value <- sum(weight)
  }
  list(value = value, weight = weight, nodes = nodes)
}


#' "No default engine" as a stop, for a family that needs one named
#' @keywords internal
#' @noRd
stop_no_engine <- function(family) {
  stop(
    "no deterministic way to integrate over a `",
    class_name(family@sample_space),
    "` is the default for a `",
    class_name(family),
    "`. Pass one as `engine`.",
    call. = FALSE
  )
}


#' The expectation of a random variable at given parameters
#'
#' \eqn{E_\theta[X]}{E_theta[X]} for each row of `theta`, integrating `x`
#' against the family member at \eqn{\theta}{theta}. [bound_sup()] takes its
#' values at points from here.
#'
#' A ratio of a finite mixture of members to a single member is a formula in
#' the log-partition function, which each family supplies in closed form, so
#' it is computed without numerical integration. Otherwise, with
#' `engine = NULL` the family's default is used: [exact_engine()] where
#' the sample space is finite, [truncated_engine()] for unbounded counts,
#' [gl_engine()] for gamma families and [gh_engine()] for the Gaussian. Only
#' the first is exact. The others are numerical integrals with no error bound
#' attached, and [bound_sup()] treats them as exact.
#' @param family A [parametric_family].
#' @param x A [random_variable] on the family's sample space.
#' @param theta A parameter vector, or a matrix of them, one per row.
#' @param engine An engine spec, or `NULL` for the family's default.
#' @return A numeric vector, one value per row of `theta`.
#' @seealso [bound_sup()], [estimate_sup()]
#' @examples
#' fam <- poisson_family(exposure = 10)
#' x <- likelihood(fam(1.5)) / likelihood(fam(1))
#' theta <- matrix(c(0.8, 1))
#' expectation_at(fam, x, theta)
#' # In closed form, for a ratio of two members.
#' exp(log_ratio_expectation(fam, theta, mu = 1.5, nu = 1))
#' @export
expectation_at <- function(family, x, theta, engine = NULL) {
  if (!S7_inherits(x, random_variable)) {
    stop("`x` must be a `random_variable`.", call. = FALSE)
  }
  if (is.null(dim(theta))) {
    theta <- matrix(theta, ncol = space_dim(family@parameter_space))
  }
  closed <- closed_form_log_expectation(family, x)
  if (!is.null(closed)) {
    return(as.numeric(exp(closed(theta))))
  }
  if (is.null(engine)) {
    engine <- default_engine(family)
    if (is.null(engine)) {
      stop_no_engine(family)
    }
  }
  log_scale <- has_log_form(x)
  vapply(
    seq_len(nrow(theta)),
    function(i) {
      value <- expectation_terms(family, x, engine, theta[i, ])$value
      if (log_scale) exp(value) else value
    },
    numeric(1L)
  )
}


# --- Result objects -----------------------------------------------------------

#' A rigorous upper bound on the largest null expectation
#'
#' The result of [bound_sup()]: a rigorous bound
#' \eqn{\sup_{\theta \in \Theta_0} E_\theta[X] \le}{sup_theta E_theta[X] <=}
#' `sup_ub`, with the random variable, the null and how the bound was reached.
#' Passed to [e_variable()], this bound can be used to yield an e-variable
#' for `null`. `sup_lb` is the largest value attained, so (`sup_lb`, `sup_ub`)
#' encloses the supremum.
#'
#' Per-part properties have one entry per declared part of the null's region,
#' reduced over that part's cells.
#'
#' @param sup_ub The rigorous upper bound on the supremum.
#' @param sup_lb The largest expected value found anywhere on the null, a lower
#'   bound on the same supremum.
#' @param random_variable The [random_variable] the bound is for.
#' @param null The [null_model] the bound holds over.
#' @param method Names of the bounding methods that produced it, one per
#'   distinct cell geometry.
#' @param bounds,incumbents Per-part upper bounds and attained values.
#' @param iterations Per-part iterations spent, in total over each part's cells.
#' @param status Per-part, how the search ended:
#'   * `"converged"`: no cell is left that could raise `sup_ub` by more than
#'     `tol`.
#'   * `"budget"`: a cell stopped at `max_splits` with its gap still open. The
#'     bound is valid, but likely loose.
#'   * `"stalled"`: the method could not refine a cell further. The bound is
#'     valid, possibly infinite.
#'   * `"diverges"`: the expectation is unbounded over the part.
#' @param notes Per-part, the method's reason for `"stalled"` or
#'   `"diverges"`; empty otherwise.
#' @return A `ripr_bound`.
#' @seealso [bound_sup()], [e_variable()], and [ripr_estimate] for what the
#'   searched lower bound [estimate_sup()] returns.
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' null <- null_model(
#'   fam,
#'   simplex_region(vertices = rbind(c(0.5, 0.5, 0), c(0, 1, 0), c(0, 0, 1)))
#' )
#' bound <- bound_sup(likelihood(fam(c(0.4, 0.35, 0.25))), null)
#' bound
#' bound@sup_ub
#' bound@bounds
#' @export
ripr_bound <- new_class(
  "ripr_bound",
  properties = list(
    sup_ub = class_numeric,
    sup_lb = class_numeric,
    random_variable = random_variable,
    null = null_model,
    method = class_character,
    bounds = class_numeric,
    incumbents = class_numeric,
    iterations = class_integer,
    status = class_character,
    notes = class_character
  ),
  validator = function(self) {
    if (length(self@sup_ub) != 1L || length(self@sup_lb) != 1L) {
      return("`sup_ub` and `sup_lb` must each be a single number")
    }
    n <- length(self@bounds)
    per_part <- list(
      self@incumbents,
      self@iterations,
      self@status,
      self@notes
    )
    if (any(lengths(per_part) != n)) {
      return("the per-part properties must all have one entry per part")
    }
    NULL
  }
)


#' @description `print()` gives both bounds, the per-part account for up to
#'   eight parts, and what [e_variable()] will make of the bound.
#' @rdname ripr_bound
#' @usage NULL
#' @export
method(print, ripr_bound) <- function(x, ...) {
  cat("<", class_name(x), ">\n", sep = "")
  cat("  X = ", format(x@random_variable), "\n", sep = "")
  cat("  under ", format(x@null), "\n", sep = "")
  cat(
    "  sup E[X] <= ",
    format(x@sup_ub, digits = 7L),
    "  (bounded via ",
    paste(x@method, collapse = " and "),
    ")\n",
    sep = ""
  )
  cat(
    "  sup E[X] >= ",
    format(x@sup_lb, digits = 7L),
    "  (interval width: ",
    format(x@sup_ub - x@sup_lb, digits = 3L),
    ")\n",
    sep = ""
  )
  n <- length(x@bounds)
  if (n > 1L && n <= 8L) {
    table <- data.frame(
      bound = signif(x@bounds, 7L),
      attained = signif(x@incumbents, 7L),
      iterations = x@iterations,
      status = x@status,
      row.names = paste0("  part ", seq_len(n))
    )
    print(table)
  }
  budget <- x@status == "budget"
  if (any(budget)) {
    cat(
      "  node budget reached in ",
      ngettext(sum(budget), "part ", "parts "),
      toString(which(budget)),
      ": the bound holds but is likely loose\n",
      sep = ""
    )
  }
  for (p in which(nzchar(x@notes))) {
    cat("  part ", p, " ", x@status[[p]], ": ", x@notes[[p]], "\n", sep = "")
  }
  cat("  e_variable(): ", e_variable_label(x), "\n", sep = "")
  invisible(x)
}


#' @description `format()` gives the rigorous bound on one line.
#' @rdname ripr_bound
#' @usage NULL
#' @export
method(format, ripr_bound) <- function(x, ...) {
  sprintf(
    "%s: sup E[%s] <= %s over %s",
    class_name(x),
    format(x@random_variable),
    format(x@sup_ub, digits = 7L),
    parts_label(length(x@bounds))
  )
}


#' What `e_variable()` makes of a bound, in words
#' @keywords internal
#' @noRd
e_variable_label <- function(bound) {
  if (!is.finite(bound@sup_ub)) {
    return("none, the bound is not finite")
  }
  if (bound@sup_ub <= 1) {
    "X unchanged, already an e-variable"
  } else {
    paste0("X / ", format(bound@sup_ub, digits = 7L))
  }
}


#' A searched lower bound on the largest null expectation
#'
#' An estimate of the supremum, returned by [estimate_sup()]. It is the largest
#' expected value found through a multi-start gradient-ascent over the null, and
#' the location that the local optimum was found. It yields a **lower** bound,
#' so `sup_lb > 1` shows `X` is *not* an e-variable, but nothing here can prove
#' that it is one; use [bound_sup()] for that.
#'
#' @param sup_lb The largest expectation found.
#' @param log_sup_lb Its logarithm, computed directly when the random variable
#'   has a log form, so that it remains finite where `sup_lb` underflows.
#' @param theta The parameter attaining it.
#' @param part The part of the null's region `theta` lies in.
#' @param random_variable The [random_variable] searched over.
#' @param null The [null_model] searched.
#' @return A `ripr_estimate`.
#' @seealso [estimate_sup()], [ripr_bound]
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' null <- null_model(
#'   fam,
#'   simplex_region(vertices = rbind(c(0.5, 0.5, 0), c(0, 1, 0), c(0, 0, 1)))
#' )
#' found <- estimate_sup(likelihood(fam(c(0.4, 0.35, 0.25))), null, n_seeds = 20L)
#' found
#' found@theta
#' @export
ripr_estimate <- new_class(
  "ripr_estimate",
  properties = list(
    sup_lb = class_numeric,
    log_sup_lb = class_numeric,
    theta = class_numeric,
    part = class_integer,
    random_variable = random_variable,
    null = null_model
  )
)


#' @description `print()` gives the value found and where it was attained.
#' @rdname ripr_estimate
#' @usage NULL
#' @export
method(print, ripr_estimate) <- function(x, ...) {
  cat("<", class_name(x), ">\n", sep = "")
  cat("  X = ", format(x@random_variable), "\n", sep = "")
  cat("  under ", format(x@null), "\n", sep = "")
  cat(
    "  sup E[X] >= ",
    format(x@sup_lb, digits = 7L),
    "  (estimated, not bounded)\n",
    sep = ""
  )
  cat(
    "  attained at theta = ",
    theta_label(x@theta),
    ", in part ",
    x@part,
    "\n",
    sep = ""
  )
  invisible(x)
}


#' @description `format()` gives the value found on one line.
#' @rdname ripr_estimate
#' @usage NULL
#' @export
method(format, ripr_estimate) <- function(x, ...) {
  sprintf(
    "%s: sup E[%s] >= %s at theta = %s",
    class_name(x),
    format(x@random_variable),
    format(x@sup_lb, digits = 7L),
    theta_label(x@theta)
  )
}


#' An e-variable from a rigorous bound
#'
#' Returns `X / sup_ub`, which has expectation at most 1 under every
#' distribution in `H0`. If `sup_ub <= 1`, `X` is returned unchanged. The
#' result keeps `X`'s log form.
#'
#' `X` must be non-negative (e.g. a likelihood ratio), but this is not checked.
#' A lower bound via [ripr_estimate] from [estimate_sup()] is illegal!
#' @param x A [ripr_bound], as returned by [bound_sup()], or a
#'   [ripr_fit], whose likelihood ratio is bounded first.
#' @param ... Passed to [bound_sup()] for a [ripr_fit]; otherwise unused.
#' @return A [random_variable] with expectation at most 1 under the null.
#' @seealso [bound_sup()]
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' plurality <- null_model(
#'   fam,
#'   list(
#'     simplex_region(vertices = rbind(c(0.5, 0.5, 0), c(0, 1, 0), c(0, 0, 1))),
#'     simplex_region(vertices = rbind(c(0.5, 0, 0.5), c(0, 1, 0), c(0, 0, 1)))
#'   )
#' )
#' # Against a uniform null point that is not the RIPr, the likelihood ratio
#' # is not an e-variable as it stands, and the bound says by how much.
#' Q <- fam(c(0.4, 0.35, 0.25))
#' X <- likelihood(Q) / likelihood(fam(c(1, 1, 1) / 3))
#' bound <- bound_sup(X, plurality, tol = 1e-6)
#' bound@sup_ub
#'
#' E <- e_variable(bound)
#' E
#' E(c(2, 1, 1))
#'
#' # From a fit, in one step.
#' fit <- ripr(Q, plurality, tol = 1e-8)
#' e_variable(fit, tol = 1e-8)
#' @export
e_variable <- new_generic("e_variable", "x", function(x, ...) {
  S7::S7_dispatch()
})


method(e_variable, ripr_bound) <- function(x, ...) {
  bound <- x@sup_ub
  if (is.na(bound) || !is.finite(bound)) {
    stop(
      "the rigorous bound is ",
      format(bound),
      ", so no rescaling of `X` makes it an e-variable.",
      call. = FALSE
    )
  }
  if (bound <= 1) {
    return(x@random_variable)
  }
  x@random_variable / bound
}


#' @rdname e_variable
#' @usage NULL
method(e_variable, ripr_estimate) <- function(x, ...) {
  stop(
    "a `ripr_estimate` from `estimate_sup()` is a lower bound on the null ",
    "expectation, and dividing by it guarantees nothing. Use `bound_sup()` for ",
    "an upper bound to rescale by.",
    call. = FALSE
  )
}


#' Growth rate of an e-variable under an alternative
#'
#' The e-power \eqn{E_Q[\log X]}{E_Q[log X]}, i.e. the expected log e-value,
#' interpreted as the rate at which evidence accumulates under the alternative
#' `Q` over repeated, independent realisations of `X`. A negative growth rate
#' means evidence is lost on average, even when `Q` is true: such an e-variable
#' is still valid for the null, but useless if `Q` is the true data generating
#' process.
#'
#' For `X = (Q / P) / b`, e.g. from a bound `b`, the growth
#' rate is exactly \eqn{\mathrm{KL}(Q \| P) - \log b}{KL(Q || P) - log b}. When
#' `P` is a fitted projection, the fit's (true) `kl` bounds the optimal growth
#' rate above, and this bounds it below, so the price (in growth) of an
#' imperfect fit is `log b`.
#'
#' A variable with a log form (e.g. from [e_variable()]) is integrated in log
#' space, so the result stays finite where `E` underflows.
#' @param x A [random_variable], typically from [e_variable()].
#' @param alternative The alternative \eqn{Q}{Q}, a [mixture].
#' @param engine An engine spec for the expectation under `Q`:
#'   [exact_engine()] for an enumerable sample space, or [gh_engine()] or
#'   [mc_engine()] otherwise.
#' @return A single number.
#' @seealso [e_variable()], [bound_sup()]
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' plurality <- null_model(
#'   fam,
#'   list(
#'     simplex_region(vertices = rbind(c(0.5, 0.5, 0), c(0, 1, 0), c(0, 0, 1))),
#'     simplex_region(vertices = rbind(c(0.5, 0, 0.5), c(0, 1, 0), c(0, 0, 1)))
#'   )
#' )
#' Q <- fam(c(0.4, 0.35, 0.25))
#' fit <- ripr(Q, plurality, tol = 1e-8)
#' bound <- bound_sup(fit, tol = 1e-8)
#' growth_rate(e_variable(bound), Q)
#'
#' # The same, from the fit's KL divergence and the rigorous bound.
#' fit@kl - log(bound@sup_ub)
#' @export
growth_rate <- function(x, alternative, engine = exact_engine()) {
  if (!S7_inherits(x, random_variable)) {
    stop("`x` must be a `random_variable`.", call. = FALSE)
  }
  if (!S7_inherits(alternative, mixture)) {
    stop(
      "`alternative` must be a `mixture`, e.g. `family(theta)`.",
      call. = FALSE
    )
  }
  rule <- resolve_engine(engine, alternative, alternative@family)
  log_e <- if (has_log_form(x)) x@log_f(rule@nodes) else log(x(rule@nodes))
  # `0 * log 0` is 0: nodes of zero weight contribute nothing.
  w <- exp(rule@log_w)
  live <- w > 0
  sum(w[live] * log_e[live])
}


#' Estimate the largest null expectation of a random variable
#'
#' Multi-start local ascent, giving a **lower** bound on the supremum: a larger
#' value may exist where it did not look. Use it for diagnosis; see [bound_sup()]
#' for a global upper bound. Works on unbounded parts and continuous spaces,
#' though the bound may then sit far below the supremum.
#'
#' A variable with a log form (e.g. from [likelihood()], `*`, `/`, `+`) is
#' integrated in log space.
#' @param x A [random_variable].
#' @param null A [null_model].
#' @param engine An engine spec for the expectation under `P_theta`, e.g.
#'   [exact_engine()], [gh_engine()] or [mc_engine()].
#' @param n_seeds,n_restarts Resolution of the search.
#' @return A [ripr_estimate], with properties `sup_lb`, its logarithm
#'   `log_sup_lb`, the `theta` attaining it and the `part` that `theta` lies
#'   in, alongside the `random_variable` and `null` searched.
#' @seealso [bound_sup()], [ripr_estimate]
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' plurality <- null_model(
#'   fam,
#'   list(
#'     simplex_region(vertices = rbind(c(0.5, 0.5, 0), c(0, 1, 0), c(0, 0, 1))),
#'     simplex_region(vertices = rbind(c(0.5, 0, 0.5), c(0, 1, 0), c(0, 0, 1)))
#'   )
#' )
#' X <- likelihood(fam(c(0.4, 0.35, 0.25)))
#' estimate_sup(X, plurality)
#'
#' # A continuous sample space is searched the same way, under a rule that
#' # integrates over it. Every evaluation is a quadrature rule here, so the
#' # search is run at a lower resolution than the enumerable one above.
#' gaussian <- gaussian_location_family(d = 2L)
#' halfspace <- null_model(
#'   gaussian,
#'   halfspace_region(normal = c(1, -1), offset = 0)
#' )
#' Y <- likelihood(gaussian(c(0, 0)))
#' estimate_sup(
#'   Y,
#'   halfspace,
#'   engine = gh_engine(n_nodes = 9L),
#'   n_seeds = 20L,
#'   n_restarts = 2L
#' )
#' @export
estimate_sup <- function(
  x,
  null,
  engine = exact_engine(),
  n_seeds = 200L,
  n_restarts = 25L
) {
  if (!S7_inherits(x, random_variable)) {
    stop("`x` must be a `random_variable`.", call. = FALSE)
  }

  obj <- expectation_objective(null@family, x, engine)

  found <- lapply(
    parts(null@region),
    function(s) {
      maximise_over(s, obj, n_seeds = n_seeds, n_restarts = n_restarts)
    }
  )
  values <- vapply(found, function(f) f$value, numeric(1))
  best <- which.max(values)
  if (length(best) == 0L) {
    # Every value `NaN`, e.g. a ratio underflowing to `0 / 0`.
    stop(
      "the expectation is `NaN` at every part, so there is nothing to report. ",
      "A likelihood ratio evaluated where both of its densities have ",
      "underflowed is `0 / 0`.",
      call. = FALSE
    )
  }
  value <- values[[best]]
  log_scale <- has_log_form(x)
  ripr_estimate(
    sup_lb = if (log_scale) exp(value) else value,
    log_sup_lb = if (log_scale) value else suppressWarnings(log(value)),
    theta = as.numeric(found[[best]]$theta),
    part = as.integer(best),
    random_variable = x,
    null = null
  )
}


#' Flatten a run's branch-and-bound nodes into a table, without coefficients
#'
#' `id` restarts per cell, so `(cell, id)` identifies a node and `parent`
#' matches within a cell. `part` is `cell_part[cell]`, for reporting.
#' @keywords internal
#' @noRd
node_table <- function(result, cell, part) {
  # Proportional to the simplex's volume, with one constant per cell: the
  # determinant of barycentric vertices, else the Gram determinant of the
  # edges, which also serves a simplex flatter than its space.
  node_volume <- function(V) {
    if (nrow(V) == ncol(V)) {
      return(abs(det(V)))
    }
    edges <- V[-1L, , drop = FALSE] - V[rep(1L, nrow(V) - 1L), , drop = FALSE]
    sqrt(max(det(tcrossprod(edges)), 0))
  }
  nodes <- result$history
  if (!length(nodes)) {
    return(NULL)
  }
  field <- function(name, template) vapply(nodes, `[[`, template, name)
  data.frame(
    part = as.integer(part),
    cell = as.integer(cell),
    id = field("id", NA_integer_),
    parent = field("parent", NA_integer_),
    depth = field("depth", NA_integer_),
    born = field("born", NA_integer_),
    retired = field("retired", NA_integer_),
    fate = field("fate", NA_character_),
    upper = field("ub", NA_real_),
    volume = vapply(
      nodes,
      # A piece with rays has no volume.
      function(b) if (length(b$rays)) Inf else node_volume(b$V),
      numeric(1L)
    ),
    vertices = I(lapply(nodes, function(b) b$V)),
    rays = I(lapply(nodes, function(b) b$rays)),
    row.names = NULL
  )
}


#' Record how a bound was computed, for inspection and plotting
#'
#' Same computation as [bound_sup()], returning the branch-and-bound tree: one
#' row per node, per cell. The nodes live at any iteration tile their cell, so
#' at `K = 3` the `vertices` column (`(K, K)` matrices, one vertex per row)
#' draws the partition at every step.
#'
#' Each cell is a separate run and `id` restarts at 1 in each, so group by
#' `cell` before matching `parent`. A triangulated part contributes one tree per
#' cell. A point cell contributes a single root node. An unbounded piece of an
#' unbounded cell (see [blend_enclosure()]) is its `vertices` plus the cone of
#' its `rays`, and has infinite `volume`; `rays` is `NULL` for a bounded node.
#' @param x A [random_variable].
#' @param null A [null_model].
#' @inheritParams bound_sup
#' @return A data frame with `part`, `cell`, `id`, `parent`, `depth`, `born`,
#'   `retired`, `fate`, `upper`, `volume` and list columns `vertices` and
#'   `rays`, plus the [ripr_bound] itself in the `"bound"` attribute and the
#'   per-iteration
#'   bound in `"trace"`. It is the same [ripr_bound] that [bound_sup()]
#'   returns.
#' @seealso [bound_sup()]
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' plurality <- null_model(
#'   fam,
#'   list(
#'     simplex_region(vertices = rbind(c(0.5, 0.5, 0), c(0, 1, 0), c(0, 0, 1))),
#'     simplex_region(vertices = rbind(c(0.5, 0, 0.5), c(0, 1, 0), c(0, 0, 1)))
#'   )
#' )
#' X <- likelihood(fam(c(0.4, 0.35, 0.25)))
#' nodes <- bound_sup_trace(X, plurality, tol = 1e-6)
#' nrow(nodes)
#' @export
bound_sup_trace <- function(
  x,
  null,
  tol = 1e-6,
  max_splits = 20000L,
  max_coefficients = 1024^2,
  incumbent_at = NULL,
  engine = NULL
) {
  run <- bound_sup_run(
    x,
    null,
    tol = tol,
    max_splits = max_splits,
    max_coefficients = max_coefficients,
    incumbent_at = incumbent_at,
    engine = engine,
    record = TRUE
  )
  nodes <- run$record
  attr(nodes, "trace") <- run$traces
  attr(nodes, "incumbent_trace") <- run$incumbent_traces
  attr(nodes, "bound") <- run$bound
  nodes
}


#' Bound the largest null expectation from above
#'
#' A global upper bound on
#' \eqn{\sup_{\theta \in \Theta_0} E_\theta[X]}{sup_theta E_theta[X]}, where
#' available. For non-negative `X`, `X / bound` is then an e-variable for `H0`
#' (or `X` itself if the bound is at most 1); [e_variable()] makes that choice.
#'
#' A [point_region()] is bounded by evaluation at the point. Multinomial
#' families over simplices use branch and bound
#' \insertCite{Leroy2012}{ripr} on the simplicial Bernstein range enclosure
#' \insertCite{Garloff1986}{ripr}, subdividing by de Casteljau's algorithm
#' \insertCite{PrautzschBoehmPaluszny2002}{ripr}. Bounded polytopes are
#' triangulated first, and [null_model()] clips every part to the simplex, so
#' any multinomial null is bounded, even one declared with a
#' [halfspace_region()]. Likelihood ratios under the other exponential
#' families, in a natural chart, use branch and bound on the d.c. bound
#' ([dc_enclosure()]) over polytopes, with the blend bound on the tails of an
#' unbounded region ([blend_enclosure()]). Anything else is refused with a
#' message saying why.
#'
#' ## Speeding things up: seeding the incumbent
#'
#' Branch and bound algorithms prune nodes once their bounds cannot beat the
#' best value attained so far (the incumbent). So seeding with an incumbent
#' that is close to the supremum early can save a lot of unnecessary branching.
#'
#' A good value to seed from is the Frank--Wolfe oracle value; it is a direct
#' result of a local optimisation that seeks the supremum. However, to guarantee
#' that the incumbent is attained at a point in the null that is actively being
#' bounded, we accept incumbents (via `incumbent_at`) only by the location
#' that attains it. So rather than passing the incumbent value directly, you
#' would pass a point \eqn{\theta}{theta} in the null for which
#' \eqn{E_\theta[X]}{E_theta[X]} is the incumbent; i.e. the argmax instead of
#' the max.
#'
#' A fit's Frank--Wolfe oracle measured its gap (the `gap_after_theta` of
#' the fit's last trace row), pass it to `bound_sup()` via `incumbent_at`:
#' \eqn{E_\theta[X]}{E_theta[X]} is evaluated there exactly before the search
#' starts, and is effective as a principled starting point for the incumbent.
#'
#' ## Numerical limitations
#'
#' The geometry (triangulation, set algebra) is exact in GMP rationals, so the
#' cells tile the null exactly. The bounding arithmetic is IEEE double with no
#' accounting for rounding, so the result is a mathematical bound computed in
#' floating point, not a formally proven one.
#'
#' ## Bounding a fit
#'
#' When `x` is a [ripr_fit], `bound_sup()` bounds the likelihood ratio
#' \eqn{Q / \widehat{P}^*}{Q / P_star} over the fit's own null, and seeds the
#' search with the fit's atoms and the last point its Frank--Wolfe oracle found.
#' At the RIPr, the atoms are where the supremum is attained, so these are good
#' seeds. `bound@random_variable` holds the ratio.
#' @param x A [random_variable], or a [ripr_fit] to bound its likelihood
#'   ratio (see "Bounding a fit").
#' @param null A [null_model]. Required for a [random_variable]; leave unset
#'   for a [ripr_fit], which is bounded over its own null.
#' @param tol Stop once the bound is within `tol` of the best value found.
#' @param max_splits Cap on branch-and-bound subdivisions *per cell*; a
#'   triangulated part gets `max_splits` in each of its cells.
#' @param max_coefficients Refuse above this many Bernstein coefficients.
#' @param engine How expectations at single points are integrated: an engine
#'   spec, or `NULL` for the family's default (see [expectation_at()]).
#'   Monte Carlo is refused.
#' @param incumbent_at (Optional) Points in the null at which to evaluate
#'   \eqn{E_\theta[X]} before the search, to seed it with the largest value:
#'   a parameter vector, or a matrix of them with one per row. Each point must
#'   lie in the null (checked via [contains()]). See "Speeding things up" above.
#' @return A [ripr_bound]. Its `status` says how each part's search ended;
#'   where it is `"budget"`, the bound is valid but likely loose.
#' @seealso [e_variable()], [estimate_sup()], [bound_sup_trace()]
#' @references
#' \insertAllCited{}
#' @examples
#' fam <- multinomial_family(n_trials = 4L, k = 3L)
#' plurality <- null_model(
#'   fam,
#'   list(
#'     simplex_region(vertices = rbind(c(0.5, 0.5, 0), c(0, 1, 0), c(0, 0, 1))),
#'     simplex_region(vertices = rbind(c(0.5, 0, 0.5), c(0, 1, 0), c(0, 0, 1)))
#'   )
#' )
#' X <- likelihood(fam(c(0.4, 0.35, 0.25)))
#' bound <- bound_sup(X, plurality, tol = 1e-6)
#' bound
#' c(upper = bound@sup_ub, attained = bound@sup_lb)
#'
#' # The bound is below 1 here, so X comes back unchanged.
#' E <- e_variable(bound)
#' E
#'
#' # Seeding the search with the approximate supremum from `estimate_sup()`.
#' found <- estimate_sup(X, plurality, n_seeds = 20L)
#' seeded <- bound_sup(X, plurality, tol = 1e-6, incumbent_at = found@theta)
#' c(bound@sup_ub, seeded@sup_ub)
#' c(sum(bound@iterations), sum(seeded@iterations))
#'
#' # A fit has its own likelihood ratio bounded, seeded from its atoms.
#' fit <- ripr(fam(c(0.4, 0.35, 0.25)), plurality, tol = 1e-8)
#' bound_sup(fit, tol = 1e-8)
#' @export
bound_sup <- function(
  x,
  null = NULL,
  tol = 1e-6,
  max_splits = 20000L,
  max_coefficients = 1024^2,
  incumbent_at = NULL,
  engine = NULL
) {
  if (S7_inherits(x, ripr_fit)) {
    if (!is.null(null)) {
      stop(
        "a fit is bounded over its own null; leave `null` unset.",
        call. = FALSE
      )
    }
    null <- x@state@null
    incumbent_at <- rbind(fit_seeds(x), seed_matrix(incumbent_at, null))
    x <- fit_ratio(x)
  } else if (is.null(null)) {
    stop("`null` is required to bound a `random_variable`.", call. = FALSE)
  }
  bound_sup_run(
    x,
    null,
    tol = tol,
    max_splits = max_splits,
    max_coefficients = max_coefficients,
    incumbent_at = incumbent_at,
    engine = engine
  )$bound
}


#' The worst of several statuses: a part is as bad as its worst cell
#' @keywords internal
#' @noRd
worst_status <- function(status) {
  order <- c("converged", "budget", "stalled", "diverges")
  order[[max(match(status, order))]]
}


#' The work behind `bound_sup()` and `bound_sup_trace()`; with `record`, also the
#' per-cell node table and traces
#' @keywords internal
#' @noRd
bound_sup_run <- function(
  x,
  null,
  tol,
  max_splits,
  max_coefficients,
  incumbent_at = NULL,
  engine = NULL,
  record = FALSE
) {
  if (!S7_inherits(x, random_variable)) {
    stop("`x` must be a `random_variable`.", call. = FALSE)
  }
  rlang::check_number_decimal(tol, min = 0)
  rlang::check_number_whole(max_splits, min = 1, max = 2147483647)
  rlang::check_number_whole(max_coefficients, min = 1, max = 2147483647)

  family <- null@family
  if (is.null(engine)) {
    engine <- default_engine(family)
  } else if (!S7_inherits(engine, engine_spec)) {
    stop("`engine` must be an engine spec or `NULL`.", call. = FALSE)
  } else if (!engine@deterministic) {
    stop(
      "Cannot bound with `",
      engine@label,
      "`: a bound cannot rest on random draws. Use `estimate_sup()` to ",
      "estimate the supremum instead.",
      call. = FALSE
    )
  }
  cells <- null@cells
  cell_part <- null@cell_part
  chosen <- lapply(cells, function(cell) bounding_method(family, cell, x))
  refused <- vapply(chosen, is.character, logical(1L))
  if (any(refused)) {
    stop(
      "Cannot bound:\n",
      paste(unique(unlist(chosen[refused])), collapse = "\n"),
      call. = FALSE
    )
  }
  labels <- vapply(chosen, function(m) m@label, character(1L))
  methods <- unique(labels)

  # Prepare each method; Bernstein lattice and `x` on the sample space built
  # are shared between duplicate enclosure methods
  control <- list(max_coefficients = max_coefficients, engine = engine)
  first <- which(!duplicated(labels))
  prepared <- lapply(
    chosen[first], # These are the unique `bounding_method`s
    prepare_enclosure,
    x = x,
    family = family,
    control = control
  )
  encs <- prepared[match(labels, labels[first])]

  # The attained values at the roots and seeds bound the search from below
  roots <- lapply(seq_along(cells), function(i) {
    enclosure_roots(encs[[i]], cells[[i]])
  })
  seeded <- seed_incumbents(x, null, incumbent_at, engine)
  root_values <- vapply(
    seq_along(cells),
    function(i) best_of(encs[[i]], roots[[i]])$value,
    numeric(1L)
  )
  incumbent <- max(root_values, seeded)

  per_cell <- vector("list", length(cells))
  for (i in seq_along(cells)) {
    result <- branch_and_bound(
      encs[[i]],
      roots[[i]],
      tol = tol,
      max_iter = max_splits,
      shared_incumbent = incumbent
    )
    per_cell[[i]] <- result
    incumbent <- max(incumbent, result$incumbent)
  }

  # Reduce cells to declared parts: max bound and incumbent, total iterations,
  # the worst status and every note.
  by_part <- split(
    seq_along(cells),
    factor(cell_part, seq_len(n_parts(null@region)))
  )
  reduce <- function(field, combine, template) {
    per <- vapply(per_cell, function(r) r[[field]], template)
    unname(vapply(by_part, function(i) combine(per[i]), template))
  }
  bounds <- reduce("bound", max, numeric(1L))
  incumbents <- pmax(reduce("incumbent", max, numeric(1L)), seeded)
  out <- list(
    bound = ripr_bound(
      sup_ub = max(bounds),
      sup_lb = max(incumbents),
      random_variable = x,
      null = null,
      method = methods,
      bounds = bounds,
      incumbents = incumbents,
      iterations = reduce("iterations", sum, integer(1L)),
      status = reduce("status", worst_status, character(1L)),
      notes = reduce(
        "note",
        function(n) paste(unique(n[nzchar(n)]), collapse = "; "),
        character(1L)
      )
    )
  )
  if (record) {
    # Kept per cell: two cells' trees don't combine into one.
    tables <- lapply(
      seq_along(per_cell),
      function(i) node_table(per_cell[[i]], cell = i, part = cell_part[[i]])
    )
    out$record <- do.call(rbind, Filter(Negate(is.null), tables))
    out$traces <- lapply(per_cell, function(r) r$trace)
    out$incumbent_traces <- lapply(per_cell, function(r) r$incumbent_trace)
  }
  out
}
