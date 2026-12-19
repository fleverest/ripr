#' @include enclosure.R multinomial.R polyhedron_region.R family.R region.R
#' @include dc_enclosure.R
NULL

# Our bounding methods: exact evaluation for a point null on any family
# with an enumerable sample space, and the Bernstein enclosure for multinomial
# expectations over simplices inside the standard simplex. Each extends the
# `enclosure` class, and is registered via `bounding_method()` on the
# (family, cell) pairs it covers.

# --- Choosing a method --------------------------------------------------------

#' Nothing is wrong with the cell: no method covers this family over it
#' @keywords internal
#' @noRd
no_method_message <- function(family, cell) {
  geometry <- class_name(cell)
  paste0(
    "No bounding method is implemented for ",
    class_name(family),
    " expectations over ",
    geometry,
    ".\n",
    "Bounding this requires deriving and implementing one. ",
    "In the meantime, `estimate_sup()` can search and approximate the least ",
    "upper bound."
  )
}


method(bounding_method, list(parametric_family, region)) <- function(
  family,
  cell,
  x
) {
  no_method_message(family, cell)
}


# A point is bounded by its vertex value, whatever the family.
method(bounding_method, list(parametric_family, polyhedron_region)) <- function(
  family,
  cell,
  x
) {
  if (is_point_of(family, cell)) {
    return(point_enclosure())
  }
  no_method_message(family, cell)
}


#' Is the cell a single point of the family's parameter space?
#' @keywords internal
#' @noRd
is_point_of <- function(family, cell) {
  is_point(cell) &&
    contains(family@parameter_space, as.numeric(cell@vertices))
}

# The d.c. enclosure for exponential families
method(
  bounding_method,
  list(exponential_family, polyhedron_region)
) <- function(family, cell, x) {
  dc_or_refusal(family, cell, x)
}


#' The d.c. enclosure where it applies, else why not
#' @keywords internal
#' @noRd
dc_or_refusal <- function(family, cell, x) {
  if (is_point_of(family, cell)) {
    return(point_enclosure())
  }
  why <- if (!S7_inherits(x, likelihood_ratio)) {
    list(
      because = paste0(
        "it needs a variable that is never negative, and a `",
        class_name(x),
        "` cannot be checked"
      ),
      remedy = "It bounds likelihoods and likelihood ratios."
    )
  } else if (!isTRUE(family@charts[[family@chart]]$natural)) {
    natural <- natural_charts(family)
    list(
      because = paste0(
        "the family's `",
        family@chart,
        "` chart is not natural"
      ),
      remedy = if (length(natural)) {
        paste0(
          "State the null in the `",
          natural[[1L]],
          "` chart: see `in_chart()`."
        )
      } else {
        "Each factor of a product must be in a natural chart."
      }
    )
  }
  if (is.null(why) && is_bounded(cell)) {
    return(dc_enclosure())
  }
  if (is.null(why)) {
    why <- tail_obstruction(family, cell, x)
  }
  if (is.null(why)) {
    return(blend_enclosure())
  }
  refusal_message("The d.c. enclosure", why, family, cell)
}


#' Why the blend bound cannot cover an unbounded cell's tails, or `NULL`
#' @keywords internal
#' @noRd
tail_obstruction <- function(family, cell, x) {
  g <- cell@generators
  n_rays <- nrow(g$r) + 2L * nrow(g$l)
  terms <- blend_terms(family, x)
  if (is.null(terms)) {
    return(list(
      because = paste0(
        "the region is unbounded, and its tails need a ratio of finite ",
        "mixtures of the family's members"
      ),
      remedy = "`estimate_sup()` can still approximate a least upper bound."
    ))
  }
  if (n_rays > blend_max_rays) {
    return(list(
      because = paste0(
        "the region is unbounded along ",
        n_rays,
        " rays, more than the ",
        blend_max_rays,
        " its tails can be cut along"
      ),
      remedy = "State the null as a union of regions with fewer rays each."
    ))
  }
  eta <- to_natural(family, g$v)
  none <- matrix(0, 0L, ncol(eta))
  if (is.null(tilt_sup(family, eta, none, terms$mu[1L, ] - terms$nu[1L, ]))) {
    return(list(
      because = "the region is unbounded, and this family has no tail bound",
      remedy = paste0(
        "Tails are bounded for the Gaussian, gamma, Poisson, negative ",
        "binomial and binomial families and their products."
      )
    ))
  }
  NULL
}


# Bernstein for the multinomial in probabilities, d.c. in any other chart
method(
  bounding_method,
  list(multinomial_family, polyhedron_region)
) <- function(
  family,
  cell,
  x
) {
  if (is_point_of(family, cell) || family@chart != "probabilities") {
    return(dc_or_refusal(family, cell, x))
  }
  why <- bernstein_obstruction(cell)
  if (is.null(why)) {
    return(bernstein_enclosure())
  }
  refusal_message("The Bernstein enclosure", why, family, cell)
}


# --- Refusals -----------------------------------------------------------------

#' "<subject> cannot bound <family> expectations over this <cell>, because
#' <why$because>." followed by `why$remedy`
#' @keywords internal
#' @noRd
refusal_message <- function(subject, why, family, cell) {
  paste0(
    subject,
    " cannot bound ",
    class_name(family),
    " expectations over this ",
    class_name(cell),
    ", because ",
    why$because,
    ".\n",
    why$remedy
  )
}


#' Why the Bernstein enclosure cannot handle a region, or `NULL` if it can
#'
#' `NULL` when `reparametrise_to()` will accept the vertices, i.e. it is
#' inside the standard simplex. Returns `list(because, remedy)`, where `because`
#' completes "... cannot bound this region, because ...", `remedy` is a complete
#' sentence.
#' @keywords internal
#' @noRd
bernstein_obstruction <- function(space) {
  only_cert_affected_msg <- paste0(
    "`estimate_sup()` can still approximate a least upper bound."
  )
  # Before the class tests: it applies to any unbounded region.
  if (!is_bounded(space)) {
    return(list(
      because = paste0(
        "it is unbounded, and no finite set of simplices covers an unbounded ",
        "region"
      ),
      remedy = paste0(
        "The Bernstein enclosure only works for bounded polytopes. State the ",
        "null over a bounded region instead. ",
        only_cert_affected_msg
      )
    ))
  }
  not_simplex <- list(
    because = paste0("it is a `", class_name(space), "` rather than a simplex"),
    remedy = paste0(
      "This is a bug in ripr: `cells()` should have triangulated every ",
      "bounded region into simplices before getting here. Please report it at ",
      "<https://github.com/fleverest/ripr/issues>, including how to reproduce ",
      "the error. ",
      only_cert_affected_msg
    )
  )
  if (!is_bounded(space)) {
    return(not_simplex)
  }
  v <- space@generators$v
  departure <- simplex_departure(v)
  if (!is.null(departure)) {
    return(list(
      because = paste0("its vertices leave the standard simplex: ", departure),
      remedy = paste0(
        "A region that leaves the standard simplex cannot be bounded by ",
        "its Bernstein coefficients, as the Bernstein basis polynomials take ",
        "negative values there."
      )
    ))
  }
  if (ncol(v) < 2L) {
    return(list(
      because = "it has a single coordinate, so its simplex is one point",
      remedy = paste0(
        "A one-category multinomial has a single outcome, and its expectation ",
        "is trivial; there is nothing to bound."
      )
    ))
  }
  if (!is_simplex(space)) {
    return(not_simplex)
  }
  NULL
}


# --- Evaluation at a point ---------------------------------------------------

#' The supremum over `{theta_0}` is `E_theta0[X]`
#' @keywords internal
#' @noRd
point_enclosure <- new_class(
  "point_enclosure",
  parent = enclosure,
  properties = list(log_value = class_any),
  constructor = function(log_value = NULL) {
    new_object(S7_object(), label = "point", log_value = log_value)
  }
)

method(prepare_enclosure, point_enclosure) <- function(
  enclosure,
  x,
  family,
  control
) {
  point_enclosure(log_value = vertex_evaluator(family, x, control$engine))
}


#' Is `E_theta[X]` finite, for a ratio of finite mixtures of the family?
#'
#' `p_W >= w_j p_j` for each denominator atom, so a numerator atom is
#' integrable when its ratio to some one denominator atom is, which
#' `log_ratio_expectation()` decides exactly. `TRUE` when every numerator atom
#' is; `FALSE` when one is not, which is certain divergence only where the
#' natural parameter has one coordinate; `NA` for any other `x`.
#' @keywords internal
#' @noRd
ratio_integrable <- function(family, x, theta) {
  if (
    !S7_inherits(family, exponential_family) ||
      !S7_inherits(x, likelihood_ratio) ||
      is.null(x@denominator)
  ) {
    return(NA)
  }
  top <- members_of(x@numerator, family)
  bottom <- members_of(x@denominator, family)
  if (is.null(top) || is.null(bottom)) {
    return(NA)
  }
  if (is_whole_space(family@natural_domain)) {
    return(TRUE)
  }
  one_atom <- function(i, j) {
    is.finite(log_ratio_expectation(
      family,
      theta,
      mu = top@atoms[i, ],
      nu = bottom@atoms[j, ]
    ))
  }
  all(vapply(
    which(top@weights > 0),
    function(i) {
      any(vapply(seq_len(nrow(bottom@atoms)), one_atom, logical(1L), i = i))
    },
    logical(1L)
  ))
}


method(enclosure_roots, point_enclosure) <- function(enclosure, cell) {
  theta <- as.numeric(cell@vertices)
  at <- enclosure@log_value(theta)
  if (nzchar(at$why)) {
    return(list(list(
      V = cell@vertices,
      theta = theta,
      value = -Inf,
      ub = Inf,
      final = at$why
    )))
  }
  value <- exp(at$value)
  list(list(V = cell@vertices, theta = theta, value = value, ub = value))
}

method(enclosure_upper, point_enclosure) <- function(enclosure, box) {
  box$ub
}

method(enclosure_best, point_enclosure) <- function(enclosure, box) {
  list(value = box$value, theta = box$theta)
}

# Never reached: one box, final or already converged.
method(enclosure_split, point_enclosure) <- function(enclosure, box, edge) {
  stop("a point cannot be split.", call. = FALSE)
}


# --- The Bernstein enclosure --------------------------------------------------

#' The Bernstein enclosure, for multinomial expectations over simplices
#'
#' The multinomial pmf is the Bernstein basis, so `x` on the sample space is
#' already the coefficient vector over the standard simplex; every cell
#' shares that one lattice and evaluation. A box carries its coefficients,
#' whose maximum bounds the polynomial and whose vertex entries are attained.
#' @keywords internal
#' @noRd
bernstein_enclosure <- new_class(
  "bernstein_enclosure",
  parent = enclosure,
  properties = list(lattice = class_any, values = class_numeric),
  constructor = function(lattice = NULL, values = numeric()) {
    new_object(
      S7_object(),
      label = "bernstein",
      lattice = lattice,
      values = values
    )
  }
)

method(prepare_enclosure, bernstein_enclosure) <- function(
  enclosure,
  x,
  family,
  control
) {
  # Check feasibility
  check_bernstein_size(
    family@params$n_trials,
    family@params$k,
    control$max_coefficients
  )
  # Make lattice and get realised values of x
  bernstein_enclosure(
    lattice = bernstein_lattice(family@params$n_trials, family@params$k),
    values = evaluate_on_space(x, family)
  )
}

method(enclosure_roots, bernstein_enclosure) <- function(enclosure, cell) {
  lat <- enclosure@lattice
  V <- pad_vertices(cell@vertices, lat$K)
  list(list(V = V, coef = reparametrise_to(enclosure@values, lat, V)))
}

# Convex hull property (PBP 10.2, 10.3 Remark 2).
method(enclosure_upper, bernstein_enclosure) <- function(enclosure, box) {
  box_bound(box)
}

# Vertex coefficients are exact values (PBP 10.2).
method(enclosure_best, bernstein_enclosure) <- function(enclosure, box) {
  box_best(box, enclosure@lattice)
}

method(enclosure_split, bernstein_enclosure) <- function(enclosure, box, edge) {
  bisect(box, edge[[1L]], edge[[2L]], enclosure@lattice)
}


# --- Shared -------------------------------------------------------------------

#' `x` on the whole enumerable sample space; errors unless finite everywhere
#' @keywords internal
#' @noRd
evaluate_on_space <- function(x, family) {
  values <- x(enumerate_space(family@sample_space))
  if (any(!is.finite(values))) {
    stop(
      "Cannot bound: the variable is not finite everywhere on the sample ",
      "space, so its null expectation is unbounded.",
      call. = FALSE
    )
  }
  values
}
