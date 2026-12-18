#' @include enclosure.R multinomial.R polyhedron_region.R family.R region.R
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

# Bernstein for multinomial
method(
  bounding_method,
  list(multinomial_family, polyhedron_region)
) <- function(
  family,
  cell,
  x
) {
  if (is_point_of(family, cell)) {
    return(point_enclosure())
  }
  why <- if (family@chart != "probabilities") {
    list(
      because = paste0("the family is in its `", family@chart, "` chart"),
      remedy = "Bound in the `probabilities` chart."
    )
  } else {
    bernstein_obstruction(cell)
  }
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
  properties = list(x = class_any, family = class_any, engine = class_any),
  constructor = function(x = NULL, family = NULL, engine = NULL) {
    new_object(
      S7_object(),
      label = "point",
      x = x,
      family = family,
      engine = engine
    )
  }
)

method(prepare_enclosure, point_enclosure) <- function(
  enclosure,
  x,
  family,
  control
) {
  if (is.null(control$engine)) {
    stop_no_engine(family)
  }
  point_enclosure(x = x, family = family, engine = control$engine)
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
  mixing_of <- function(dist) {
    if (S7_inherits(dist, mixture) && S7_inherits(dist@mixing, finite_dist)) {
      dist@mixing
    }
  }
  if (
    !S7_inherits(family, exponential_family) ||
      !S7_inherits(x, likelihood_ratio) ||
      is.null(x@denominator)
  ) {
    return(NA)
  }
  top <- mixing_of(x@numerator)
  bottom <- mixing_of(x@denominator)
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
  family <- enclosure@family
  at <- paste0("(", toString(signif(theta, 4L)), ")")
  unbounded <- function(why) {
    list(list(
      V = cell@vertices,
      theta = theta,
      value = -Inf,
      ub = Inf,
      final = why
    ))
  }
  # A Gauss rule returns a finite number for an infinite integral.
  if (isFALSE(ratio_integrable(family, enclosure@x, theta))) {
    return(unbounded(
      if (space_dim(family@natural_domain) == 1L) {
        paste0("the expectation at ", at, " is infinite")
      } else {
        paste0(
          "no denominator atom makes the ratio integrable at ",
          at,
          ", so its expectation may be infinite"
        )
      }
    ))
  }
  # TODO(brackets): a numerical integral taken as exact. With a bracket on it,
  # `ub` is its upper end and `value` its lower. For a ratio of mixtures,
  # tilting by one denominator atom leaves an integrand in (0, 1], so a
  # region left out costs at most its mass under the tilted member: for
  # counts, the partial sum plus a `ppois()` or `pnbinom()` tail.
  value <- expectation_at(family, enclosure@x, theta, engine = enclosure@engine)
  if (!is.finite(value)) {
    return(unbounded(
      paste0("the expectation at ", at, " came out as ", format(value))
    ))
  }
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
