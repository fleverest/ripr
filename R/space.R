#' Spaces
#'
#' A `space` is a measurable space, carrying a dimension ([space_dim()]) along
#' with membership tests ([contains()]). It is a [count_space()] or an
#' [integer_space()], a [region] of \eqn{\mathbb{R}^d}{R^d}, or a
#' [product_space()] of these. A finite space can be listed
#' ([enumerate_space()]). A space may serve as the sample space of a
#' [distribution] or the parameter space of a [family]; [simplex_region()] is
#' both, for the multinomial family and for [dirichlet].
#' @examples
#' space_dim(count_space(n_trials = 4L, k = 3L))
#' contains(count_space(n_trials = 4L, k = 3L), c(2L, 1L, 1L))
#' @export
space <- new_class("space", abstract = TRUE)


#' The dimension of one element of a space
#' @param space A [space].
#' @return An integer.
#' @examples
#' space_dim(count_space(n_trials = 4L, k = 3L))
#' space_dim(simplex_region(vertices = diag(nrow = 3)))
#' @export
space_dim <- new_generic("space_dim", "space", function(space) {
  S7::S7_dispatch()
})


#' Does a point belong to a space?
#'
#' Checks whether `theta` belongs to `space`.
#' @param space A [space].
#' @param theta A point of the space.
#' @param tol Tolerance.
#' @return `TRUE` or `FALSE`.
#' @examples
#' s <- simplex_region(vertices = diag(nrow = 3))
#' contains(s, c(1 / 3, 1 / 3, 1 / 3))
#' contains(s, c(2, -1, 0))
#'
#' # A count space is a space too, and answers the same question.
#' contains(count_space(n_trials = 4L, k = 3L), c(2L, 1L, 1L))
#' contains(count_space(n_trials = 4L, k = 3L), c(2L, 1L, 0L))
#' @export
contains <- new_generic(
  "contains",
  "space",
  function(space, theta, tol = 1e-8) S7::S7_dispatch()
)


#' Coerce and check elements of a sample space
#'
#' Takes a length-`d` vector or `(n, d)` matrix and returns the `(n, d)` form;
#' anything outside the sample space is an error.
#' @keywords internal
#' @noRd
validate_outcome <- new_generic(
  "validate_outcome",
  "space",
  function(space, x) {
    S7::S7_dispatch()
  }
)


#' Shape checks common to every sample space
#' @keywords internal
#' @noRd
check_outcome_shape <- function(x, d) {
  if (!is.numeric(x)) {
    stop("outcomes must be numeric.", call. = FALSE)
  }
  if (!is.matrix(x)) {
    if (length(x) != d) {
      stop(
        "one outcome must be a length-",
        d,
        " vector; got length ",
        length(x),
        ".",
        call. = FALSE
      )
    }
    x <- matrix(x, nrow = 1L)
  }
  if (ncol(x) != d) {
    stop(
      "outcomes must have ",
      d,
      " columns; got ",
      ncol(x),
      ".",
      call. = FALSE
    )
  }
  if (anyNA(x)) {
    stop("outcomes must not be missing.", call. = FALSE)
  }
  x
}


method(validate_outcome, space) <- function(space, x) {
  check_outcome_shape(x, space_dim(space))
}


#' Every element of a finite sample space
#'
#' Infinite spaces error.
#' @param space A [space].
#' @return `(M, d)` matrix, one outcome per row.
#' @examples
#' enumerate_space(count_space(n_trials = 3L, k = 2L))
#' @export
enumerate_space <- new_generic("enumerate_space", "space", function(space) {
  S7::S7_dispatch()
})


method(enumerate_space, space) <- function(space) {
  stop(
    "`",
    S7_class(space)@name,
    "` cannot be enumerated. Use a Monte Carlo or ",
    "quadrature engine instead of an exact one.",
    call. = FALSE
  )
}


#' Is this sample space finite?
#'
#' Whether a sample space may be enumerated.
#' @seealso [enumerate_space()]
#' @param space A [space].
#' @return `TRUE` or `FALSE`.
#' @examples
#' is_finite_space(count_space(n_trials = 4L, k = 3L))
#' is_finite_space(real_region(1L))
#' @export
is_finite_space <- new_generic("is_finite_space", "space", function(space) {
  S7::S7_dispatch()
})


method(is_finite_space, space) <- function(space) FALSE


#' A short description of a space, for printing
#' @keywords internal
#' @noRd
space_label <- function(space) {
  sprintf("%s, dimension %d", class_name(space), space_dim(space))
}


#' Name a class as it should appear in a message
#' @keywords internal
#' @noRd
class_name <- function(x) {
  if (S7_inherits(x, polyhedron_region)) {
    return(region_kind(x))
  }
  if (identical(S7_class(x), exponential_family)) {
    return(paste0(x@name, "_family"))
  }
  attr(S7_class(x), "name")
}


# --- Whole numbers ------------------------------------------------------------

#' The whole numbers from zero up to `max`
#'
#' The sample space of a count with no fixed total: a binomial for a finite
#' `max`, a Poisson or negative binomial for `max = Inf`.
#' @param max The largest value, or `Inf` for all of the whole numbers.
#' @return An `integer_space`, of dimension one.
#' @examples
#' integer_space(max = 3L)
#' enumerate_space(integer_space(max = 3L))
#' is_finite_space(integer_space())
#' @export
integer_space <- new_class(
  "integer_space",
  parent = space,
  properties = list(max = class_numeric),
  constructor = function(max = Inf) {
    if (length(max) != 1L || is.na(max) || max < 0 || max != trunc(max)) {
      stop("`max` must be a whole number or `Inf`.", call. = FALSE)
    }
    new_object(S7_object(), max = max)
  }
)


method(space_dim, integer_space) <- function(space) 1L


method(is_finite_space, integer_space) <- function(space) is.finite(space@max)


#' @description A number belongs to an [integer_space()] when it is whole and
#'   between zero and `max`; `tol` is unused.
#' @rdname contains
#' @usage NULL
method(contains, integer_space) <- function(space, theta, tol = 1e-8) {
  length(theta) == 1L &&
    is.finite(theta) &&
    theta >= 0 &&
    theta == trunc(theta) &&
    theta <= space@max
}


method(enumerate_space, integer_space) <- function(space) {
  if (!is_finite_space(space)) {
    stop(
      "an `integer_space` with no `max` cannot be enumerated. Use ",
      "`truncated_engine()` instead of an exact one.",
      call. = FALSE
    )
  }
  matrix(seq.int(0L, space@max), ncol = 1L)
}


method(validate_outcome, integer_space) <- function(space, x) {
  x <- check_outcome_shape(x, 1L)
  if (any(x < 0) || any(x != trunc(x)) || any(x > space@max)) {
    stop(
      "outcomes must be whole numbers from 0",
      if (is.finite(space@max)) paste0(" to ", space@max),
      ".",
      call. = FALSE
    )
  }
  x
}


# --- Products -----------------------------------------------------------------

#' The product of several spaces
#'
#' Outcomes are the factors' outcomes side by side, in order. The sample space
#' of a [product_family()].
#' @param ... The [space]s, or one list of them.
#' @return A `product_space`.
#' @examples
#' s <- product_space(integer_space(max = 1L), integer_space(max = 2L))
#' space_dim(s)
#' enumerate_space(s)
#' @export
product_space <- new_class(
  "product_space",
  parent = space,
  properties = list(factors = class_list),
  constructor = function(...) {
    factors <- list(...)
    if (length(factors) == 1L && is.list(factors[[1L]])) {
      factors <- factors[[1L]]
    }
    if (
      length(factors) == 0L ||
        !all(vapply(factors, S7_inherits, logical(1), class = space))
    ) {
      stop("`...` must be one or more spaces.", call. = FALSE)
    }
    new_object(S7_object(), factors = unname(factors))
  }
)


#' The columns each factor of a product occupies, given the factors' widths
#' @keywords internal
#' @noRd
column_blocks <- function(widths) {
  ends <- cumsum(widths)
  Map(seq.int, ends - widths + 1L, ends)
}


method(space_dim, product_space) <- function(space) {
  sum(vapply(space@factors, space_dim, integer(1)))
}


method(is_finite_space, product_space) <- function(space) {
  all(vapply(space@factors, is_finite_space, logical(1)))
}


#' @description A point belongs to a [product_space()] when each block of it
#'   belongs to its factor.
#' @rdname contains
#' @usage NULL
method(contains, product_space) <- function(space, theta, tol = 1e-8) {
  widths <- vapply(space@factors, space_dim, integer(1))
  length(theta) == sum(widths) &&
    all(mapply(
      function(factor, cols) contains(factor, theta[cols], tol = tol),
      space@factors,
      column_blocks(widths)
    ))
}


#' Every row of `a` beside every row of `b`, the rows of `a` varying slowest
#' @keywords internal
#' @noRd
cross_rows <- function(a, b) {
  cbind(
    a[rep(seq_len(nrow(a)), each = nrow(b)), , drop = FALSE],
    b[rep(seq_len(nrow(b)), times = nrow(a)), , drop = FALSE]
  )
}


method(enumerate_space, product_space) <- function(space) {
  Reduce(cross_rows, lapply(space@factors, enumerate_space))
}


method(validate_outcome, product_space) <- function(space, x) {
  widths <- vapply(space@factors, space_dim, integer(1))
  x <- check_outcome_shape(x, sum(widths))
  for (i in seq_along(widths)) {
    validate_outcome(
      space@factors[[i]],
      x[, column_blocks(widths)[[i]], drop = FALSE]
    )
  }
  x
}


#' The outcomes of a space with each unbounded count cut off at `m`
#'
#' A finite space is listed in full. Used by [truncated_engine()].
#' @keywords internal
#' @noRd
enumerate_upto <- new_generic("enumerate_upto", "space", function(space, m) {
  S7::S7_dispatch()
})

method(enumerate_upto, space) <- function(space, m) enumerate_space(space)

method(enumerate_upto, integer_space) <- function(space, m) {
  matrix(seq.int(0, min(space@max, m)), ncol = 1L)
}

method(enumerate_upto, product_space) <- function(space, m) {
  Reduce(cross_rows, lapply(space@factors, enumerate_upto, m = m))
}
