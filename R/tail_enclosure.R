#' @include dc_enclosure.R gaussian.R
NULL

# --- Tilts --------------------------------------------------------------------

#' `sup` over a polyhedron of `A(eta + delta) - A(eta)`
#'
#' `V` and `rays` are the polyhedron's vertices and rays as rows of natural
#' parameters. Any upper bound on the supremum will do, `Inf` included.
#' `NULL` where the family has no rule.
#' @keywords internal
#' @noRd
tilt_sup <- new_generic(
  "tilt_sup",
  "family",
  function(family, V, rays, delta) S7::S7_dispatch()
)

method(tilt_sup, parametric_family) <- function(family, V, rays, delta) NULL

# Linear in `eta`: `<eta, delta>_Sigma + A(delta)`.
method(tilt_sup, gaussian_location_family) <- function(
  family,
  V,
  rays,
  delta
) {
  slope <- as.numeric(family@mean(as_row_matrix(delta)))
  rises <- rays %*% slope
  if (any(rises > tol_ray_rise * sqrt(sum(slope^2)))) {
    return(Inf)
  }
  max(V %*% slope) + family@log_partition(as_row_matrix(delta))
}

method(tilt_sup, exponential_family) <- function(family, V, rays, delta) {
  if (family@name == "product") {
    factors <- family@params$factors
    blocks <- column_blocks(vapply(
      factors,
      function(f) space_dim(f@natural_domain),
      integer(1L)
    ))
    # The sum of the factors' suprema bounds the supremum of their sum.
    per <- Map(
      function(f, cols) {
        tilt_sup(
          f,
          V[, cols, drop = FALSE],
          rays[, cols, drop = FALSE],
          delta[cols]
        )
      },
      factors,
      blocks
    )
    if (any(vapply(per, is.null, logical(1L)))) {
      return(NULL)
    }
    return(sum(unlist(per)))
  }
  if (family@name == "binomial") {
    # A function of the log-odds `s = eta_1 - eta_2` alone, plus `n delta_2`.
    n <- family@params$n_trials
    contrast <- c(1, -1)
    one <- function(s) n * (log1pexp(s + sum(delta * contrast)) - log1pexp(s))
    up <- n * sum(delta * contrast)
    return(
      n *
        delta[[2L]] +
        tilt_sup_line(
          one,
          V %*% contrast,
          rays %*% contrast,
          sum(delta * contrast),
          up
        )
    )
  }
  if (
    family@name %in% c("gamma", "poisson", "negative_binomial") && ncol(V) == 1L
  ) {
    a <- family@log_partition
    one <- function(eta) a(matrix(eta + delta)) - a(matrix(eta))
    return(tilt_sup_line(one, V, rays, delta, up = Inf))
  }
  NULL
}


#' The supremum of a tilt `one(eta)` in one coordinate
#'
#' `A` is convex, so `A(eta + delta) - A(eta)` rises with `eta` when `delta`
#' is positive and falls when it is negative: the supremum is at an end of the
#' range. `up` is its limit as `eta` grows without bound; as `eta` falls
#' without bound the limit is zero in every family here.
#' @keywords internal
#' @noRd
tilt_sup_line <- function(one, v, rays, delta, up) {
  if (delta == 0) {
    return(0)
  }
  if (delta > 0) {
    if (any(rays > 0)) {
      return(up)
    }
    value <- one(max(v))
  } else {
    if (any(rays < 0)) {
      return(0)
    }
    value <- one(min(v))
  }
  # Off the natural domain, or on its edge.
  if (is.finite(value)) value else Inf
}


# --- The tail bound ------------------------------------------------------------

#' A ratio of finite mixtures of members, in natural parameters
#'
#' `NULL` unless numerator and denominator are both finite mixtures of the
#' family's members.
#' @keywords internal
#' @noRd
tail_terms <- function(family, x) {
  if (!S7_inherits(x, likelihood_ratio) || is.null(x@denominator)) {
    return(NULL)
  }
  top <- members_of(x@numerator, family)
  bottom <- members_of(x@denominator, family)
  if (is.null(top) || is.null(bottom)) {
    return(NULL)
  }
  keep_top <- top@weights > 0
  keep_bottom <- bottom@weights > 0
  mu <- to_natural(family, top@atoms[keep_top, , drop = FALSE])
  nu <- to_natural(family, bottom@atoms[keep_bottom, , drop = FALSE])
  list(
    mu = mu,
    pi = top@weights[keep_top],
    nu = nu,
    w = bottom@weights[keep_bottom],
    a_mu = family@log_partition(mu),
    a_nu = family@log_partition(nu)
  )
}


#' The tail bound on `log E_eta[p_mu_i / P_W]` over a polyhedron
#'
#' `P_W` is at least the geometric mean of its atoms with weights `r`, which
#' is a multiple of the member at their `r`-weighted mean, so the ratio is at
#' most a multiple of a ratio of members: a tilt. Valid for every `r`.
#' @keywords internal
#' @noRd
tail_log_bound <- function(family, terms, i, r, V, rays) {
  on <- r > 0
  delta <- terms$mu[i, ] - colSums(r[on] * terms$nu[on, , drop = FALSE])
  tilt_sup(family, V, rays, delta) -
    terms$a_mu[[i]] +
    sum(r[on] * (terms$a_nu[on] + log(r[on] / terms$w[on])))
}


softmax <- function(z) {
  e <- exp(z - max(z))
  e / sum(e)
}


#' Weights worth trying for component `i` over a polyhedron
#'
#' Each atom alone, the mixture's own weights, and for a few vertices the
#' weights the atoms have at the tilted mean there, where the bound at that
#' vertex is tightest.
#' @keywords internal
#' @noRd
tail_candidates <- function(family, terms, i, V) {
  n <- length(terms$w)
  out <- c(
    lapply(seq_len(n), function(j) replace(numeric(n), j, 1)),
    list(terms$w / sum(terms$w))
  )
  for (k in seq_len(min(nrow(V), tail_vertex_starts))) {
    r <- terms$w / sum(terms$w)
    for (step in seq_len(tail_fixed_point_steps)) {
      at <- V[k, ] + terms$mu[i, ] - colSums(r * terms$nu)
      m <- as.numeric(family@mean(as_row_matrix(at)))
      z <- log(terms$w) + as.numeric(terms$nu %*% m) - terms$a_nu
      if (anyNA(z) || any(!is.finite(z))) {
        break
      }
      r <- softmax(z)
    }
    out[[length(out) + 1L]] <- r
  }
  out
}


#' The tail bound on `E_eta[X]` over a polyhedron, each component with the
#' best weights found
#'
#' The search for weights affects tightness only: the bound holds for any.
#' @keywords internal
#' @noRd
tail_upper <- function(family, terms, V, rays) {
  n <- length(terms$w)
  per <- vapply(
    seq_along(terms$pi),
    function(i) {
      value <- function(r) tail_log_bound(family, terms, i, r, V, rays)
      tried <- tail_candidates(family, terms, i, V)
      values <- vapply(tried, value, numeric(1L))
      values[is.na(values)] <- Inf
      best <- min(values)
      if (n == 1L || !is.finite(best)) {
        return(best)
      }
      # Convex in the weights; polished from the best start.
      start <- log(pmax(tried[[which.min(values)]], tail_weight_floor))
      polished <- stats::optim(
        start,
        function(z) {
          v <- value(softmax(z))
          if (is.finite(v)) v else .Machine$double.xmax
        },
        method = "Nelder-Mead",
        control = list(maxit = tail_polish_steps * n)
      )
      min(best, polished$value)
    },
    numeric(1L)
  )
  sum(terms$pi * exp(per))
}


# --- Unbounded cells ----------------------------------------------------------

#' The corners of `base + {sum_k t_k u_k : lo <= t <= hi}`, a ray's far end
#' left out
#' @keywords internal
#' @noRd
slab_vertices <- function(base, U, lo, hi) {
  # A range with no width, like a ray's, has one end.
  ends <- Map(function(a, b) if (is.finite(b) && b > a) c(a, b) else a, lo, hi)
  steps <- as.matrix(do.call(expand.grid, ends)) %*% U
  pts <- do.call(
    rbind,
    lapply(seq_len(nrow(base)), function(k) {
      steps + base[rep(k, nrow(steps)), , drop = FALSE]
    })
  )
  unname(unique(pts))
}


#' Boxes covering `base + {sum_k t_k u_k : lo <= t <= hi}`
#'
#' A bounded piece is triangulated and handed to the d.c. bound. An unbounded
#' one is a single box under the tail bound, final once it has been cut
#' `tail_max_cuts` times along its rays and is still not finite.
#' @keywords internal
#' @noRd
slab_boxes <- function(enclosure, geometry, lo, hi, turn = 0L, cuts = 0L) {
  V <- slab_vertices(geometry$base, geometry$U, lo, hi)
  if (all(is.finite(hi))) {
    pieces <- if (nrow(V) == 1L) {
      list(V)
    } else {
      lapply(cells(polytope_region(vertices = V)), function(s) s@vertices)
    }
    seen <- new.env(parent = emptyenv())
    at <- function(v) {
      key <- paste(format(v, digits = 17L), collapse = " ")
      if (is.null(seen[[key]])) {
        seen[[key]] <- enclosure@log_value(v)
      }
      seen[[key]]
    }
    return(lapply(pieces, function(S) {
      vals <- lapply(seq_len(nrow(S)), function(k) at(S[k, ]))
      dc_box(
        S,
        vapply(vals, function(v) v$value, numeric(1L)),
        vapply(vals, function(v) v$why, character(1L))
      )
    }))
  }
  open <- !is.finite(hi)
  family <- enclosure@family
  eta <- to_natural(family, V)
  rays <- geometry$U_eta[open, , drop = FALSE]
  box <- list(
    V = V,
    rays = geometry$U[open, , drop = FALSE],
    slab = list(lo = lo, hi = hi, turn = turn, cuts = cuts),
    geometry = geometry,
    slab_ub = tail_upper(family, enclosure@terms, eta, rays)
  )
  if (!is.finite(box$slab_ub) && cuts >= tail_max_cuts) {
    box$final <- paste0(
      "the tail bound is still infinite ",
      signif(max(lo[open]), 3L),
      " out along the region's rays, so the expectation may be unbounded"
    )
  }
  list(box)
}


#' Is a Gaussian-location expectation unbounded over a cone, and along what?
#'
#' Component `i` grows along `u` at the exact rate `min_j <mu_i - nu_j, u>`
#' in the covariance's inner product. Its maximum over the cone's unit
#' simplex of ray weights is a linear programme, solved exactly; a positive
#' optimum is a direction of divergence, and none means a finite supremum.
#' Returns the ray weights, or `NULL`.
#' @keywords internal
#' @noRd
gaussian_divergence <- function(family, terms, U_eta) {
  p <- nrow(U_eta)
  for (i in seq_along(terms$pi)) {
    gaps <- terms$mu[rep(i, nrow(terms$nu)), , drop = FALSE] - terms$nu
    # (J, p): the slope of atom j's bound along ray k.
    slopes <- family@mean(gaps) %*% t(U_eta)
    # Variables (c_1, ..., c_p, t); rows are `b + a x >= 0`.
    h <- rbind(
      cbind(0, 0, slopes, -1),
      cbind(0, 0, diag(nrow = p), 0),
      c(0, 1, rep(-1, p), 0)
    )
    lp <- lp_maximise(h, c(rep(0, p), 1))
    # A rate of rounding's size is a tie, not a divergence.
    if (!is.null(lp) && lp$value > tol_ray_rise * max(abs(slopes))) {
      return(lp$at[seq_len(p)])
    }
  }
  NULL
}


#' The d.c. enclosure with a bound on tails, for unbounded cells
#'
#' An unbounded cell is the hull of its vertices plus the cone of its rays
#' \eqn{u_1, \dots, u_p}{u_1, ..., u_p}. Its points are
#' \deqn{\theta = v + \sum_k t_k u_k, \qquad v \in \mathrm{conv}(V), \quad
#'   t_k \ge 0,}{theta = v + sum_k t_k u_k, with v in conv(V) and t_k >= 0,}
#' where \eqn{t_k}{t_k} is how far \eqn{\theta}{theta} lies along ray
#' \eqn{u_k}{u_k}. The cell is cut into pieces by limiting each
#' \eqn{t_k}{t_k} to an interval \eqn{a_k \le t_k \le b_k}{a_k <= t_k <= b_k},
#' where \eqn{b_k}{b_k} may be infinite. A piece with every \eqn{b_k}{b_k}
#' finite is a polytope: it is triangulated and bounded as in
#' [dc_enclosure()]. A piece with some \eqn{b_k}{b_k} infinite is a *tail
#' piece*, and is bounded as follows.
#'
#' For a ratio of finite mixtures of members
#' \eqn{X = \sum_i \pi_i p_{\mu_i} / \sum_j w_j p_{\nu_j}}{X = sum_i pi_i p_(mu_i) / sum_j w_j p_(nu_j)}
#' and any weights \eqn{r}{r} on the denominator's atoms, the denominator is
#' at least the geometric mean
#' \eqn{\prod_j (w_j p_{\nu_j} / r_j)^{r_j}}{prod_j (w_j p_(nu_j) / r_j)^(r_j)}
#' of its atoms (the inequality of arithmetic and geometric means), which is a
#' multiple of the member at \eqn{\bar\nu = \sum_j r_j \nu_j}{nu_bar = sum_j r_j nu_j}.
#' So, with \eqn{A}{A} the log-partition function,
#' \deqn{\log E_\theta\left[\frac{p_{\mu_i}}{\sum_j w_j p_{\nu_j}}\right] \le
#'   A(\theta + \mu_i - \bar\nu) - A(\theta) - A(\mu_i) +
#'   \sum_j r_j \left\{ A(\nu_j) + \log(r_j / w_j) \right\}.}{log E_theta[p_(mu_i) / sum_j w_j p_(nu_j)] <= A(theta + mu_i - nu_bar) - A(theta) - A(mu_i) + sum_j r_j {A(nu_j) + log(r_j / w_j)}.}
#' Only the first two terms depend on \eqn{\theta}{theta}, and their supremum
#' over a polyhedron has a closed form: for the Gaussian they are linear, so
#' it is at a vertex or infinite along a ray; in one natural coordinate they
#' are monotone, so it is at an end of the range, and a product family adds
#' its factors' suprema over the polyhedron's bounding box. The bound holds
#' for every \eqn{r}{r} and is convex in it; each component \eqn{i}{i} takes
#' the best weights found.
#'
#' The tail bound is looser than the d.c. bound by a factor that need not
#' shrink with the piece, so it serves to discard a tail, not to locate a
#' supremum that is approached along a ray: such a part ends `"budget"` with a
#' valid bound. A tail piece is split along one ray at a time, in turn: an
#' infinite interval \eqn{[a_k, \infty)}{[a_k, Inf)} is cut at
#' \eqn{2 a_k}{2 a_k}, a finite one bisected.
#'
#' A line in the cell counts as two opposite rays. No piece runs far out both
#' ways along it, which would be the whole line again: a piece far out one way
#' stays put the other way.
#'
#' For [gaussian_location_family()] the test for an infinite supremum is
#' exact, and the part's status `"diverges"` names a direction. For the other
#' families an infinite tail bound is not a proof, and the part ends
#' `"stalled"` with a note.
#'
#' [bound_sup()] uses it over the unbounded cells of a null in a natural
#' chart, for the Gaussian, gamma, Poisson, negative binomial and binomial
#' families and their products.
#' @param family,log_value,terms Filled in when [bound_sup()] prepares the
#'   method; leave unset.
#' @return A `tail_enclosure`, an [enclosure] reported as method
#'   `"dc+tail"`.
#' @examples
#' # A gamma rate of at least 0.8, against an alternative of rate 0.4.
#' fam <- gamma_family(shape = 3)
#' null <- null_model(fam, h_region(a = matrix(-1), b = -0.8))
#' x <- likelihood(fam(0.4)) / likelihood(fam(0.8))
#' bound_sup(x, null, tol = 1e-6)
#' @export
tail_enclosure <- new_class(
  "tail_enclosure",
  parent = dc_enclosure,
  properties = list(terms = class_any),
  constructor = function(family = NULL, log_value = NULL, terms = NULL) {
    out <- new_object(
      dc_enclosure(family = family, log_value = log_value),
      terms = terms
    )
    out@label <- "dc+tail"
    out
  }
)


method(prepare_enclosure, tail_enclosure) <- function(
  enclosure,
  x,
  family,
  control
) {
  tail_enclosure(
    family = family,
    log_value = vertex_evaluator(family, x, control$engine),
    terms = tail_terms(family, x)
  )
}


#' A cell's vertices and unit rays, a line as two rays, in chart and natural
#' coordinates
#' @keywords internal
#' @noRd
cell_geometry <- function(family, cell) {
  g <- cell@generators
  U <- rbind(g$r, g$l, -g$l)
  U <- U / sqrt(rowSums(U^2))
  base <- g$v
  origin <- base[rep(1L, nrow(U)), , drop = FALSE]
  n_rays <- nrow(g$r)
  n_lines <- nrow(g$l)
  list(
    base = base,
    U = U,
    # For each of a line's two rays, the other; `NA` for a ray proper.
    opposite = c(
      rep(NA_integer_, n_rays),
      n_rays + n_lines + seq_len(n_lines),
      n_rays + seq_len(n_lines)
    ),
    # The step in natural parameters along each ray. `tilt_sup()` reads it
    # only through coordinates in which the chart is affine.
    U_eta = to_natural(family, origin + U) - to_natural(family, origin)
  )
}


method(enclosure_roots, tail_enclosure) <- function(enclosure, cell) {
  family <- enclosure@family
  terms <- enclosure@terms
  geometry <- cell_geometry(family, cell)
  p <- nrow(geometry$U)
  if (S7_inherits(family, gaussian_location_family)) {
    along <- gaussian_divergence(family, terms, geometry$U_eta)
    if (!is.null(along)) {
      return(list(list(
        V = geometry$base,
        rays = geometry$U,
        diverges = as.numeric(along %*% geometry$U)
      )))
    }
  }
  # The first cut clears the atoms and the cell's own vertices.
  atoms <- rbind(
    family@charts[[family@chart]]$from_natural(terms$mu),
    family@charts[[family@chart]]$from_natural(terms$nu),
    geometry$base
  )
  reach <- sqrt(max(rowSums(sweep(atoms, 2L, colMeans(geometry$base))^2)))
  first <- max(1, tail_first_cut * reach)
  sides <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), p)))
  # Far out both ways along a line is the whole line again: no such piece. A
  # piece far out one way stays put the other way, so a line's two tails do
  # not overlap.
  other <- geometry$opposite
  paired <- which(!is.na(other))
  both <- vapply(
    seq_len(nrow(sides)),
    function(s) any(sides[s, paired] & sides[s, other[paired]]),
    logical(1L)
  )
  unlist(
    lapply(which(!both), function(s) {
      far <- sides[s, ]
      pinned <- !is.na(other) & far[ifelse(is.na(other), 1L, other)]
      slab_boxes(
        enclosure,
        geometry,
        lo = ifelse(far, first, 0),
        hi = ifelse(far, Inf, ifelse(pinned, 0, first)),
        cuts = 1L
      )
    }),
    recursive = FALSE
  )
}


method(enclosure_upper, tail_enclosure) <- function(enclosure, box) {
  if (!is.null(box$diverges)) {
    return(Inf)
  }
  if (!is.null(box$slab)) {
    return(box$slab_ub)
  }
  enclosure_upper(S7::super(enclosure, to = dc_enclosure), box)
}


method(enclosure_best, tail_enclosure) <- function(enclosure, box) {
  if (!is.null(box$slab) || !is.null(box$diverges)) {
    return(list(value = -Inf, theta = NULL))
  }
  enclosure_best(S7::super(enclosure, to = dc_enclosure), box)
}


method(enclosure_edge, tail_enclosure) <- function(enclosure, box) {
  if (!is.null(box$slab)) {
    return(NULL)
  }
  enclosure_edge(S7::super(enclosure, to = dc_enclosure), box)
}


method(enclosure_split, tail_enclosure) <- function(enclosure, box, edge) {
  if (is.null(box$slab)) {
    return(enclosure_split(S7::super(enclosure, to = dc_enclosure), box, edge))
  }
  s <- box$slab
  # The next coordinate in turn with a range to cut.
  wide <- which(s$hi > s$lo)
  k <- wide[[s$turn %% length(wide) + 1L]]
  ray <- !is.finite(s$hi[[k]])
  cut <- if (ray) 2 * s$lo[[k]] else (s$lo[[k]] + s$hi[[k]]) / 2
  halves <- list(
    list(lo = s$lo, hi = replace(s$hi, k, cut)),
    list(lo = replace(s$lo, k, cut), hi = s$hi)
  )
  unlist(
    lapply(halves, function(h) {
      slab_boxes(
        enclosure,
        box$geometry,
        h$lo,
        h$hi,
        turn = s$turn + 1L,
        cuts = s$cuts + ray
      )
    }),
    recursive = FALSE
  )
}
