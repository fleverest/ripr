#' @include family.R
NULL

#' Log multinomial coefficient `log(n! / prod x_j!)` per row of `x`.
#' @keywords internal
#' @noRd
log_multinom_coef <- function(x, n) {
  lgamma(n + 1) - rowSums(lgamma(as.matrix(x) + 1))
}


#' Multinomial sampling family
#'
#' The `n_trials`-trial, `k`-category multinomial over [count_space()], with
#' parameter space equal to the full probability simplex.
#'
#' The `log_odds` chart has `k - 1` coordinates, the log-odds of each category
#' against the last, and all of \eqn{\mathbb{R}^{k-1}}{R^(k-1)} as its
#' parameter space. Bounding is implemented in `probabilities` only.
#'
#' @param n_trials Integer. Trials per observation.
#' @param k Integer. Number of categories.
#' @param chart The working chart.
#' @return A `multinomial_family`, which is an [exponential_family] with
#'   natural parameter the log probabilities and charts `probabilities` and
#'   `log_odds`.
#' @examples
#' multinomial_family(n_trials = 20L, k = 3L)
#' @export
multinomial_family <- new_class(
  "multinomial_family",
  parent = exponential_family,
  constructor = function(n_trials, k, chart = c("probabilities", "log_odds")) {
    space <- count_space(n_trials = n_trials, k = k)
    n <- space@n_trials
    k <- space@k
    new_object(exponential_family(
      name = "multinomial",
      params = list(n_trials = n, k = k),
      sample_space = space,
      statistic = function(x) x,
      log_base = function(x) log_multinom_coef(x, n),
      log_partition = function(eta) n * row_logsumexp(eta),
      mean = function(eta) n * exp(eta - row_logsumexp(eta)),
      natural_domain = real_region(k),
      draw = function(eta) {
        multinomial_draw(exp(eta - row_logsumexp(eta)), n)
      },
      charts = list(
        probabilities = family_chart(
          to_natural = log,
          from_natural = function(eta) exp(eta - row_logsumexp(eta)),
          jacobian = function(theta) diag(1 / theta, nrow = length(theta)),
          space = simplex_region(vertices = diag(k))
        ),
        log_odds = family_chart(
          to_natural = function(theta) {
            logits <- cbind(theta, 0)
            logits - row_logsumexp(logits)
          },
          from_natural = function(eta) eta[, -k, drop = FALSE] - eta[, k],
          # `d log p_i / d theta_j = 1{i = j} - p_j`.
          jacobian = function(theta) {
            p <- exp(c(theta, 0) - max(theta, 0))
            p <- p / sum(p)
            diag(k)[, -k, drop = FALSE] -
              matrix(p[-k], nrow = k, ncol = k - 1L, byrow = TRUE)
          },
          space = real_region(max(k - 1L, 1L))
        )
      ),
      chart = rlang::arg_match(chart)
    ))
  }
)


# The methods below are written for the `probabilities` chart; any other
# chart takes the generic formulas.

method(compile_loglik, multinomial_family) <- function(family, x) {
  if (family@chart != "probabilities") {
    return(expfam_loglik(family, x))
  }
  x <- as_row_matrix(x)
  log_coef <- log_multinom_coef(x, family@params$n_trials)

  function(theta_mat) {
    # Not tcrossprod because a zero count of a category with probability zero
    # contributes nothing to the likelihood. Otherwise we would get NaN.
    tcrossprod_0_ninf(x, log(as_row_matrix(theta_mat))) + log_coef
  }
}


method(score, multinomial_family) <- function(family, theta, x) {
  if (family@chart != "probabilities") {
    return(expfam_score(family, theta, x))
  }
  nan_to_zero(div_by_col(as_row_matrix(x), theta))
}


# `d p_theta(x) / d theta_j = coef(x) x_j theta^(x - e_j)`, in log space with
# `0 log 0 = 0`. Finite on a face `theta_j = 0`, where `p_theta s_theta` is
# `0 * Inf` and the default would drop the outcomes with `x_j = 1`.
method(compile_density_grad, multinomial_family) <- function(family, x) {
  if (family@chart != "probabilities") {
    return(density_grad_by_score(family, x))
  }
  x <- as_row_matrix(x)
  log_coef <- log_multinom_coef(x, family@params$n_trials)
  blocks <- lapply(seq_len(ncol(x)), function(j) {
    rows <- which(x[, j] > 0)
    lowered <- x[rows, , drop = FALSE]
    lowered[, j] <- lowered[, j] - 1
    list(
      rows = rows,
      lowered = lowered,
      base = log_coef[rows] + log(x[rows, j])
    )
  })
  function(theta_mat, log_m) {
    log_theta <- log(as_row_matrix(theta_mat))
    out <- matrix(0, nrow = nrow(log_theta), ncol = length(blocks))
    for (j in seq_along(blocks)) {
      b <- blocks[[j]]
      if (length(b$rows)) {
        terms <- tcrossprod_0_ninf(b$lowered, log_theta) +
          (b$base + log_m[b$rows])
        out[, j] <- colSums(exp(terms))
      }
    }
    out
  }
}


#' One multinomial outcome per row of `theta_mat`
#' @keywords internal
#' @noRd
multinomial_draw <- function(theta_mat, n_trials) {
  # Conditional binomials, `x_j | x_<j ~ Binom(n - sum x_<j, p_j / (1 - sum
  # p_<j))`, vectorised over rows so only `k - 1` `rbinom()` calls.
  theta_mat <- as_row_matrix(theta_mat)
  m <- nrow(theta_mat)
  k <- ncol(theta_mat)
  out <- matrix(0L, nrow = m, ncol = k)
  remaining <- rep(as.integer(n_trials), m)
  unspent <- rep(1, m)
  for (j in seq_len(k - 1L)) {
    share <- ifelse(unspent > 0, pmin(1, pmax(0, theta_mat[, j] / unspent)), 0)
    out[, j] <- stats::rbinom(m, remaining, share)
    remaining <- remaining - out[, j]
    unspent <- unspent - theta_mat[, j]
  }
  out[, k] <- remaining
  out
}
