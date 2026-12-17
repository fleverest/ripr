#' @include family.R space.R polyhedron_region.R halfspace_region.R
#' @include real_region.R polytope_region.R
NULL

# Families that are a filled-in [exponential_family] record and nothing more.

#' The half-line `{x >= 0}` in one dimension
#' @keywords internal
#' @noRd
half_line <- function() halfspace_region(normal = -1)


#' The interval `[0, 1]`
#' @keywords internal
#' @noRd
unit_interval <- function() {
  polytope_region(vertices = matrix(c(0, 1), ncol = 1L))
}


#' `log(1 + exp(x))` without overflow
#' @keywords internal
#' @noRd
log1pexp <- function(x) ifelse(x > 0, x + log1p(exp(-x)), log1p(exp(x)))


#' Clamp to `[lo, hi]`, keeping the shape
#'
#' An optimiser may step outside a chart's space by rounding; the charts clamp
#' so that the boundary member is returned, not `NaN`.
#' @keywords internal
#' @noRd
clamp <- function(x, lo = 0, hi = Inf) pmin(pmax(x, lo), hi)


#' Check a single positive number
#' @keywords internal
#' @noRd
check_positive <- function(x, arg) {
  if (
    !is.numeric(x) || length(x) != 1L || is.na(x) || x <= 0 || !is.finite(x)
  ) {
    stop("`", arg, "` must be a single positive number.", call. = FALSE)
  }
  as.numeric(x)
}


#' Gamma family with known shape
#'
#' One observation \eqn{X \sim \mathrm{Gamma}(a, \theta)}{X ~ Gamma(a, theta)}
#' with known shape \eqn{a}{a} and free rate \eqn{\theta}{theta}. The natural
#' parameter is \eqn{-\theta}{-theta} and the one chart is `rate`.
#'
#' The sufficient statistic of several familiar samples has this law:
#'
#' * the sum of `n` exponential observations of rate
#'   \eqn{\theta}{theta}: shape `n`, rate \eqn{\theta}{theta};
#' * the sum of squares of `n` observations from
#'   \eqn{N(0, \sigma^2)}{N(0, sigma^2)}: shape `n / 2`, rate
#'   \eqn{1 / (2\sigma^2)}{1 / (2 sigma^2)};
#' * minus the sum of logs of `n` observations from
#'   \eqn{\mathrm{Beta}(\theta, 1)}{Beta(theta, 1)}: shape `n`, rate
#'   \eqn{\theta}{theta}.
#'
#' Integrate with [gl_engine()] or [mc_engine()].
#' @param shape The known shape, positive.
#' @return An [exponential_family].
#' @examples
#' # The sum of five exponential observations.
#' fam <- gamma_family(shape = 5)
#' log_density(fam(2), 1.5)
#' dgamma(1.5, shape = 5, rate = 2, log = TRUE)
#' @export
gamma_family <- function(shape = 1) {
  shape <- check_positive(shape, "shape")
  exponential_family(
    name = "gamma",
    params = list(shape = shape),
    sample_space = half_line(),
    statistic = function(x) x,
    log_base = function(x) {
      # `0 * log(0) = 0` at `x = 0` when the shape is one.
      (if (shape == 1) 0 else (shape - 1) * log(x[, 1L])) - lgamma(shape)
    },
    log_partition = function(eta) {
      e <- eta[, 1L]
      out <- rep(Inf, length(e))
      out[e < 0] <- -shape * log(-e[e < 0])
      out
    },
    mean = function(eta) -shape / eta,
    natural_domain = halfspace_region(normal = 1),
    draw = function(eta) {
      matrix(stats::rgamma(nrow(eta), shape = shape, rate = -eta[, 1L]))
    },
    charts = list(
      rate = family_chart(
        to_natural = function(theta) -theta,
        from_natural = function(eta) -eta,
        jacobian = function(theta) matrix(-1),
        space = half_line()
      )
    )
  )
}


#' Poisson family
#'
#' One count \eqn{X \sim \mathrm{Poisson}(t\theta)}{X ~ Poisson(t theta)} with
#' known exposure \eqn{t}{t} and free rate \eqn{\theta}{theta}. The sum of `n`
#' Poisson observations of rate \eqn{\theta}{theta} has exposure `n`. The
#' natural parameter is \eqn{\log\theta}{log(theta)} and the one chart is
#' `rate`.
#'
#' Integrate with [truncated_engine()] or [mc_engine()].
#' @param exposure The known exposure, positive.
#' @return An [exponential_family].
#' @examples
#' fam <- poisson_family(exposure = 10)
#' log_density(fam(0.3), 2)
#' dpois(2, lambda = 3, log = TRUE)
#' @export
poisson_family <- function(exposure = 1) {
  exposure <- check_positive(exposure, "exposure")
  exponential_family(
    name = "poisson",
    params = list(exposure = exposure),
    sample_space = integer_space(),
    statistic = function(x) x,
    log_base = function(x) x[, 1L] * log(exposure) - lgamma(x[, 1L] + 1),
    log_partition = function(eta) exposure * exp(eta[, 1L]),
    mean = function(eta) exposure * exp(eta),
    natural_domain = real_region(1L),
    draw = function(eta) {
      matrix(stats::rpois(nrow(eta), exposure * exp(eta[, 1L])))
    },
    charts = list(
      rate = family_chart(
        to_natural = function(theta) log(clamp(theta)),
        from_natural = exp,
        jacobian = function(theta) matrix(1 / theta),
        space = half_line()
      )
    )
  )
}


#' Negative binomial family with known size
#'
#' The number of failures \eqn{X}{X} before the `size`-th success, in trials
#' that succeed with probability \eqn{\theta}{theta}. `size = 1` is the
#' geometric family, and the sum of `n` geometric observations has size `n`.
#' The natural parameter is \eqn{\log(1 - \theta)}{log(1 - theta)} and the one
#' chart is `probability`.
#'
#' Integrate with [truncated_engine()] or [mc_engine()].
#' @param size The known size, positive.
#' @return An [exponential_family].
#' @examples
#' fam <- negative_binomial_family(size = 3)
#' log_density(fam(0.4), 2)
#' dnbinom(2, size = 3, prob = 0.4, log = TRUE)
#' @export
negative_binomial_family <- function(size = 1) {
  size <- check_positive(size, "size")
  exponential_family(
    name = "negative_binomial",
    params = list(size = size),
    sample_space = integer_space(),
    statistic = function(x) x,
    log_base = function(x) lchoose(x[, 1L] + size - 1, x[, 1L]),
    log_partition = function(eta) {
      e <- eta[, 1L]
      out <- rep(Inf, length(e))
      out[e < 0] <- -size * log(-expm1(e[e < 0]))
      out
    },
    mean = function(eta) -size * exp(eta) / expm1(eta),
    natural_domain = halfspace_region(normal = 1),
    draw = function(eta) {
      matrix(stats::rnbinom(nrow(eta), size = size, prob = -expm1(eta[, 1L])))
    },
    charts = list(
      probability = family_chart(
        to_natural = function(theta) log1p(-clamp(theta, 0, 1)),
        from_natural = function(eta) -expm1(eta),
        jacobian = function(theta) matrix(-1 / (1 - theta)),
        space = unit_interval()
      )
    )
  )
}


#' Binomial family
#'
#' The number of successes \eqn{X}{X} in `n_trials` trials that succeed with
#' probability \eqn{\theta}{theta}. Stated as a two-category multinomial, with
#' statistic \eqn{(x, n - x)}{(x, n - x)} and natural parameter the two log
#' probabilities, so that \eqn{\theta = 0}{theta = 0} and
#' \eqn{\theta = 1}{theta = 1} are members. The charts are `probability` and
#' `log_odds`.
#' @param n_trials The number of trials.
#' @param chart The working chart.
#' @return An [exponential_family].
#' @examples
#' fam <- binomial_family(n_trials = 10L)
#' log_density(fam(0.3), 4)
#' dbinom(4, size = 10, prob = 0.3, log = TRUE)
#'
#' # The same member in log-odds.
#' log_density(binomial_family(10L, chart = "log_odds")(qlogis(0.3)), 4)
#' @export
binomial_family <- function(n_trials, chart = c("probability", "log_odds")) {
  rlang::check_number_whole(n_trials, min = 1)
  n <- as.integer(n_trials)
  exponential_family(
    name = "binomial",
    params = list(n_trials = n),
    sample_space = integer_space(max = n),
    statistic = function(x) cbind(x[, 1L], n - x[, 1L]),
    log_base = function(x) lchoose(n, x[, 1L]),
    log_partition = function(eta) n * row_logsumexp(eta),
    mean = function(eta) n * exp(eta - row_logsumexp(eta)),
    natural_domain = real_region(2L),
    draw = function(eta) {
      p <- exp(eta[, 1L] - row_logsumexp(eta))
      matrix(stats::rbinom(nrow(eta), size = n, prob = p))
    },
    charts = list(
      probability = family_chart(
        to_natural = function(theta) {
          p <- clamp(theta[, 1L], 0, 1)
          cbind(log(p), log1p(-p))
        },
        from_natural = function(eta) {
          matrix(exp(eta[, 1L] - row_logsumexp(eta)))
        },
        jacobian = function(theta) matrix(c(1 / theta, -1 / (1 - theta))),
        space = unit_interval()
      ),
      log_odds = family_chart(
        to_natural = function(theta) {
          cbind(-log1pexp(-theta[, 1L]), -log1pexp(theta[, 1L]))
        },
        from_natural = function(eta) eta[, 1L, drop = FALSE] - eta[, 2L],
        jacobian = function(theta) {
          p <- stats::plogis(theta)
          matrix(c(1 - p, -p))
        },
        space = real_region(1L)
      )
    ),
    chart = rlang::arg_match(chart)
  )
}
