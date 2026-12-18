#' @include family.R space.R polyhedron_region.R halfspace_region.R
#' @include real_region.R polytope_region.R
NULL

#' Exponential families provided
#'
#' The [exponential_family] instances that ripr provides. Each takes its known
#' constants and returns a family whose free parameter is the one under test.
#'
#' | Family | Natural parameter | Engines |
#' | --- | --- | --- |
#' | `multinomial_family()` | log probabilities | [exact_engine()] |
#' | `gaussian_location_family()` | \eqn{\Sigma^{-1}\theta}{sigma^-1 theta} | [gh_engine()], [mc_engine()] |
#' | `binomial_family()` | the two log probabilities | [exact_engine()] |
#' | `poisson_family()` | \eqn{\log\theta}{log(theta)} | [truncated_engine()], [mc_engine()] |
#' | `negative_binomial_family()` | \eqn{\log(1 - \theta)}{log(1 - theta)} | [truncated_engine()], [mc_engine()] |
#' | `gamma_family()` | \eqn{-\theta}{-theta} | [gl_engine()], [mc_engine()] |
#' | `product_family()` | the factors', stacked | the factors' |
#'
#' Every family can be fitted. [bound_sup()] covers point nulls of every
#' family, and bounded polytope nulls of every family in a natural chart
#' (see [dc_enclosure()]) and of the multinomial in its `probabilities` chart.
#' The natural charts are `mean`, `rate` for the gamma, `log_rate`,
#' `log_failure` and `log_odds`, and a product's when all its factors' are.
#'
#' @param n_trials The number of trials per observation.
#' @param k The number of categories.
#' @param chart The working chart; see [in_chart()] to switch later.
#' @param d The dimension of the observation.
#' @param sigma The known covariance matrix, or `NULL` for the identity.
#' @param shape The known shape, positive.
#' @param exposure The known exposure, positive.
#' @param size The known size, positive.
#' @param ... The [exponential_family] factors, or one list of them.
#' @return An [exponential_family], with its constants in `params`.
#'   `multinomial_family()` and `gaussian_location_family()` return subclasses
#'   of it, and `product_family()` keeps its factors in `params$factors`.
#' @examples
#' multinomial_family(n_trials = 20L, k = 3L)
#' gaussian_location_family(d = 2L, sigma = diag(c(1, 4)))
#'
#' # Each agrees with base R's density.
#' log_density(binomial_family(n_trials = 10L)(0.3), 4)
#' dbinom(4, size = 10, prob = 0.3, log = TRUE)
#' log_density(poisson_family(exposure = 10)(0.3), 2)
#' dpois(2, lambda = 3, log = TRUE)
#' log_density(negative_binomial_family(size = 3)(0.4), 2)
#' dnbinom(2, size = 3, prob = 0.4, log = TRUE)
#' log_density(gamma_family(shape = 5)(2), 1.5)
#' dgamma(1.5, shape = 5, rate = 2, log = TRUE)
#'
#' # The same binomial member in log-odds.
#' log_density(binomial_family(10L, chart = "log_odds")(qlogis(0.3)), 4)
#'
#' # Two binomial samples, with the null that the first succeeds less often:
#' # a polyhedron of the stacked parameters.
#' fam <- product_family(binomial_family(5L), binomial_family(8L))
#' null <- null_model(
#'   fam,
#'   h_region(a = rbind(c(1, -1), -diag(nrow = 2), diag(nrow = 2)), b = c(0, 0, 0, 1, 1))
#' )
#' fit <- ripr(fam(c(0.6, 0.3)), null)
#' fit@kl
#' @name families
NULL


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


#' @describeIn families One observation from
#'   \eqn{\mathrm{Gamma}(a, \theta)}{Gamma(a, theta)} with known `shape`
#'   \eqn{a}{a}; chart `rate`. It is the law of the sum of `n` exponential
#'   observations of rate \eqn{\theta}{theta} (shape `n`), of the sum of
#'   squares of `n` observations from \eqn{N(0, \sigma^2)}{N(0, sigma^2)}
#'   (shape `n / 2`, rate \eqn{1 / (2\sigma^2)}{1 / (2 sigma^2)}), and of minus
#'   the sum of logs of `n` observations from
#'   \eqn{\mathrm{Beta}(\theta, 1)}{Beta(theta, 1)} (shape `n`).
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
        space = half_line(),
        natural = TRUE
      )
    )
  )
}


#' @describeIn families A count with mean `exposure` times the rate
#'   \eqn{\theta}{theta}; charts `rate` and `log_rate`. The sum of `n`
#'   Poisson observations has exposure `n`.
#' @export
poisson_family <- function(exposure = 1, chart = c("rate", "log_rate")) {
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
      ),
      log_rate = family_chart(
        to_natural = identity,
        from_natural = identity,
        jacobian = function(theta) matrix(1),
        space = real_region(1L),
        natural = TRUE
      )
    ),
    chart = rlang::arg_match(chart)
  )
}


#' @describeIn families The number of failures before the `size`-th success,
#'   in trials that succeed with probability \eqn{\theta}{theta}; charts
#'   `probability` and `log_failure`, the log of the probability that a trial
#'   fails. `size = 1` is the geometric, and the sum of `n` geometric
#'   observations has size `n`.
#' @export
negative_binomial_family <- function(
  size = 1,
  chart = c("probability", "log_failure")
) {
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
      ),
      log_failure = family_chart(
        to_natural = identity,
        from_natural = identity,
        jacobian = function(theta) matrix(1),
        space = halfspace_region(normal = 1),
        natural = TRUE
      )
    ),
    chart = rlang::arg_match(chart)
  )
}


#' @describeIn families The number of successes in `n_trials` trials; charts
#'   `probability` and `log_odds`. Stated as a two-category multinomial, so
#'   that probabilities zero and one are members.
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
        space = real_region(1L),
        natural = TRUE
      )
    ),
    chart = rlang::arg_match(chart)
  )
}
