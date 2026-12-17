# Properties of R/random_variable.R.
#
# A random variable maps elements of a sample space to numbers. Two things are
# worth guarding: that it refuses input which is not an element of its own
# sample space, since silently reshaping the wrong thing returns a number rather
# than a complaint; and that arithmetic composes without anyone having to trust
# it, since `Q / P_star / bound` is how an e-variable candidate gets built.
#
# Nothing here claims validity. That is the point -- an object with no place to
# record a claim cannot record a false one.

fixture <- function(n = 8L, k = 3L) {
  fam <- multinomial_family(n_trials = n, k = k)
  theta <- seq(k, 1) / sum(seq(k, 1))
  list(
    family = fam,
    space = fam@sample_space,
    Q = mixture(fam, dirac(theta)),
    P = mixture(fam, dirac(rep(1 / k, k)))
  )
}

# Some testthat expect_error calls kind of break with S7:
#
# Use this instead of `expect_error()` when it breaks. `expect_error()` labels
# the frames it captures, which forces the `x` argument of the S7 method that
# threw (a promise still under evaluation at that moment). Re-entering it fails,
# and the failure is reported against whichever function was forcing it, hiding
# the real error behind a formatting one.
error_message <- function(expr) {
  tryCatch(
    {
      force(expr)
      NA_character_
    },
    error = conditionMessage
  )
}

# --- Evaluation ---------------------------------------------------------------

test_that("a random variable takes one element or many", {
  # One element as a length-d vector gives one number; n of them as an (n, d)
  # matrix gives n. The wrapped function only ever sees the matrix form.
  f <- fixture()
  first <- random_variable(function(x) x[, 1L], f$space)
  expect_equal(first(c(4, 2, 2)), 4)
  expect_equal(first(rbind(c(4, 2, 2), c(0, 8, 0))), c(4, 0))
  expect_length(first(c(4, 2, 2)), 1L)
})

test_that("the wrapped function is never handed unchecked input", {
  # It is written for an (n, d) matrix and may assume that shape.
  f <- fixture()
  seen <- NULL
  probe <- random_variable(
    function(x) {
      seen <<- x
      rep(0, nrow(x))
    },
    f$space
  )
  invisible(probe(c(4, 2, 2)))
  expect_true(is.matrix(seen))
  expect_identical(dim(seen), c(1L, 3L))
})

test_that("a likelihood is the density, and a ratio is a quotient of two", {
  # There is no ratio class: `Q / P` is ordinary arithmetic on two likelihoods.
  f <- fixture()
  L <- likelihood(f$Q)
  x <- rbind(c(4, 2, 2), c(8, 0, 0))
  expect_equal(L(x), exp(log_density(f$Q, x)))

  R <- likelihood(f$Q) / likelihood(f$P)
  expect_equal(R(x), exp(log_density(f$Q, x) - log_density(f$P, x)))
})

test_that("a ratio integrates to 1 against its own denominator", {
  # `E_P[Q/P] = 1` is the one value known in closed form without integrating
  # anything, so it catches a mis-signed or mis-weighted density.
  f <- fixture()
  R <- likelihood(f$Q) / likelihood(f$P)
  outcomes <- enumerate_space(f$family@sample_space)
  expect_equal(
    sum(exp(log_density(f$P, outcomes)) * R(outcomes)),
    1,
    tolerance = rounding_tol(1)
  )
})

test_that("likelihood ratio tracks numerator and denominator distributions", {
  f <- fixture()
  L <- likelihood(f$Q)
  expect_true(S7::S7_inherits(L, likelihood_ratio))
  expect_identical(L@numerator, f$Q)
  expect_null(L@denominator)

  R <- likelihood(f$Q, label = "Q") / likelihood(f$P, label = "P")
  expect_true(S7::S7_inherits(R, likelihood_ratio))
  expect_identical(R@numerator, f$Q)
  expect_identical(R@denominator, f$P)
  expect_identical(format(R), "Q / P")

  # Built directly, it is the same function.
  outcomes <- enumerate_space(f$space)
  expect_equal(likelihood_ratio(f$Q, f$P)(outcomes), R(outcomes))

  # Anything else is not a likelihood ratio, even when built from likelihoods.
  not_ratio <- list(
    likelihood(f$Q) * likelihood(f$P),
    likelihood(f$Q) / 2,
    R / likelihood(f$P),
    random_variable(function(x) rep(1, nrow(x)), f$space)
  )
  for (X in not_ratio) {
    expect_false(S7::S7_inherits(X, likelihood_ratio))
  }
  expect_match(error_message(likelihood_ratio(R, f$P)), "no denominator")
  expect_match(
    error_message(likelihood_ratio(f$Q, f$P, label = "R")),
    "does not accept a `label`"
  )
})

test_that("infinite values are allowed", {
  # A ratio is genuinely infinite where its denominator vanishes and its
  # numerator does not, and that is reachable: a mixture with an atom at a
  # simplex vertex gives zero probability to almost every outcome.
  f <- fixture()
  vertex <- mixture(f$family, dirac(c(1, 0, 0)))
  R <- likelihood(f$Q) / likelihood(vertex)
  expect_true(is.infinite(R(c(4, 2, 2))))
  expect_true(R(c(8, 0, 0)) < Inf)
})

# --- The log form -------------------------------------------------------------
#
# Read as the `log_f` property, the constructor's own argument: a variable with
# no log form holds `NULL` there, and every integrator checks for it.

test_that("a likelihood and the arithmetic over it carry a log form", {
  # The log form is what an integrator reads when the values themselves have
  # left the range of a double. Where both agree it must be the same variable.
  f <- fixture()
  x <- rbind(c(4, 2, 2), c(8, 0, 0))
  R <- likelihood(f$Q) / likelihood(f$P)

  expect_equal(R@log_f(x), log(R(x)))
  expect_equal(
    (likelihood(f$Q) * likelihood(f$P))@log_f(x),
    log(
      likelihood(f$Q)(x) * likelihood(f$P)(x)
    )
  )
  expect_equal(
    (likelihood(f$Q) + likelihood(f$P))@log_f(x),
    log(
      likelihood(f$Q)(x) + likelihood(f$P)(x)
    )
  )
  expect_equal((2 * R)@log_f(x), log(2 * R(x)))
})

test_that("the log form agrees with the values where those are infinite", {
  # A ratio is infinite where its denominator vanishes, and the log form has to
  # say so too: `log(Inf + Inf)` is `Inf`, not `NaN`.
  f <- fixture()
  vertex <- mixture(f$family, dirac(c(1, 0, 0)))
  R <- likelihood(f$Q) / likelihood(vertex)
  x <- rbind(c(4, 2, 2), c(8, 0, 0))

  expect_equal((R + R)@log_f(x), log(R(x) + R(x)))
  expect_identical((R + R)@log_f(c(4, 2, 2)), Inf)
})

test_that("a variable that can be negative has no log form", {
  # Nothing here approximates a logarithm it does not have: subtraction drops
  # the log form, and so does a negative constant.
  f <- fixture()
  R <- likelihood(f$Q) / likelihood(f$P)

  expect_null((R - 1)@log_f)
  expect_null((likelihood(f$Q) - likelihood(f$P))@log_f)
  expect_null((-1 * R)@log_f)
  # A plain function is one nobody has told the logarithm of.
  plain <- random_variable(function(x) R(x), sample_space = f$space)
  expect_null(plain@log_f)
})

test_that("`log_f` must be a function, or nothing at all", {
  f <- fixture()
  expect_match(
    error_message(random_variable(
      function(x) 1,
      sample_space = f$space,
      log_f = 0
    )),
    "`log_f` must be a function"
  )
})


# --- Refusing what is not an outcome ------------------------------------------

test_that("input must have the right shape", {
  f <- fixture()
  R <- likelihood(f$Q)
  expect_match(error_message(R(c(4, 4))), "length-3 vector")
  expect_match(error_message(R(matrix(1, nrow = 2L, ncol = 4L))), "3 columns")
})

# --- Arithmetic ---------------------------------------------------------------

test_that("each operator does what it says, either way round", {
  f <- fixture()
  X <- likelihood(f$Q)
  Y <- likelihood(f$P)
  x <- rbind(c(4, 2, 2), c(8, 0, 0), c(0, 4, 4))

  expect_equal((X + Y)(x), X(x) + Y(x))
  expect_equal((X - Y)(x), X(x) - Y(x))
  expect_equal((X * Y)(x), X(x) * Y(x))
  expect_equal((X / Y)(x), X(x) / Y(x))

  expect_equal((X + 2)(x), X(x) + 2)
  expect_equal((2 + X)(x), 2 + X(x))
  expect_equal((X - 2)(x), X(x) - 2)
  expect_equal((2 - X)(x), 2 - X(x))
  expect_equal((X * 3)(x), X(x) * 3)
  expect_equal((3 * X)(x), 3 * X(x))
  expect_equal((X / 3)(x), X(x) / 3)
  expect_equal((3 / X)(x), 3 / X(x))
})

test_that("results are random variables, and compose", {
  f <- fixture()
  R <- likelihood(f$Q) / likelihood(f$P)
  x <- rbind(c(4, 2, 2), c(8, 0, 0))
  expect_equal(((R / 2 + 1) * 3)(x), (R(x) / 2 + 1) * 3)
})

test_that("a derived variable still checks its input", {
  # Validation is not something the outermost variable does on everyone's
  # behalf; each operand checks, so any variable is sound on its own.
  f <- fixture()
  R <- likelihood(f$Q) / 2
  expect_error(R(c(4, 2, 1)), "summing to 8")
})

test_that("variables on different sample spaces cannot be combined", {
  # Checked when written, not when evaluated, so the error names the line that
  # made the mistake.
  a <- likelihood(fixture(k = 3L)$Q)
  b <- likelihood(fixture(k = 4L)$Q)
  expect_error(a + b, "different sample spaces")
  expect_error(a / b, "different sample spaces")
})

test_that("a variable read back with readRDS() still combines", {
  # A stored fit's variables live on the same space as a freshly built one,
  # even though serialisation perturbs the S7 class bookkeeping their sample
  # spaces carry.
  f <- fixture()
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path))
  saveRDS(likelihood(f$P), path)
  P <- readRDS(path)
  R <- likelihood(f$Q) / P
  x <- rbind(c(4, 2, 2))
  expect_equal(R(x), likelihood(f$Q)(x) / likelihood(f$P)(x))
})

test_that("only a single number may be combined with a variable", {
  f <- fixture()
  X <- likelihood(f$Q)
  expect_error(X * c(1, 2), "single number")
  expect_error(c(1, 2) * X, "single number")
})


test_that("the constructor wants a function, and one that returns numbers", {
  f <- fixture()
  expect_error(
    random_variable("not a function", sample_space = f$space),
    "must be a function"
  )
  # The check runs where the wrong value appears: at evaluation.
  words <- random_variable(\(x) "a", sample_space = f$space)
  expect_error(words(c(4, 2, 2)), "must return numbers")
})

# --- Printing -----------------------------------------------------------------

test_that("a leaf prints its label", {
  f <- fixture()
  Q <- f$Q
  expect_match(format(likelihood(Q, label = "alt")), "^alt$")
  expect_match(
    format(random_variable(function(x) x[, 1L], f$space)),
    "rv"
  )
})

test_that("an unlabelled likelihood describes its distribution", {
  # The label comes from the distribution, not from how the call was written,
  # so it is the same behind a helper or inside a loop.
  f <- fixture()
  expect_identical(format(likelihood(f$Q)), "P[theta = (0.5, 0.333, 0.167)]")
  helper <- function(d) likelihood(d)
  expect_identical(format(helper(f$Q)), format(likelihood(f$Q)))

  mixed <- mixture(
    f$family,
    finite_dist(
      atoms = rbind(c(0.5, 0.3, 0.2), c(0.2, 0.3, 0.5)),
      weights = c(0.5, 0.5)
    )
  )
  expect_identical(format(likelihood(mixed)), "P[mixed over 2 atoms]")
  expect_identical(
    format(likelihood(mixture(f$family, dirichlet(c(1, 1, 1))))),
    "P[mixed over dirichlet]"
  )
})

test_that("a long parameter is elided in the default label", {
  f <- fixture(k = 6L)
  expect_identical(
    format(likelihood(f$P)),
    "P[theta = (0.167, 0.167, 0.167, ...)]"
  )
})

test_that("a label must be a single string or NULL", {
  f <- fixture()
  expect_error(likelihood(f$Q, label = c("a", "b")), "single string")
  expect_error(likelihood(f$Q, label = NA_character_), "single string")
  expect_error(likelihood(f$Q, label = 3), "single string")
})

test_that("arithmetic prints as the expression that built it", {
  f <- fixture()
  Q <- f$Q
  P <- f$P
  R <- likelihood(Q, label = "Q") / likelihood(P, label = "P")
  expect_equal(format(R), "Q / P")
  expect_equal(format(R / 1.5), "Q / P / 1.5")
  expect_equal(format(R + R), "Q / P + Q / P")
})

test_that("brackets appear only where they change the reading", {
  # `*` and `/` bind tighter than `+` and `-`; neither `-` nor `/` associates,
  # so an equally strong right operand of either needs bracketing.
  f <- fixture()
  Q <- f$Q
  P <- f$P
  R <- likelihood(Q, label = "Q") / likelihood(P, label = "P")
  expect_equal(format(2 / R), "2 / (Q / P)")
  expect_equal(format((R + 1) * 3), "(Q / P + 1) * 3")
  expect_equal(format(R - R / 2), "Q / P - Q / P / 2")
  expect_equal(format(R / R / 2), "Q / P / (Q / P) / 2")
})

test_that("printing returns the variable invisibly", {
  f <- fixture()
  R <- likelihood(f$Q)
  expect_silent(invisible(capture.output(out <- print(R))))
  expect_true(S7_inherits(out, random_variable))
})

test_that("format() gives the expression, and does not error", {
  family <- multinomial_family(n_trials = 4L, k = 3L)
  Q <- mixture(family, dirac(c(0.5, 0.3, 0.2)))
  x <- likelihood(Q, label = "Q")
  p <- likelihood(Q, label = "P*")

  expect_identical(format(x), "Q")

  # A scalar, not the deparsed function, and not multi-line.
  expect_type(format(x), "character")
  expect_length(format(x), 1L)

  # `print()` is the expression plus a class banner, so the two must agree.
  expect_true(any(grepl(
    format(x / p),
    capture.output(print(x / p)),
    fixed = TRUE
  )))
})


test_that("a ratio is formed through its log form where both densities underflow", {
  # At 60 trials all in the second category, both pmfs are below the smallest
  # double: (1e-6)^60 over (1e-7)^60. The ratio is 1e60, not 0 / 0.
  fam <- multinomial_family(n_trials = 60L, k = 3L)
  top <- fam(c(0.5, 1e-6, 0.5 - 1e-6))
  bottom <- fam(c(0.5, 1e-7, 0.5 - 1e-7))
  x <- rbind(c(0, 60, 0), c(30, 0, 30))
  expect_identical(exp(log_density(top, x[1L, , drop = FALSE])), 0)
  expect_identical(exp(log_density(bottom, x[1L, , drop = FALSE])), 0)

  X <- likelihood(top) / likelihood(bottom)
  expect_equal(X(x), c(1e60, exp(X@log_f(x)[2L])), tolerance = 1e-10)

  # So a null whose worst case sits at that corner can be bounded.
  null <- null_model(
    fam,
    simplex_region(vertices = rbind(c(0.5, 0.5, 0), c(0, 1, 0), c(0, 0, 1)))
  )
  bound <- bound_sup(X, null, tol = 1e-3)
  expect_equal(bound@sup_ub, 1e60, tolerance = 1e-6)
})

test_that("a variable without a log form is still combined by value", {
  space <- count_space(4L, 2L)
  plain <- random_variable(function(x) x[, 1L], sample_space = space)
  x <- rbind(c(0, 4), c(3, 1))
  expect_identical((plain / 2)(x), c(0, 1.5))
  expect_identical((plain - 5)(x), c(-5, -2))
})
