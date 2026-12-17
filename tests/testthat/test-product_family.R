# R/product_family.R: independent observations from several families.

test_that("a product's density is the product of its factors' densities", {
  fam <- product_family(binomial_family(5L), poisson_family(2), gamma_family(3))
  x <- rbind(c(2, 0, 0.5), c(5, 7, 4))
  theta <- c(0.6, 1.2, 0.8)
  expect_equal(
    as.numeric(log_density(fam(theta), x)),
    dbinom(x[, 1], 5, 0.6, log = TRUE) +
      dpois(x[, 2], 2.4, log = TRUE) +
      dgamma(x[, 3], 3, 0.8, log = TRUE)
  )
  expect_identical(space_dim(fam@sample_space), 3L)
  expect_identical(space_dim(fam@parameter_space), 3L)
  # The binomial's natural parameter has two coordinates.
  expect_identical(space_dim(fam@natural_domain), 4L)
})

test_that("a product's score and Jacobian are its factors' side by side", {
  one <- binomial_family(5L)
  two <- poisson_family(2)
  fam <- product_family(one, two)
  x <- rbind(c(2, 0), c(5, 7))
  expect_equal(
    score(fam, c(0.6, 1.2), x),
    cbind(
      score(one, 0.6, x[, 1, drop = FALSE]),
      score(two, 1.2, x[, 2, drop = FALSE])
    )
  )
  expect_identical(dim(fam@charts$product$jacobian(c(0.6, 1.2))), c(3L, 2L))
})

test_that("a product's spaces are the products of its factors' spaces", {
  fam <- product_family(binomial_family(5L), gamma_family(3))
  expect_true(contains(fam@parameter_space, c(0.5, 2)))
  expect_false(contains(fam@parameter_space, c(1.5, 2)))
  expect_false(contains(fam@parameter_space, c(0.5, -1)))
  expect_false(is_finite_space(fam@sample_space))
  finite <- product_family(binomial_family(2L), binomial_family(3L))
  expect_identical(nrow(enumerate_space(finite@sample_space)), 12L)
})

test_that("a product samples each factor", {
  set.seed(1)
  fam <- product_family(binomial_family(5L), gamma_family(3))
  x <- draw(fam(c(0.6, 2)), 4000L)
  expect_equal(colMeans(x), c(3, 1.5), tolerance = 0.05)
})

test_that("a product takes its factors as a list, and only families", {
  factors <- list(binomial_family(2L), binomial_family(3L))
  expect_identical(
    product_family(factors)@sample_space,
    product_family(factors[[1L]], factors[[2L]])@sample_space
  )
  expect_error(product_family(), "exponential families")
  expect_error(product_family(1), "exponential families")
})

test_that("two binomials under `p_1 <= p_2` project onto the pooled member", {
  # The alternative has `p_1 > p_2`; the closest null member has both equal to
  # the pooled proportion, and it is the projection when its gap is zero.
  fam <- product_family(binomial_family(10L), binomial_family(15L))
  null <- null_model(
    fam,
    h_region(
      a = rbind(c(1, -1), -diag(nrow = 2), diag(nrow = 2)),
      b = c(0, 0, 0, 1, 1)
    )
  )
  expect_no_warning(fit <- ripr(fam(c(0.6, 0.3)), null))
  pooled <- (10 * 0.6 + 15 * 0.3) / 25
  expect_equal(atoms(fit@W0), matrix(pooled, 1L, 2L), tolerance = 1e-6)
  expect_lt(abs(fit@gap_final), 1e-8)
})

test_that("a product of gammas fits by Gauss-Laguerre, stably in the nodes", {
  fam <- product_family(gamma_family(3), gamma_family(3))
  null <- null_model(
    fam,
    h_region(
      a = rbind(c(1, -1), -diag(nrow = 2), diag(nrow = 2)),
      b = c(0, -1.2, -1.2, 4, 4)
    )
  )
  coarse <- ripr(fam(c(2, 1)), null, engine = gl_engine(30L))
  fine <- ripr(fam(c(2, 1)), null, engine = gl_engine(60L))
  expect_lt(abs(coarse@gap_final), 1e-8)
  expect_equal(coarse@kl, fine@kl, tolerance = 1e-8)
})
