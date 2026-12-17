#' @include family.R families.R space.R polyhedron_region.R
NULL

#' The product of polyhedra, as a polyhedron of the stacked coordinates
#' @keywords internal
#' @noRd
product_region <- function(regions) {
  widths <- vapply(regions, space_dim, integer(1))
  blocks <- column_blocks(widths)
  a <- do.call(
    rbind,
    Map(
      function(region, cols) {
        f <- region@facets
        out <- matrix(0, nrow = nrow(f$a), ncol = sum(widths))
        out[, cols] <- f$a
        out
      },
      regions,
      blocks
    )
  )
  polyhedron_region(
    .hv = hv_fill(
      h = list(
        a = a,
        b = unlist(lapply(regions, function(r) r@facets$b)),
        eq = as.logical(unlist(lapply(regions, function(r) r@facets$eq)))
      )
    )
  )
}


#' Apply each factor's function to its block of columns
#' @keywords internal
#' @noRd
by_block <- function(fs, blocks, m) {
  Map(function(f, cols) f(m[, cols, drop = FALSE]), fs, blocks)
}


#' A matrix with the given blocks on its diagonal
#' @keywords internal
#' @noRd
block_diag <- function(blocks) {
  out <- matrix(
    0,
    nrow = sum(vapply(blocks, nrow, integer(1))),
    ncol = sum(vapply(blocks, ncol, integer(1)))
  )
  i <- 0L
  j <- 0L
  for (b in blocks) {
    out[i + seq_len(nrow(b)), j + seq_len(ncol(b))] <- b
    i <- i + nrow(b)
    j <- j + ncol(b)
  }
  out
}


#' Product of exponential families
#'
#' Independent observations, one from each factor. Outcomes, parameters and
#' natural parameters are the factors' side by side, in order, so a null on the
#' product is a polyhedron of the stacked parameters: `h_region(a = matrix(c(1,
#' -1), 1), b = 0)` is the null that the first of two parameters is at most
#' the second. The one chart, `product`, is the factors' working charts.
#'
#' The product is exactly enumerable when every factor is. Otherwise integrate
#' with [truncated_engine()] for counts, [gl_engine()] for gamma factors, or
#' [mc_engine()].
#' @param ... The [exponential_family] factors, or one list of them.
#' @return An [exponential_family], with the factors in `params$factors`.
#' @examples
#' # Two binomial samples, with the null that the first succeeds less often.
#' fam <- product_family(binomial_family(5L), binomial_family(8L))
#' null <- null_model(
#'   fam,
#'   h_region(a = rbind(c(1, -1), -diag(2), diag(2)), b = c(0, 0, 0, 1, 1))
#' )
#' fit <- ripr(fam(c(0.6, 0.3)), null)
#' fit@kl
#' @export
product_family <- function(...) {
  factors <- list(...)
  if (length(factors) == 1L && is.list(factors[[1L]])) {
    factors <- factors[[1L]]
  }
  if (
    length(factors) == 0L ||
      !all(vapply(factors, S7_inherits, logical(1), class = exponential_family))
  ) {
    stop("`...` must be one or more exponential families.", call. = FALSE)
  }
  factors <- unname(factors)
  field <- function(name) lapply(factors, function(f) S7::prop(f, name))
  working <- lapply(factors, function(f) f@charts[[f@chart]])
  chart_field <- function(name) lapply(working, `[[`, name)
  dims <- function(spaces) vapply(spaces, space_dim, integer(1))

  x_blocks <- column_blocks(dims(field("sample_space")))
  eta_blocks <- column_blocks(dims(field("natural_domain")))
  theta_blocks <- column_blocks(dims(field("parameter_space")))
  bind <- function(fs, blocks) {
    function(m) do.call(cbind, by_block(fs, blocks, m))
  }
  total <- function(fs, blocks) {
    function(m) Reduce(`+`, by_block(fs, blocks, m))
  }

  exponential_family(
    name = "product",
    params = list(factors = factors),
    sample_space = product_space(field("sample_space")),
    statistic = bind(field("statistic"), x_blocks),
    log_base = total(field("log_base"), x_blocks),
    log_partition = total(field("log_partition"), eta_blocks),
    mean = bind(field("mean"), eta_blocks),
    natural_domain = product_region(field("natural_domain")),
    draw = bind(field("draw"), eta_blocks),
    charts = list(
      product = family_chart(
        to_natural = bind(chart_field("to_natural"), theta_blocks),
        from_natural = bind(chart_field("from_natural"), eta_blocks),
        jacobian = function(theta) {
          block_diag(Map(
            function(j, cols) j(theta[cols]),
            chart_field("jacobian"),
            theta_blocks
          ))
        },
        space = product_region(field("parameter_space"))
      )
    )
  )
}
