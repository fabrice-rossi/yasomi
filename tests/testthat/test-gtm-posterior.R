## The compiled E step of the GTM (#230): the responsibilities of
## cpp_gtm_posterior() against the R version, distance_posterior_r(), which
## does the same operations in the same order.

## Both versions call the same functions of the C library on the same
## values, and sum the rows in long double as rowSums() does: their results
## are identical where R has long doubles, compared to a few ulps
## elsewhere.
expect_same_posterior <- function(actual, expected) {
  expect_named(actual, names(expected))
  expect_identical(actual$modes, expected$modes)
  for (name in setdiff(names(expected), "modes")) {
    if (capabilities("long.double")) {
      expect_identical(actual[[name]], expected[[name]])
    } else {
      expect_equal(actual[[name]], expected[[name]], tolerance = 1e-13)
    }
  }
}

posterior_inputs <- function(n = 300, units = 40) {
  withr::local_seed(230)
  distances <- matrix(rexp(n * units, 0.2), n,
    dimnames = list(paste0("o", seq_len(n)), NULL)
  )
  ## rounding errors of the relational formula give negative values
  distances[min(5, n), min(7, units)] <- -1e-12
  x <- matrix(rnorm(n * 4), n)
  prototypes <- matrix(rnorm(units * 4), units)
  mask <- matrix(runif(n * 4) > 0.2, n) * 1
  list(
    distances = distances, x = x, prototypes = prototypes, mask = mask,
    dimensions = sample(2:4, n, replace = TRUE),
    offsets = matrix(-rexp(n * units), n), weights = runif(n),
    units = units
  )
}

test_that("the compiled E step gives the values of the R version (#230)", {
  d <- posterior_inputs()
  both <- function(...) {
    expect_same_posterior(distance_posterior(...), distance_posterior_r(...))
  }
  # Gaussian and Student noise, one dimension or one per observation
  both(d$distances, 0.7, 4, d$units)
  both(d$distances, 0.7, d$dimensions, d$units)
  both(d$distances, 0.7, 4, d$units, nu = 3.5)
  both(d$distances, 0.7, d$dimensions, d$units,
    nu = 3.5,
    offsets = d$offsets
  )
  # the distances put together from the norms and the inner products
  products <- tcrossprod(d$x, d$prototypes)
  norms <- list(rows = rowSums(d$x^2), columns = rowSums(d$prototypes^2))
  both(products, 2, 4, d$units, norms = norms)
  both(products, 2, 4, d$units, norms = norms, weights = d$weights)
  both(products, 2, 4, d$units, nu = 5, norms = norms)
  # with missing values, the norms of the prototypes depend on the
  # observation
  observed <- d$x * d$mask
  norms <- list(
    rows = rowSums(observed^2),
    columns = tcrossprod(d$mask, d$prototypes^2)
  )
  products <- tcrossprod(observed, d$prototypes)
  both(products, 2, rowSums(d$mask), d$units, norms = norms)
  both(products, 2, rowSums(d$mask), d$units,
    nu = 5, norms = norms,
    weights = d$weights
  )
  # a single observation, a single unit
  both(d$distances[1, , drop = FALSE], 0.7, 4, d$units)
  both(d$distances[, 1, drop = FALSE], 0.7, 4, 1)
})

test_that("the responsibilities are those of the definition", {
  d <- posterior_inputs(20, 6)
  posterior <- distance_posterior(d$distances, 0.7, 4, 6)
  densities <- exp(-0.7 / 2 * pmax(d$distances, 0)) *
    (0.7 / (2 * pi))^2
  expect_equal(posterior$responsibilities, densities / rowSums(densities))
  expect_equal(
    posterior$log_likelihood, log(rowSums(densities) / 6),
    ignore_attr = TRUE
  )
  expect_identical(
    posterior$modes, max.col(posterior$responsibilities, "first")
  )
  expect_null(posterior$robust)
  # the names of the observations
  expect_identical(
    rownames(posterior$responsibilities), rownames(d$distances)
  )
  expect_named(posterior$log_likelihood, rownames(d$distances))
  # the first of two equal units is the mode
  tied <- d$distances
  tied[, 4] <- tied[, 2]
  expect_false(any(distance_posterior(tied, 0.7, 4, 6)$modes == 4))
  # a missing distance gives a missing row, as in the R version
  tied[3, 5] <- NA
  missing <- distance_posterior(tied, 0.7, 4, 6)
  expect_true(all(is.na(missing$responsibilities[3, ])))
  expect_identical(missing$modes[3], NA_integer_)
  expect_identical(
    is.na(missing$responsibilities),
    is.na(distance_posterior_r(tied, 0.7, 4, 6)$responsibilities)
  )
})

test_that("the E step does not depend on the number of threads", {
  # mfuzz keeps the state of its wrappers of exp() and log1p() in static
  # variables that the threads share: under it, some of the results
  # computed in parallel are not moved, at random
  skip_if(nzchar(Sys.getenv("MFUZZ_FUZZ")), "mfuzz is not thread safe")
  d <- posterior_inputs(700, 30)
  single <- withr::with_options(
    list(yasomi.threads = 1),
    distance_posterior(d$distances, 0.7, 4, 30, nu = 3)
  )
  several <- withr::with_options(
    list(yasomi.threads = 3),
    distance_posterior(d$distances, 0.7, 4, 30, nu = 3)
  )
  expect_identical(several, single)
  # nor does a fitted GTM
  data <- gtm_data()
  model <- gtm_model(som_grid(5, 4), max_iter = 20)
  first <- withr::with_options(
    list(yasomi.threads = 1), without_coarse_warning(fit(model, data))
  )
  second <- withr::with_options(
    list(yasomi.threads = 3), without_coarse_warning(fit(model, data))
  )
  expect_identical(second$prototypes, first$prototypes)
  expect_identical(second$trace, first$trace)
  expect_identical(second$unit, first$unit)
})

test_that("the compiled E step checks the shapes of its arguments", {
  d <- posterior_inputs(10, 4)
  call <- function(..., dimension = 4, nu = NULL, offsets = NULL,
                   weights = NULL) {
    cpp_gtm_posterior(...,
      beta = 1, dimension = dimension, nu = nu, offsets = offsets,
      weights = weights
    )
  }
  expect_error(call(d$distances, 1:10, NULL), "go together")
  expect_error(call(d$distances, 1:3 + 0, 1:4 + 0), "per observation")
  expect_error(call(d$distances, 1:10 + 0, 1:3 + 0), "per unit")
  expect_error(call(d$distances, NULL, NULL, dimension = c(1, 2)), "dimension")
  expect_error(call(d$distances, NULL, NULL, nu = c(1, 2)), "degrees")
  expect_error(
    call(d$distances, NULL, NULL, offsets = d$distances), "Student"
  )
  expect_error(
    call(d$distances, NULL, NULL, nu = 3, offsets = d$distances[, 1:2]),
    "offsets"
  )
  expect_error(call(d$distances, NULL, NULL, weights = 1), "weight")
})

test_that("the search of the closest prototypes can start from a guess", {
  withr::local_seed(231)
  data <- matrix(rnorm(400), 100)
  data[sample(400, 20)] <- NA
  prototypes <- matrix(rnorm(48), 12)
  # two equal prototypes: the first one wins, whatever the guess
  prototypes[9, ] <- prototypes[2, ]
  weights <- runif(100)
  expected <- bmu(prototypes, data, weights)
  guesses <- list(
    as.integer(expected$clusters), rep(9L, 100), rep(12L, 100),
    sample(12L, 100, replace = TRUE),
    c(NA, 0L, 13L, -1L, sample(12L, 96, replace = TRUE))
  )
  for (guess in guesses) {
    expect_identical(bmu(prototypes, data, weights, start = guess), expected)
  }
  expect_false(any(expected$clusters == 9))
  expect_error(
    cpp_bmu(prototypes, data, weights, 1L, 1:3), "guess"
  )
})
