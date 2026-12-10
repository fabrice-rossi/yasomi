# The pure R versions of the algorithms are readable references for the
# compiled code: they must give the same results.

test_that("bmu.R() matches the compiled bmu()", {
  withr::local_seed(30)
  X <- matrix(stats::runif(200), ncol = 4)
  prototypes <- matrix(stats::runif(24), ncol = 4)
  weights <- sample(3, nrow(X), replace = TRUE)
  expect_equal(bmu.R(prototypes, X), bmu(prototypes, X))
  expect_equal(bmu.R(prototypes, X, weights), bmu(prototypes, X, weights))
})

test_that("bmu.heskes.R() matches the compiled bmu.heskes()", {
  withr::local_seed(31)
  X <- matrix(stats::runif(200), ncol = 4)
  sg <- som_grid(3, 2)
  prototypes <- matrix(stats::runif(sg$size * 4), ncol = 4)
  weights <- sample(3, nrow(X), replace = TRUE)
  for (kernel in c("gaussian", "linear", "zeroone")) {
    for (normalised in c(FALSE, TRUE)) {
      nv <- neighborhood(sg, 1.5, switch(kernel,
        gaussian = kernel.gaussian,
        linear = kernel.linear,
        zeroone = kernel.zeroone
      ), normalised = normalised)
      expect_equal(
        bmu.heskes.R(prototypes, X, nv),
        bmu.heskes(prototypes, X, nv)
      )
      expect_equal(
        bmu.heskes.R(prototypes, X, nv, weights),
        bmu.heskes(prototypes, X, nv, weights)
      )
    }
  }
})

test_that("the R partial sums match the compiled ones", {
  withr::local_seed(32)
  X <- matrix(stats::runif(120), ncol = 4)
  diss <- as.matrix(stats::dist(X))^2
  cluster <- sample(5, nrow(X), replace = TRUE)
  weights <- sample(3, nrow(X), replace = TRUE)
  expect_equal(partialSums.R(cluster, 6, diss), partialSums(cluster, 6, diss))
  expect_equal(
    weightedPartialSums.R(cluster, 6, diss, weights),
    weightedPartialSums(cluster, 6, diss, weights)
  )
})

# With a neighbourhood kernel of compact support (linear, zero-one), the
# Heskes assignment and the relational algorithms often meet near ties
# (equal criteria in exact arithmetic), which the R and C code break
# differently because of rounding: the slow versions are compared on the
# Gaussian kernel only in those cases. The zero-one kernel is also left out
# with the single assignment: a radius equal to a grid distance is such a
# tie, broken differently by R-devel on Linux.
slow_cases <- data.frame(
  kernel = c("gaussian", "linear", "gaussian"),
  assignment = c("single", "single", "heskes")
)

for (i in seq_len(nrow(slow_cases))) {
  kernel <- slow_cases$kernel[i]
  assignment <- slow_cases$assignment[i]
  test_that(paste("fit_som_R() matches fit():", kernel, assignment), {
    data <- reference_data()
    grid <- reference_grids()$hex
    model <- som_model(grid,
      neighbourhood = kernel, assignment = assignment,
      algorithm = som_batch("stepwise"),
      init = reference_prototypes("numeric", grid, data)
    )
    slow <- fit_som_R(model, data$train, weights = data$weights)
    fast <- fit(model, data$train, weights = data$weights)
    expect_equal(slow$prototypes, fast$prototypes, ignore_attr = TRUE)
    expect_equal(slow$unit, fast$unit)
    # the compiled loop does not detect oscillations
    expect_equal(slow$trace[names(fast$trace)], fast$trace, ignore_attr = TRUE)
  })
}

test_that("fit_som_R() does not support the continuous mode", {
  data <- reference_data()
  expect_error(
    fit_som_R(som_model(reference_grids()$hex), data$train),
    class = "yasomi_error_unsupported"
  )
})

test_that("relationalsom.lowlevel.R() matches fit()", {
  data <- reference_data()
  grid <- reference_grids()$hex
  coefs <- reference_prototypes("relational", grid, data)
  model <- som_model(grid, algorithm = som_batch("stepwise"), init = coefs)
  fast <- fit(model, stats::dist(data$train), weights = data$weights)
  slow <- relationalsom.lowlevel.R(grid, as.matrix(stats::dist(data$train))^2,
    coefs,
    assignment = model$assignment, radii = model$radii,
    weights = data$weights, maxiter = model$algorithm$max_iter,
    kernel = kernel.gaussian, normalised = model$normalised,
    cut = model$algorithm$cut, extended = FALSE
  )
  expect_equal(slow$prototypes, fast$prototypes)
  expect_equal(slow$unit, fast$unit, ignore_attr = TRUE)
  expect_equal(slow$trace, fast$trace)
})
