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
  test_that(paste("batchsom_R() matches batchsom():", kernel, assignment), {
    data <- reference_data()
    grid <- reference_grids()$hex
    prototypes <- reference_prototypes("numeric", grid, data)
    args <- list(data$train, grid,
      prototypes = prototypes, mode = "stepwise",
      kernel = kernel, assignment = assignment, weights = data$weights
    )
    slow <- do.call(batchsom_R, args)
    fast <- do.call(batchsom, args)
    expect_equal(slow$prototypes, fast$prototypes, ignore_attr = TRUE)
    expect_equal(slow$classif, fast$classif)
    expect_equal(slow$errors, fast$errors)
  })
}

test_that("batchsom_R() does not support the continuous mode", {
  data <- reference_data()
  expect_error(
    batchsom_R(data$train, reference_grids()$hex, mode = "continuous"),
    class = "yasomi_error_unsupported"
  )
})

test_that("relationalsom.lowlevel.R() matches batchsom()", {
  data <- reference_data()
  grid <- reference_grids()$hex
  coefs <- reference_prototypes("relational", grid, data)
  fast <- batchsom(stats::dist(data$train), grid,
    prototypes = coefs, mode = "stepwise", kernel = "gaussian",
    weights = data$weights
  )
  control <- fast$control
  slow <- relationalsom.lowlevel.R(grid, as.matrix(stats::dist(data$train))^2,
    coefs,
    assignment = control$assignment, radii = control$radii,
    weights = data$weights, maxiter = control$max.iter,
    kernel = kernel.gaussian, normalised = control$normalised,
    cut = control$cut, verbose = FALSE, extended = FALSE
  )
  expect_equal(slow$prototypes, fast$prototypes)
  expect_equal(slow$classif, fast$classif, ignore_attr = TRUE)
  expect_equal(slow$errors, fast$errors)
})
