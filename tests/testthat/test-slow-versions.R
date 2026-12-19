# The pure R versions of the algorithms are readable references for the
# compiled code: they must give the same results.

test_that("bmu_r() matches the compiled bmu()", {
  withr::local_seed(30)
  X <- matrix(stats::runif(200), ncol = 4)
  prototypes <- matrix(stats::runif(24), ncol = 4)
  weights <- sample(3, nrow(X), replace = TRUE)
  expect_equal(bmu_r(prototypes, X), bmu(prototypes, X))
  expect_equal(bmu_r(prototypes, X, weights), bmu(prototypes, X, weights))
})

test_that("the compiled search gives the first of the closest units (#162)", {
  # integer values: the squared distances are exact, and so are their ties
  withr::local_seed(32)
  X <- matrix(sample(0:3, 400, replace = TRUE), ncol = 4)
  prototypes <- matrix(sample(0:3, 80, replace = TRUE), ncol = 4)
  prototypes[7, ] <- prototypes[2, ]
  prototypes[15, ] <- prototypes[11, ]
  squared <- sapply(seq_len(nrow(prototypes)), function(j) {
    colSums((t(X) - prototypes[j, ])^2)
  })
  winners <- bmu(prototypes, X)
  expect_identical(winners$clusters, as.numeric(max.col(-squared, "first")))
  expect_equal(winners$error, mean(apply(squared, 1, min)))
  # a prototype of missing values is never the closest
  prototypes[1, ] <- NA
  expect_identical(
    bmu(prototypes, X)$clusters,
    as.numeric(max.col(-squared[, -1], "first") + 1)
  )
  # the training starts each search from the previous winner: on a map
  # whose collapsed units tie exactly, it still gives the first unit
  data <- reference_data()$train
  map <- fit_reference_map("numeric", kernel = "zeroone", grid = "rect")
  distances <- sapply(seq_len(nrow(map$prototypes)), function(j) {
    colSums((t(data) - map$prototypes[j, ])^2)
  })
  closest <- apply(distances, 1, min)
  expect_gt(sum(rowSums(distances == closest) > 1), 0)
  expect_identical(map$unit, predict(map, data)$.unit)
})

test_that("the variables of largest variance abandon the units first, with the same winners (#169)", {
  # integer values: the squared distances are exact, and so are their
  # ties; the variances of the columns increase, so that the partial sums
  # that abandon the units take them in the reverse order
  withr::local_seed(33)
  X <- sapply(c(1, 3, 7, 15), function(top) sample(0:top, 300, replace = TRUE))
  X[sample(length(X), 40)] <- NA
  prototypes <- sapply(c(1, 3, 7, 15), function(top) {
    sample(0:top, 40, replace = TRUE)
  })
  prototypes[9, ] <- prototypes[3, ]
  prototypes[30, ] <- prototypes[21, ]
  squared <- sapply(seq_len(nrow(prototypes)), function(j) {
    colSums((t(X) - prototypes[j, ])^2, na.rm = TRUE)
  })
  winners <- bmu(prototypes, X)
  expect_identical(winners$clusters, as.numeric(max.col(-squared, "first")))
  expect_equal(winners$error, mean(apply(squared, 1, min)))
  # the same winners with the columns in decreasing order of variance,
  # searched without reordering
  expect_identical(bmu(prototypes[, 4:1], X[, 4:1]), winners)
})

test_that("bmu_heskes_r() matches the compiled bmu_heskes()", {
  withr::local_seed(31)
  X <- matrix(stats::runif(200), ncol = 4)
  sg <- som_grid(3, 2)
  prototypes <- matrix(stats::runif(sg$size * 4), ncol = 4)
  weights <- sample(3, nrow(X), replace = TRUE)
  for (kernel in c("gaussian", "linear", "zeroone")) {
    for (normalised in c(FALSE, TRUE)) {
      nv <- neighborhood(sg, 1.5, switch(kernel,
        gaussian = kernel_gaussian,
        linear = kernel_linear,
        zeroone = kernel_zero_one
      ), normalised = normalised)
      expect_equal(
        bmu_heskes_r(prototypes, X, nv),
        bmu_heskes(prototypes, X, nv)
      )
      expect_equal(
        bmu_heskes_r(prototypes, X, nv, weights),
        bmu_heskes(prototypes, X, nv, weights)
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
  expect_equal(partial_sums_r(cluster, 6, diss), partial_sums(cluster, 6, diss))
  expect_equal(
    weighted_partial_sums_r(cluster, 6, diss, weights),
    weighted_partial_sums(cluster, 6, diss, weights)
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
  test_that(paste("fit_som_r() matches fit():", kernel, assignment), {
    data <- reference_data()
    grid <- reference_grids()$hex
    model <- som_model(grid,
      neighbourhood = kernel, assignment = assignment,
      algorithm = som_batch("stepwise"),
      init = reference_prototypes("numeric", grid, data)
    )
    slow <- fit_som_r(model, data$train, weights = data$weights)
    fast <- fit(model, data$train, weights = data$weights)
    expect_equal(slow$prototypes, fast$prototypes, ignore_attr = TRUE)
    expect_equal(slow$unit, fast$unit)
    # the compiled loop does not detect oscillations
    expect_equal(slow$trace[names(fast$trace)], fast$trace, ignore_attr = TRUE)
  })
}

test_that("fit_som_r() does not support the continuous mode", {
  data <- reference_data()
  expect_error(
    fit_som_r(som_model(reference_grids()$hex), data$train),
    class = "yasomi_error_unsupported"
  )
})

test_that("fit_som_r() matches fit() when the last radius ends unstable", {
  data <- reference_data()
  grid <- reference_grids()$hex
  model <- som_model(grid,
    steps = 4, algorithm = som_batch("stepwise", max_iter = 2),
    init = reference_prototypes("numeric", grid, data)
  )
  slow <- fit_som_r(model, data$train)
  fast <- fit(model, data$train)
  # the final assignment
  expect_true(is.na(fast$trace$iteration[nrow(fast$trace)]))
  expect_equal(slow$prototypes, fast$prototypes, ignore_attr = TRUE)
  expect_equal(slow$unit, fast$unit)
  expect_equal(slow$trace[names(fast$trace)], fast$trace, ignore_attr = TRUE)
})

#' Run the R reference loop of the relational or kernel SOM
#'
#' @param type `"relational"` or `"kernel"`.
#' @param model a SOM specification.
#' @param data the data, as given to `fit()`.
#' @param prototypes the initial prototypes.
#' @param weights the weights of the observations, or `NULL`.
#' @returns The result of `relational_som_r()` or `kernel_som_r()`.
#' @noRd
slow_loop <- function(type, model, data, prototypes, weights) {
  args <- list(model$grid,
    if (type == "relational") as.matrix(data)^2 else data,
    prototypes,
    assignment = model$assignment, radii = model$radii, weights = weights,
    maxiter = model$algorithm$max_iter, kernel = kernel_gaussian,
    normalised = model$normalised, cut = model$algorithm$cut
  )
  do.call(if (type == "relational") relational_som_r else kernel_som_r, args)
}

# the short annealing ends with an unstable partition (a final assignment)
slow_annealings <- list(
  default = list(steps = NULL, max_iter = NULL),
  short = list(steps = 4, max_iter = 2)
)

for (type in c("relational", "kernel")) {
  for (annealing in names(slow_annealings)) {
    for (weighted in c(FALSE, TRUE)) {
      test_that(paste(
        "the R reference loop matches fit():", type, annealing,
        ifelse(weighted, "weighted", "unweighted")
      ), {
        data <- reference_data()
        grid <- reference_grids()$hex
        typed <- reference_typed_data(type, data)
        coefs <- reference_prototypes(type, grid, data)
        schedule <- slow_annealings[[annealing]]
        model <- som_model(grid,
          steps = schedule$steps,
          algorithm = som_batch("stepwise", max_iter = schedule$max_iter),
          init = coefs
        )
        weights <- if (weighted) data$weights
        fast <- fit(model, typed, weights = weights)
        slow <- slow_loop(type, model, typed, coefs, weights)
        expect_equal(slow$prototypes, fast$prototypes)
        expect_equal(slow$unit, fast$unit, ignore_attr = TRUE)
        expect_equal(slow$trace, fast$trace)
      })
    }
  }
}

test_that("relational_som_r() matches fit() from a PCA initialisation", {
  data <- reference_data()
  grid <- reference_grids()$hex
  D <- stats::dist(data$train)
  model <- som_model(grid, algorithm = som_batch("stepwise"))
  # coefficients over the centred observations, completed to sum to one
  init <- compute_init(som_init_pca(), D, grid, NULL)
  fast <- fit(model, D)
  slow <- slow_loop("relational", model, D, init$prototypes, NULL)
  expect_equal(slow$prototypes, fast$prototypes)
  expect_equal(slow$unit, fast$unit, ignore_attr = TRUE)
  expect_equal(slow$trace, fast$trace)
})

test_that("the R reference loops support the single assignment only", {
  data <- reference_data()
  grid <- reference_grids()$hex
  model <- som_model(grid, assignment = "heskes")
  for (type in c("relational", "kernel")) {
    expect_error(
      slow_loop(
        type, model, reference_typed_data(type, data),
        reference_prototypes(type, grid, data), NULL
      ),
      class = "yasomi_error_unsupported"
    )
  }
})

test_that("the R neighbourhood kernels accept vectors and matrices", {
  distances <- c(0, 1, 3, 4)
  expect_equal(kernel_linear(2, distances), c(1, 2 / 3, 0, 0))
  expect_equal(
    kernel_linear(2, matrix(distances, 2)),
    matrix(c(1, 2 / 3, 0, 0), 2)
  )
})
