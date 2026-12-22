weighted_median <- function(x, w) {
  order <- order(x)
  x[order][which(cumsum(w[order]) >= sum(w) / 2)[1]]
}

# Naive robust batch SOM (continuous annealing, Gaussian kernel, single
# assignment rule)
naive_robust <- function(model, X, weights = NULL) {
  algorithm <- model$algorithm
  n <- nrow(X)
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  c <- algorithm$tuning
  rho <- switch(algorithm$robust,
    huber = function(u) ifelse(u <= c, 1, c / u),
    bisquare = function(u) ifelse(u < c, (1 - (u / c)^2)^2, 0),
    absolute = function(u) 1 / pmax(u, 1e-3)
  )
  prototypes <- unname(model$init$prototypes)
  reweight <- function(prototypes) {
    distances <- t(apply(X, 1, function(x) colSums((t(prototypes) - x)^2)))
    unit <- apply(distances, 1, which.min)
    residual <- sqrt(distances[cbind(seq_len(n), unit)])
    scale <- weighted_median(residual, weights)
    list(unit = unit, robust = rho(residual / scale))
  }
  for (radius in model$radii) {
    current <- reweight(prototypes)
    h <- neighborhood(model$grid, radius, kernel_gaussian, normalised = FALSE)
    influence <- h[, current$unit] *
      rep(weights * current$robust, each = nrow(h))
    norms <- rowSums(influence)
    updated <- (influence %*% X) / norms
    prototypes[norms > model$algorithm$cut, ] <-
      updated[norms > model$algorithm$cut, ]
  }
  final <- reweight(prototypes)
  list(prototypes = prototypes, unit = final$unit, robust = final$robust)
}

robust_data <- function() {
  X <- scale(as.matrix(iris[1:4]))
  outliers <- matrix(c(8, 8, 8, 8, -8, 8, -8, 8), 2, byrow = TRUE)
  list(
    X = rbind(X, outliers),
    init = withr::with_seed(81, X[sample(nrow(X), 20), ]),
    weights = withr::with_seed(82, stats::runif(nrow(X) + 2, 0.5, 2))
  )
}

test_that("the robust batch SOM reweights the observations (#63)", {
  d <- robust_data()
  grid <- som_grid(5, 4)
  for (robust in c("huber", "bisquare", "absolute")) {
    model <- som_model(grid,
      init = d$init, algorithm = som_batch(robust = robust)
    )
    for (weights in list(NULL, d$weights)) {
      map <- fit(model, d$X, weights = weights)
      naive <- naive_robust(model, d$X, weights)
      expect_equal(map$prototypes, naive$prototypes, ignore_attr = TRUE)
      expect_equal(map$unit, naive$unit)
      expect_equal(map$robust_weights, naive$robust)
    }
    # the outliers have low weights
    expect_true(all(tail(map$robust_weights, 2) < 0.1))
  }
  # with Heskes' rule, the weights come from the distances to the
  # prototypes of the units, which the final assignment gives as usual
  model <- som_model(grid,
    init = d$init, assignment = "heskes",
    algorithm = som_batch(robust = "huber")
  )
  map <- fit(model, d$X)
  residual <- sqrt(rowSums((d$X - map$prototypes[map$unit, ])^2))
  u <- residual / weighted_median(residual, rep(1, nrow(d$X)))
  expect_equal(map$robust_weights, ifelse(u <= 2, 1, 2 / u))
  expect_true(all(tail(map$robust_weights, 2) < 0.1))
  huge <- update(model, algorithm = som_batch(robust = "huber", tuning = 1e300))
  expect_identical(
    fit(huge, d$X)$prototypes,
    fit(update(model, algorithm = som_batch()), d$X)$prototypes
  )
})

test_that("the robust updates reduce to the batch SOM without outliers", {
  d <- robust_data()
  model <- som_model(som_grid(5, 4), init = d$init)
  plain <- fit(model, d$X)
  expect_null(plain$robust_weights)
  huge <- update(model, algorithm = som_batch(robust = "huber", tuning = 1e300))
  expect_identical(fit(huge, d$X)$prototypes, plain$prototypes)
  # the stepwise annealing, with missing values and the threads
  stepwise <- update(model,
    algorithm = som_batch("stepwise", robust = "bisquare")
  )
  incomplete <- d$X
  incomplete[c(1, 10, 100), 2] <- NA
  map <- fit(stepwise, incomplete)
  expect_length(map$robust_weights, nrow(d$X))
  withr::with_options(
    list(yasomi.threads = 2),
    expect_identical(fit(stepwise, incomplete), map)
  )
})

test_that("the robust updates are described and checked", {
  expect_snapshot({
    som_batch(robust = "huber")
    som_batch("stepwise", robust = "bisquare", tuning = 5)
    som_batch(robust = "absolute")
    som_model(som_grid(3, 2), algorithm = som_batch(robust = "huber"))
  })
  expect_identical(
    tune_label(som_batch(robust = "huber")),
    "batch (continuous, huber)"
  )
  expect_snapshot(som_batch(robust = "huber", tuning = -1), error = TRUE)
})

test_that("robust relational and kernel maps match the vector map (#63)", {
  d <- robust_data()
  n <- nrow(d$X)
  grid <- som_grid(5, 4)
  rows <- withr::with_seed(81, sample(n, 20))
  coefficients <- selection_matrix(rows, n)
  for (annealing in c("continuous", "stepwise")) {
    for (robust in c("huber", "bisquare", "absolute")) {
      algorithm <- som_batch(annealing, robust = robust, cut = 0)
      for (weights in list(NULL, d$weights)) {
        vector <- fit(
          som_model(grid, init = d$X[rows, ], algorithm = algorithm), d$X,
          weights = weights
        )
        relational <- fit(
          som_model(grid, init = coefficients, algorithm = algorithm),
          dist(d$X),
          weights = weights
        )
        kernel <- fit(
          som_model(grid, init = coefficients, algorithm = algorithm),
          as_kernel_matrix(tcrossprod(d$X)),
          weights = weights
        )
        for (map in list(relational, kernel)) {
          expect_identical(map$unit, vector$unit)
          expect_equal(map$prototypes %*% d$X, vector$prototypes,
            ignore_attr = TRUE
          )
          expect_equal(map$robust_weights, vector$robust_weights)
          expect_equal(map$trace$error, vector$trace$error)
          expect_identical(map$trace$stable, vector$trace$stable)
        }
      }
    }
  }
  # the outliers have low weights in the kernel space
  expect_true(all(tail(kernel$robust_weights, 2) < 0.1))
  # without robust updates, the maps have no robust weights
  plain <- fit(som_model(grid, init = coefficients), dist(d$X))
  expect_null(plain$robust_weights)
})

test_that("robust relational maps handle dissimilarities that are not Euclidean", {
  d <- robust_data()
  manhattan <- dist(d$X, method = "manhattan")
  model <- som_model(som_grid(4, 3),
    algorithm = som_batch(robust = "absolute")
  )
  # the negative squared distances count as zero, with a single warning
  expect_warning(
    map <- fit(model, manhattan),
    class = "yasomi_warning_negative"
  )
  expect_true(all(is.finite(map$robust_weights)))
  expect_true(all(map$robust_weights > 0))
  expect_true(all(tail(map$robust_weights, 2) < 0.2))
  # robust weights of squared distances below zero are those of zero
  control <- list(robust.int = 3, tuning = NA_real_)
  expect_identical(
    robust_update(c(-1, 0, 1, 4), NULL, control),
    robust_update(c(0, 0, 1, 4), NULL, control)
  )
  expect_null(robust_update(1:3, NULL, list(robust.int = 0)))
  expect_snapshot(cpp_robust_weights(1, 1, 4L, 1), error = TRUE)
})
