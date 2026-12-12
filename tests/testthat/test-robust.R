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
    absolute = function(u) 1 / pmax(u, 1e-8)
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
  model <- som_model(som_grid(3, 2), algorithm = som_batch(robust = "huber"))
  expect_snapshot(fit(model, dist(iris[1:10, 1:4])), error = TRUE)
  expect_snapshot(fit(model, as_kernel_matrix(dist(iris[1:10, 1:4]))),
    error = TRUE
  )
})
