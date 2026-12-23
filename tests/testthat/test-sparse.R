# The sparse adaptive weights at the chance level (#219)

# all the permutations of 1:n, one per row
all_permutations <- function(n) {
  if (n == 1) {
    return(matrix(1L, 1))
  }
  smaller <- all_permutations(n - 1)
  do.call(rbind, lapply(seq_len(n), function(i) {
    cbind(i, ifelse(smaller >= i, smaller + 1L, smaller))
  }))
}

# the sums of a matrix that the moments need
dense_sums <- function(a) {
  c(trace = sum(diag(a)), frobenius = sum(a^2), diag2 = sum(diag(a)^2))
}

# the matrix K of the between dispersion, written from its definition:
# B = sum_u N_u ||p_u - m||^2 = x' K x, with p_u = A_u x the weighted mean
# of the neighbourhood of u and m = b' x the weighted mean
dense_influence <- function(unit, weights, h) {
  influence <- h[, unit, drop = FALSE] * rep(weights, each = nrow(h))
  counts <- rowSums(influence)
  reached <- counts > 0
  a <- influence[reached, , drop = FALSE] / counts[reached]
  deviations <- sweep(a, 2, weights / sum(weights))
  crossprod(deviations * sqrt(counts[reached]))
}

# a naive SOM with sparse weights, with dense matrices
naive_sparse <- function(model, X, weights, groups = NULL, margin = 2) {
  n <- nrow(X)
  views <- groups %||% seq_len(ncol(X))
  count <- max(views)
  centred <- sweep(X, 2, colSums(weights * X) / sum(weights))
  total <- as.vector(tapply(colSums(weights * centred^2), views, sum))
  # the moments need matrices whose rows sum to zero
  y <- sweep(X, 2, colMeans(X))
  g <- lapply(seq_len(count), function(v) {
    tcrossprod(y[, views == v, drop = FALSE])
  })
  lambda <- exp(mean(log(total))) / total
  prototypes <- unname(model$init$prototypes)
  assign <- function(prototypes, lambda) {
    distances <- t(apply(X, 1, function(x) {
      colSums(lambda[views] * (t(prototypes) - x)^2)
    }))
    unit <- apply(distances, 1, which.min)
    list(
      unit = unit,
      error = sum(weights * distances[cbind(seq_len(n), unit)]) / sum(weights)
    )
  }
  errors <- double(0)
  kept <- rep(TRUE, count)
  for (radius in model$radii) {
    a <- assign(prototypes, lambda)
    errors <- c(errors, a$error)
    h <- neighborhood(model$grid, radius, kernel_gaussian, normalised = FALSE)
    influence <- h[, a$unit] * rep(weights, each = nrow(h))
    norms <- rowSums(influence)
    keep <- norms > model$algorithm$cut
    prototypes[keep, ] <- ((influence %*% X) / norms)[keep, ]
    k <- dense_influence(a$unit, weights, h)
    between <- vapply(g, function(gv) sum(k * gv), numeric(1))
    moments <- mantel_moments(
      dense_sums(k), do.call(rbind, lapply(g, dense_sums)), n
    )
    threshold <- moments[, "mean"] + margin * sqrt(moments[, "variance"])
    ratios <- between / threshold
    excess <- pmax(between - threshold, 0) / total
    if (max(excess) > 0) {
      kept <- excess > 0
      lambda <- excess / total
      lambda <- lambda / exp(mean(log(lambda[kept])))
      lambda[!kept] <- 1e-12 * max(lambda)
    }
  }
  final <- assign(prototypes, lambda)
  list(
    prototypes = prototypes, lambda = lambda[views], unit = final$unit,
    errors = c(errors, final$error), kept = kept, ratios = ratios
  )
}

sparse_data <- function() {
  withr::with_seed(23, {
    X <- cbind(
      scale(as.matrix(iris[1:4])),
      noise_1 = stats::rnorm(150), noise_2 = stats::rnorm(150)
    )
    list(X = X, weights = stats::runif(150, 0.5, 2))
  })
}

sparse_batch <- function(..., cut = 1e-7) {
  som_batch(adaptive = som_adaptive(sparse = TRUE, ...), cut = cut)
}

test_that("the moments of the between dispersions are exact", {
  n <- 6
  permutations <- all_permutations(n)
  withr::with_seed(5, {
    x <- matrix(stats::rnorm(n * 3), n)
    weights <- stats::runif(n, 0.5, 2)
    unit <- c(1, 1, 2, 4, 4, 4)
  })
  h <- neighborhood(som_grid(2, 2), 1, kernel_gaussian, normalised = FALSE)
  k <- dense_influence(unit, weights, h)
  expect_equal(unname(rowSums(k)), rep(0, n))
  # the sums of K without forming it, an empty unit included
  expect_equal(influence_sums(unit, weights, h), dense_sums(k))
  # the between dispersion of a variable is x' K x
  counts <- drop(h %*% weighted_counts(unit, weights, 4))
  means <- (h %*% weighted_unit_sums(x, unit, weights, 4)) / counts
  centre <- colSums(weights * x) / sum(weights)
  expect_equal(
    colSums(counts * sweep(means, 2, centre)^2),
    vapply(1:3, function(j) drop(x[, j] %*% k %*% x[, j]), numeric(1))
  )
  # the moments against all the permutations, for a variable, a group and
  # a dissimilarity
  views <- c(1, 2, 2)
  sums <- rbind(
    vector_view_sums(x, views),
    dissimilarity_view_sums(list(as.matrix(stats::dist(x))^2), 1)
  )
  y <- sweep(x, 2, colMeans(x))
  grams <- list(
    tcrossprod(y[, 1]), tcrossprod(y[, 2:3]), tcrossprod(y)
  )
  expect_equal(sums, do.call(rbind, lapply(grams, dense_sums)),
    ignore_attr = TRUE
  )
  moments <- mantel_moments(influence_sums(unit, weights, h), sums, n)
  for (v in seq_along(grams)) {
    values <- apply(permutations, 1, function(p) {
      sum(k * grams[[v]][p, p])
    })
    expect_equal(moments[v, "mean"], mean(values))
    expect_equal(moments[v, "variance"], mean(values^2) - mean(values)^2)
  }
})

test_that("the sparse SOM matches a naive version (#219)", {
  d <- sparse_data()
  model <- som_model(som_grid(5, 4),
    init = d$X[seq(1, 150, length.out = 20), ],
    algorithm = sparse_batch(refit = FALSE)
  )
  for (groups in list(NULL, c(1, 1, 2, 2, 3, 3))) {
    if (!is.null(groups)) {
      model <- update(model, algorithm = som_batch(
        adaptive = som_adaptive(groups, sparse = TRUE, refit = FALSE)
      ))
    }
    map <- fit(model, d$X, weights = d$weights)
    naive <- naive_sparse(model, d$X, d$weights, groups)
    expect_equal(map$variable_weights, naive$lambda, ignore_attr = TRUE)
    expect_identical(map$unit, naive$unit)
    expect_equal(map$trace$error, naive$errors)
    expect_identical(map$sparse$views$kept, naive$kept)
    expect_equal(map$sparse$views$ratio, naive$ratios)
    expect_identical(map$sparse$weights, map$variable_weights)
    expect_identical(map$sparse$trace, map$trace)
    # the noise is left out
    expect_identical(sum(map$sparse$views$kept), if (is.null(groups)) 4L else 2L)
  }
})

test_that("sparse maps do not depend on the units of the views (#219)", {
  d <- sparse_data()
  factors <- c(1, 10, 1, 0.25, 7, 3)
  rescaled <- sweep(d$X, 2, factors, "*")
  model <- som_model(som_grid(5, 4), algorithm = sparse_batch())
  map <- fit(model, d$X, weights = d$weights)
  other <- fit(model, rescaled, weights = d$weights)
  expect_identical(other$unit, map$unit)
  expect_identical(other$sparse$views$kept, map$sparse$views$kept)
  expect_equal(other$sparse$views$ratio, map$sparse$views$ratio)
  expect_equal(
    weight_shares(other)$share, weight_shares(map)$share,
    tolerance = 1e-6
  )
})

test_that("the sparse maps are refitted on the views kept (#219)", {
  d <- sparse_data()
  model <- som_model(som_grid(5, 4), algorithm = sparse_batch(refit = FALSE))
  sparse <- fit(model, d$X)
  refitted <- fit(update(model, algorithm = sparse_batch()), d$X)
  expect_identical(refitted$sparse$weights, sparse$variable_weights)
  expect_identical(refitted$sparse$trace, sparse$trace)
  expect_identical(refitted$weight_history, sparse$weight_history)
  expect_identical(refitted$sparse$views, sparse$sparse$views)
  # the views kept get their initial weights, the others the floor
  kept <- sparse$sparse$views$kept
  start <- initial_weights(total_dispersions(d$X[, kept], NULL))
  lambda <- refitted$variable_weights
  expect_equal(lambda[kept], start, ignore_attr = TRUE)
  expect_equal(lambda[!kept], rep(1e-12 * max(lambda), 2),
    ignore_attr = TRUE
  )
  # the radii decrease from the radius of the refit
  expect_equal(max(refitted$trace$radius), 1)
  linear <- update(model,
    algorithm = sparse_batch(refit_radius = 1.5), decrease = "linear"
  )
  expect_equal(max(fit(linear, d$X)$trace$radius), 1.5)
  # the refit is the map of the weighted data from the sparse prototypes
  root <- sqrt(lambda)
  from <- sweep(sparse$prototypes, 2, sqrt(sparse$variable_weights), "/")
  direct <- fit(
    som_model(som_grid(5, 4),
      max_radius = 2, init = som_init_given(sweep(from, 2, root, "*"))
    ),
    sweep(d$X, 2, root, "*")
  )
  expect_identical(refitted$unit, direct$unit)
  expect_equal(refitted$prototypes, direct$prototypes,
    ignore_attr = TRUE, tolerance = 1e-10
  )
  expect_equal(refitted$trace, direct$trace, tolerance = 1e-10)
  # the history of the prototypes is that of the refit
  history <- fit(update(model, algorithm = sparse_batch()), d$X,
    keep_history = TRUE
  )$history
  expect_identical(dim(history)[3], nrow(refitted$trace))
  # predict() and tidy() work on all the variables
  expect_identical(predict(refitted, d$X)$.unit, refitted$unit)
  expect_equal(
    as.matrix(tidy(refitted)[, colnames(d$X)]),
    sweep(refitted$prototypes, 2, root, "/"),
    ignore_attr = TRUE
  )
})

test_that("the sparse weights of groups are those of their dissimilarities (#219)", {
  d <- sparse_data()
  model <- som_model(som_grid(5, 4))
  groups <- c("sepal", "sepal", "petal", "petal", "noise", "noise")
  blocks <- list(
    noise = dist(d$X[, 5:6]), petal = dist(d$X[, 3:4]),
    sepal = dist(d$X[, 1:2])
  )
  for (refit in c(FALSE, TRUE)) {
    vector <- fit(update(model, algorithm = som_batch(
      adaptive = som_adaptive(groups, sparse = TRUE, refit = refit), cut = 0
    )), d$X, weights = d$weights)
    relational <- fit(
      update(model, algorithm = sparse_batch(refit = refit, cut = 0)),
      blocks,
      weights = d$weights
    )
    expect_identical(relational$unit, vector$unit)
    expect_identical(relational$sparse$views$kept, vector$sparse$views$kept)
    expect_equal(relational$sparse$views, vector$sparse$views)
    expect_equal(unname(relational$sparse$weights),
      unname(vector$sparse$weights[c(5, 3, 1)]),
      tolerance = 1e-8
    )
    expect_equal(relational$trace$error, vector$trace$error, tolerance = 1e-8)
  }
  # the noise has a null weight, the others those of the refit
  expect_identical(unname(relational$dissimilarity_weights[1]), 0)
  expect_equal(unname(relational$dissimilarity_weights[2:3]),
    unname(vector$variable_weights[c(3, 1)]),
    tolerance = 1e-8
  )
  # groups of dissimilarities sum their matrices
  four <- list(
    a = dist(d$X[, 1]), b = dist(d$X[, 2]), c = dist(d$X[, 3:4]),
    noise = dist(d$X[, 5:6])
  )
  grouped <- fit(update(model, algorithm = som_batch(
    adaptive = som_adaptive(c(1, 1, 2, 3), sparse = TRUE), cut = 0
  )), four, weights = d$weights)
  expect_identical(grouped$unit, relational$unit)
  expect_identical(grouped$sparse$views$kept, c(TRUE, TRUE, FALSE))
  expect_equal(grouped$sparse$views$ratio,
    relational$sparse$views$ratio[c(3, 2, 1)],
    tolerance = 1e-8
  )
})

test_that("sparse weights keep the weights when no view exceeds its threshold", {
  d <- sparse_data()
  # a constant view is never kept
  X <- cbind(d$X, constant = 1)
  map <- fit(
    som_model(som_grid(4, 3), algorithm = sparse_batch(refit = FALSE)), X
  )
  expect_false(map$sparse$views$kept[7])
  # with a large margin, no view is kept and the weights stay at the start
  high <- fit(
    som_model(som_grid(4, 3), algorithm = sparse_batch(margin = 1e6)), d$X
  )
  expect_true(all(high$sparse$views$kept))
  expect_true(all(high$sparse$views$ratio < 1))
  expect_true(all(
    sweep(high$weight_history, 2, high$weight_history[1, ]) == 0
  ))
  # with no update, the ratios are unknown
  stepwise <- som_model(som_grid(1, 2),
    steps = 1, max_radius = 2,
    algorithm = som_batch("stepwise",
      max_iter = 1,
      adaptive = som_adaptive(sparse = TRUE, refit = FALSE)
    )
  )
  map <- fit(stepwise, d$X)
  expect_identical(nrow(map$weight_history), 1L)
  expect_true(all(is.na(map$sparse$views$ratio)))
})

test_that("sparse weights are specified and checked (#219)", {
  expect_snapshot({
    som_adaptive(sparse = TRUE)
    som_adaptive(c(1, 1, 2), sparse = TRUE, margin = 3, refit_radius = 2)
    som_adaptive(sparse = TRUE, refit = FALSE)
  })
  expect_snapshot(error = TRUE, {
    som_adaptive(sparse = NA)
    som_adaptive(margin = -1)
    som_adaptive(refit = "yes")
    som_adaptive(refit_radius = 0)
    som_model(som_grid(3, 2), min_radius = 1, algorithm = sparse_batch())
    som_model(som_grid(3, 2),
      decrease = "letremy", algorithm = sparse_batch(refit_radius = 0.5)
    )
  })
  # without a refit, the radius is free
  expect_s3_class(
    som_model(som_grid(3, 2),
      min_radius = 1, algorithm = sparse_batch(refit = FALSE)
    ),
    "som_model"
  )
  # Letrémy's schedule refits from the radius 1
  d <- sparse_data()
  letremy <- fit(
    som_model(som_grid(4, 3), decrease = "letremy", algorithm = sparse_batch()),
    d$X
  )
  expect_identical(max(letremy$trace$radius), 1)
})

test_that("sparse weights warn when they start from random prototypes", {
  d <- sparse_data()
  model <- som_model(som_grid(4, 3),
    init = som_init_random(), algorithm = sparse_batch()
  )
  expect_warning(
    withr::with_seed(1, fit(model, d$X)),
    class = "yasomi_warning_random_sparse"
  )
  blocks <- list(a = dist(d$X[, 1:2]), b = dist(d$X[, 3:4]))
  expect_warning(
    withr::with_seed(1, fit(model, blocks)),
    class = "yasomi_warning_random_sparse"
  )
  expect_no_warning(fit(update(model, init = som_init_pca()), d$X))
  expect_no_warning(withr::with_seed(1, fit(
    update(model, algorithm = som_batch(adaptive = TRUE)), d$X
  )))
})

test_that("the refit of sparse weights is reported", {
  d <- sparse_data()
  model <- som_model(som_grid(4, 3), algorithm = sparse_batch())
  messages <- character()
  withCallingHandlers(
    fit(model, d$X, verbose = TRUE),
    yasomi_message_training = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_length(messages, 3)
  expect_match(messages[2], "Refit with equal weights on the 4 views kept out of 6")
  blocks <- list(a = dist(d$X[, 1:2]), noise = dist(d$X[, 5:6]))
  messages <- character()
  withCallingHandlers(
    fit(model, blocks, verbose = TRUE),
    yasomi_message_training = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_length(messages, 3)
  expect_match(messages[2], "on the 1 view kept out of 2")
})
