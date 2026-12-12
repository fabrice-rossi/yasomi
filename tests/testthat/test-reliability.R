## A naive version of som_reliability(): the same bootstrap samples (drawn
## with the same seed), each map fitted to the replicated observations, all
## the measures computed directly.
naive_reliability <- function(model, X, n_boot, radius, k = NULL) {
  n <- nrow(X)
  reference <- fit(model, X)
  grid_dist <- as.matrix(stats::dist(model$grid$pts))
  near <- grid_dist <= radius + 1e-8
  counts <- matrix(0, n, n)
  chance <- in_bag <- out_of_bag <- double(n_boot)
  jaccard <- NULL
  if (!is.null(k)) {
    reference_clusters <- super_cluster(reference, k = k)$cluster[reference$unit]
    jaccard <- matrix(0, n_boot, k)
  }
  for (b in seq_len(n_boot)) {
    times <- tabulate(sample.int(n, n, replace = TRUE), n)
    sample <- X[rep(seq_len(n), times), , drop = FALSE]
    map <- fit(model, X, weights = times)
    units <- predict(map, X)$.unit
    for (i in seq_len(n)) {
      for (j in seq_len(n)) {
        counts[i, j] <- counts[i, j] + near[units[i], units[j]]
      }
    }
    hits <- tabulate(units, model$grid$size) / n
    chance[b] <- sum(hits %o% hits * near)
    in_bag[b] <- quantisation_error(map, sample)
    out <- times == 0
    out_of_bag[b] <- quantisation_error(map, X[out, , drop = FALSE])
    if (!is.null(k)) {
      clusters <- super_cluster(map, k = k)$cluster[units]
      kept <- times > 0
      for (c in seq_len(k)) {
        a <- kept & reference_clusters == c
        jaccard[b, c] <- max(vapply(unique(clusters), function(d) {
          other <- kept & clusters == d
          sum(a & other) / sum(a | other)
        }, double(1)))
      }
    }
  }
  frequency <- counts / n_boot
  p <- mean(chance)
  pairs <- counts[upper.tri(counts)]
  differs <- vapply(pairs, function(x) {
    sum(stats::dbinom(0:x, n_boot, p)) <= 0.025 ||
      sum(stats::dbinom(x:n_boot, n_boot, p)) <= 0.025
  }, logical(1))
  stability <- vapply(seq_len(n), function(i) {
    neighbours <- setdiff(
      which(near[reference$unit[i], reference$unit]), i
    )
    if (length(neighbours) == 0) NA_real_ else mean(frequency[i, neighbours])
  }, double(1))
  list(
    frequency = frequency, chance = p, significant = mean(differs),
    stability = stability, in_bag = in_bag, out_of_bag = out_of_bag,
    jaccard = jaccard
  )
}

reliability_data <- function() {
  data <- reference_data()
  list(X = data$train, model = som_model(reference_grids()$hex))
}

test_that("som_reliability() matches a naive bootstrap", {
  d <- reliability_data()
  withr::local_seed(21)
  expected <- naive_reliability(d$model, d$X, n_boot = 12, radius = 1, k = 3)
  withr::local_seed(21)
  result <- som_reliability(d$model, d$X,
    n_boot = 12,
    clusters = function(map) super_cluster(map, k = 3)
  )
  expect_s3_class(result, "som_reliability")
  expect_equal(result$frequency, expected$frequency)
  expect_equal(result$chance, expected$chance)
  expect_equal(result$significant, expected$significant)
  expect_equal(result$observations$stability, expected$stability)
  expect_equal(result$errors$in_bag, expected$in_bag)
  expect_equal(result$errors$out_of_bag, expected$out_of_bag)
  expect_equal(result$jaccard, expected$jaccard)
  expect_equal(result$clusters$jaccard, colMeans(expected$jaccard))
  expect_equal(result$clusters$dissolved, colMeans(expected$jaccard < 0.5))
  expect_equal(result$reference, fit(d$model, d$X))
  expect_equal(result$observations$unit, result$reference$unit)
  ## a symmetric matrix of frequencies, with ones on the diagonal
  expect_equal(result$frequency, t(result$frequency))
  expect_equal(diag(result$frequency), rep(1, nrow(d$X)))
})

test_that("som_reliability() handles the radius and the cluster vectors", {
  d <- reliability_data()
  withr::local_seed(22)
  expected <- naive_reliability(d$model, d$X, n_boot = 8, radius = 0)
  withr::local_seed(22)
  result <- som_reliability(d$model, d$X, n_boot = 8, radius = 0)
  expect_equal(result$frequency, expected$frequency)
  expect_equal(result$observations$stability, expected$stability)
  expect_null(result$clusters)
  expect_null(result$jaccard)
  ## clusters given as vectors of labels of the units, in any order
  withr::local_seed(23)
  by_cut <- som_reliability(d$model, d$X,
    n_boot = 5,
    clusters = function(map) super_cluster(map, k = 4)
  )
  withr::local_seed(23)
  by_vector <- som_reliability(d$model, d$X,
    n_boot = 5,
    clusters = function(map) letters[5 - super_cluster(map, k = 4)$cluster]
  )
  expect_equal(by_vector$jaccard, by_cut$jaccard)
})

test_that("a super-cluster left out of a bootstrap sample has no similarity", {
  reference <- c(1, 1, 2, 2, 3)
  other <- c(1, 2, 2, 2, 1)
  expect_equal(
    best_jaccard(reference, other, c(TRUE, TRUE, TRUE, TRUE, FALSE)),
    c(1 / 2, 2 / 3, 0)
  )
})

test_that("the observations keep the names of the data", {
  d <- reliability_data()
  named <- d$X
  rownames(named) <- paste0("o", seq_len(nrow(named)))
  withr::local_seed(30)
  result <- som_reliability(d$model, named, n_boot = 2)
  expect_identical(rownames(result$observations), rownames(named))
  relational <- som_reliability(d$model, stats::dist(named), n_boot = 2)
  expect_identical(rownames(relational$observations), rownames(named))
  ## duplicated names are dropped
  rownames(named)[2] <- "o1"
  result <- som_reliability(d$model, named, n_boot = 2)
  expect_identical(rownames(result$observations), as.character(seq_len(nrow(named))))
})

test_that("som_reliability() weights the observations", {
  d <- reliability_data()
  weights <- rep(c(1, 3), length.out = nrow(d$X))
  withr::local_seed(24)
  result <- som_reliability(d$model, d$X, n_boot = 4, weights = weights)
  expect_equal(result$reference, fit(d$model, d$X, weights = weights))
  withr::local_seed(24)
  times <- tabulate(sample.int(nrow(d$X), nrow(d$X), replace = TRUE), nrow(d$X))
  map <- fit(d$model, d$X, weights = weights * times)
  out <- times == 0
  expect_equal(
    result$errors$out_of_bag[1],
    quantisation_error(map, d$X[out, ], weights = weights[out])
  )
})

test_that("som_reliability() handles relational and kernel data", {
  d <- reliability_data()
  ## the numerical SOM matches the relational and kernel ones with cut = 0
  ## and the same initial prototypes (the axes of the PCA may differ)
  d$model <- update(d$model,
    algorithm = som_batch(cut = 0), init = som_init_random()
  )
  withr::local_seed(25)
  numeric <- som_reliability(d$model, d$X, n_boot = 4)
  withr::local_seed(25)
  relational <- som_reliability(d$model, stats::dist(d$X), n_boot = 4)
  withr::local_seed(25)
  kernel <- som_reliability(d$model, as_kernel_matrix(tcrossprod(d$X)),
    n_boot = 4
  )
  expect_s3_class(relational$reference, "som_relational")
  expect_s3_class(kernel$reference, "som_kernel")
  ## the three maps coincide
  for (result in list(relational, kernel)) {
    expect_equal(result$frequency, numeric$frequency)
    expect_equal(result$errors, numeric$errors)
  }
})

test_that("som_reliability() marks samples without observation left out", {
  X <- matrix(c(0, 0.1, 5, 5.2), ncol = 1)
  model <- som_model(som_grid(2, 1))
  withr::local_seed(26)
  result <- som_reliability(model, X, n_boot = 20, verbose = TRUE)
  expect_true(anyNA(result$errors$out_of_bag))
  expect_false(anyNA(result$errors$in_bag))
  expect_false(is.na(glance(result)$out_of_bag))
  skip_if_not_installed("ggplot2")
  expect_true(all(stats::complete.cases(ggplot2::fortify(result, type = "errors"))))
})

test_that("som_reliability() checks its arguments", {
  d <- reliability_data()
  expect_snapshot(som_reliability(d$model, d$X, n_boot = 0), error = TRUE)
  expect_snapshot(som_reliability(d$model, d$X, radius = "a"), error = TRUE)
  expect_snapshot(som_reliability(d$model, d$X, clusters = 3), error = TRUE)
  expect_snapshot(
    som_reliability(d$model, d$X, n_boot = 2, clusters = function(map) 1:2),
    error = TRUE
  )
  expect_snapshot(
    som_reliability(d$model, d$X, n_boot = 2, weights = 1:3),
    error = TRUE
  )
})

test_that("the reliability is printed and summarised", {
  d <- reliability_data()
  withr::local_seed(27)
  result <- som_reliability(d$model, d$X,
    n_boot = 10,
    clusters = function(map) super_cluster(map, k = 3)
  )
  expect_snapshot(print(result))
  summary <- glance(result)
  expect_equal(nrow(summary), 1)
  expect_equal(summary$stability, mean(result$observations$stability, na.rm = TRUE))
  expect_equal(summary$jaccard, mean(result$clusters$jaccard))
  expect_equal(summary$out_of_bag, mean(result$errors$out_of_bag))
  expect_equal(summary$quantisation_error, quantisation_error(result$reference))
  withr::local_seed(27)
  plain <- som_reliability(d$model, d$X, n_boot = 3)
  expect_true(is.na(glance(plain)$jaccard))
  expect_snapshot(print(plain))
})

test_that("the displays of the reliability give their data", {
  skip_if_not_installed("ggplot2")
  d <- reliability_data()
  withr::local_seed(28)
  result <- som_reliability(d$model, d$X,
    n_boot = 6,
    clusters = function(map) super_cluster(map, k = 3)
  )
  stability <- ggplot2::fortify(result)
  hits <- ggplot2::fortify(result$reference, type = "hits")
  expect_equal(stability[names(hits)], hits)
  means <- tapply(
    result$observations$stability, result$observations$unit, mean,
    na.rm = TRUE
  )
  ## the stability of each unit, NA without observations or neighbours
  unit_stability <- rep(NA_real_, result$reference$model$grid$size)
  unit_stability[as.integer(names(means))] <- means
  unit_stability[is.nan(unit_stability)] <- NA_real_
  expect_equal(
    stability$fill[match(seq_along(unit_stability), stability$unit)],
    unit_stability
  )
  errors <- ggplot2::fortify(result, type = "errors")
  expect_named(errors, c("boot", "sample", "error"))
  expect_equal(errors$error, c(result$errors$in_bag, result$errors$out_of_bag))
  jaccard <- ggplot2::fortify(result, type = "clusters")
  expect_named(jaccard, c("boot", "super_cluster", "jaccard"))
  expect_equal(jaccard$jaccard, as.vector(result$jaccard))
  plain <- som_reliability(d$model, d$X, n_boot = 2)
  expect_snapshot(ggplot2::autoplot(plain, type = "clusters"), error = TRUE)
  expect_snapshot(ggplot2::fortify(plain, type = "map"), error = TRUE)
})

test_that("the displays of the reliability are stable", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  d <- reliability_data()
  withr::local_seed(29)
  result <- som_reliability(d$model, d$X,
    n_boot = 10,
    clusters = function(map) super_cluster(map, k = 3)
  )
  vdiffr::expect_doppelganger("reliability-stability", ggplot2::autoplot(result))
  vdiffr::expect_doppelganger(
    "reliability-errors", ggplot2::autoplot(result, type = "errors")
  )
  vdiffr::expect_doppelganger(
    "reliability-clusters", ggplot2::autoplot(result, type = "clusters")
  )
})
