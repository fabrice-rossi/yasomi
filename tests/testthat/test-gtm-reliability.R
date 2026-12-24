## The reliability of a GTM by bootstrap (#230), against a naive version:
## the same samples (drawn with the same seed), the observations placed at
## their posterior means, every pair compared directly.

## The distance between two posterior means: Euclidean between the nearest
## copies of a flat grid, along the great circle of a sphere.
naive_mean_distances <- function(map, data) {
  grid <- map$model$grid
  n <- nrow(data)
  distances <- matrix(0, n, n)
  if (is_sphere(grid)) {
    directions <- sphere_means(grid, responsibilities(map, data))
    for (i in seq_len(n)) {
      for (j in seq_len(n)) {
        cosine <- min(1, max(-1, sum(directions[i, ] * directions[j, ])))
        distances[i, j] <- acos(cosine) * grid$diam / pi
      }
    }
    return(distances)
  }
  means <- as.matrix(posterior_means(map, data))
  shifts <- grid_shifts(grid)
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      copies <- sweep(shifts, 2, means[j, ], "+")
      distances[i, j] <- min(sqrt(colSums((t(copies) - means[i, ])^2)))
    }
  }
  distances
}

naive_gtm_reliability <- function(model, data, n_boot, radius, k = NULL) {
  n <- nrow(data)
  fit_quietly <- function(...) suppressWarnings(fit(model, data, ...))
  reference <- fit_quietly()
  near <- function(map) naive_mean_distances(map, data) <= radius + 1e-8
  groups <- function(map) {
    max.col(responsibilities(super_cluster(map, k = k)), "first")
  }
  counts <- matrix(0, n, n)
  chance <- double(n_boot)
  in_bag <- out_of_bag <- matrix(NA_real_, n_boot, 2,
    dimnames = list(NULL, c("log_likelihood", "quantisation_error"))
  )
  jaccard <- NULL
  if (!is.null(k)) {
    reference_groups <- groups(reference)
    jaccard <- matrix(0, n_boot, k)
  }
  for (b in seq_len(n_boot)) {
    times <- tabulate(sample.int(n, n, replace = TRUE), n)
    sample <- data[rep(seq_len(n), times), , drop = FALSE]
    out <- data[times == 0, , drop = FALSE]
    map <- fit_quietly(weights = times)
    neighbours <- near(map)
    counts <- counts + neighbours
    chance[b] <- mean(neighbours)
    in_bag[b, ] <- c(
      as.numeric(logLik(map, new_data = sample)) / nrow(sample),
      quantisation_error(map, sample)
    )
    out_of_bag[b, ] <- c(
      as.numeric(logLik(map, new_data = out)) / nrow(out),
      quantisation_error(map, out)
    )
    if (!is.null(k)) {
      clusters <- groups(map)
      kept <- times > 0
      for (c in seq_len(k)) {
        a <- kept & reference_groups == c
        jaccard[b, c] <- max(vapply(unique(clusters), function(d) {
          other <- kept & clusters == d
          sum(a & other) / sum(a | other)
        }, double(1)))
      }
    }
  }
  frequency <- counts / n_boot
  reference_near <- near(reference)
  stability <- vapply(seq_len(n), function(i) {
    neighbours <- setdiff(which(reference_near[i, ]), i)
    if (length(neighbours) == 0) NA_real_ else mean(frequency[i, neighbours])
  }, double(1))
  list(
    frequency = frequency, chance = mean(chance), stability = stability,
    in_bag = in_bag, out_of_bag = out_of_bag, jaccard = jaccard
  )
}

gtm_reliability_of <- function(grid, n_boot = 6, seed = 232, ...) {
  data <- gtm_data()
  model <- gtm_model(grid, max_iter = 15)
  result <- withr::with_seed(
    seed,
    suppressWarnings(som_reliability(model, data, n_boot = n_boot, ...))
  )
  list(data = data, model = model, result = result, seed = seed)
}

test_that("the reliability of a GTM matches a naive bootstrap (#230)", {
  grids <- gtm_grids()[c("hexagonal", "torus", "sphere")]
  for (name in names(grids)) {
    grid <- grids[[name]]
    d <- gtm_reliability_of(grid,
      clusters = function(map) super_cluster(map, k = 3)
    )
    result <- d$result
    radius <- grid$diam / 10
    expected <- withr::with_seed(
      d$seed, naive_gtm_reliability(d$model, d$data, 6, radius, k = 3)
    )
    expect_s3_class(
      result, c("gtm_reliability", "som_reliability"),
      exact = TRUE
    )
    expect_equal(result$radius, radius)
    expect_equal(result$frequency, expected$frequency, info = name)
    expect_equal(result$chance, expected$chance, info = name)
    expect_equal(
      result$observations$stability, expected$stability,
      info = name
    )
    for (m in colnames(expected$in_bag)) {
      errors <- result$errors[result$errors$measure == m, ]
      expect_equal(errors$in_bag, expected$in_bag[, m], info = name)
      expect_equal(errors$out_of_bag, expected$out_of_bag[, m], info = name)
    }
    expect_equal(result$jaccard, expected$jaccard, info = name)
    expect_identical(result$observations$unit, result$reference$unit)
    expect_equal(diag(result$frequency), rep(1, nrow(d$data)))
  }
})

test_that("the reliability of a GTM takes a radius, measures and weights", {
  grid <- som_grid(5, 4)
  wide <- gtm_reliability_of(grid, radius = 2)$result
  narrow <- gtm_reliability_of(grid, radius = 0.5)$result
  expect_identical(wide$radius, 2)
  expect_gt(wide$chance, narrow$chance)
  expect_true(all(wide$frequency >= narrow$frequency))
  # the measures asked, the topographic errors among them
  measured <- gtm_reliability_of(grid,
    n_boot = 3,
    measures = c("topographic_error", "kaski_lagus_error", "log_likelihood")
  )$result
  expect_setequal(
    measured$errors$measure,
    c("topographic_error", "kaski_lagus_error", "log_likelihood")
  )
  expect_false(anyNA(measured$errors$in_bag))
  glanced <- glance(measured)
  expect_true(is.na(glanced$quantisation_error))
  expect_equal(
    glanced$log_likelihood,
    as.numeric(logLik(measured$reference)) / 50
  )
  expect_lt(glanced$log_likelihood_out_of_bag, glanced$log_likelihood_in_bag)
  # weights of 1 change nothing; observations of weight 0 are left out of
  # every fit, and of the pairs that are neighbours by chance
  d <- gtm_reliability_of(grid, n_boot = 3)
  unit <- withr::with_seed(d$seed, suppressWarnings(
    som_reliability(d$model, d$data, n_boot = 3, weights = rep(1, 50))
  ))
  expect_equal(unit$frequency, d$result$frequency)
  expect_equal(unit$chance, d$result$chance)
  expect_equal(unit$errors, d$result$errors)
  weights <- rep(c(1, 0), c(40, 10))
  partial <- withr::with_seed(d$seed, suppressWarnings(
    som_reliability(d$model, d$data, n_boot = 3, weights = weights)
  ))
  expect_equal(
    partial$reference$prototypes,
    suppressWarnings(fit(d$model, d$data[1:40, ]))$prototypes
  )
  expect_identical(dim(partial$frequency), c(50L, 50L))
  # the observations left out have neighbours on some maps, so that the
  # chance of the pairs of positive weight differs from that of all pairs
  expect_false(isTRUE(all.equal(
    partial$chance, mean(partial$frequency)
  )))
  # the names of the observations
  named <- d$data
  rownames(named) <- paste0("flower", seq_len(50))
  result <- suppressWarnings(som_reliability(d$model, named, n_boot = 2))
  expect_identical(rownames(result$observations), rownames(named))
})

test_that("the reliability of a GTM handles dissimilarities", {
  data <- gtm_data()
  model <- gtm_model(som_grid(5, 4), max_iter = 15)
  vectors <- withr::with_seed(
    3, suppressWarnings(som_reliability(model, data, n_boot = 3))
  )
  relational <- withr::with_seed(
    3, suppressWarnings(som_reliability(model, dist(data), n_boot = 3))
  )
  expect_equal(relational$frequency, vectors$frequency)
  expect_equal(relational$errors, vectors$errors, tolerance = 1e-6)
})

test_that("a sample of a GTM without observation left out is marked", {
  # five observations: some samples hold them all
  data <- cbind(c(0, 0.1, 5, 5.2, 2.4), c(1, 0.8, -1, -1.3, 0.2))
  model <- gtm_model(som_grid(3, 2), max_iter = 10)
  withr::local_seed(3)
  result <- suppressWarnings(suppressMessages(
    som_reliability(model, data, n_boot = 25, verbose = TRUE)
  ))
  expect_true(anyNA(result$errors$out_of_bag))
  expect_false(anyNA(result$errors$in_bag))
  expect_false(is.na(glance(result)$log_likelihood_out_of_bag))
})

test_that("the reliability of a GTM checks its arguments", {
  data <- gtm_data()
  model <- gtm_model(som_grid(5, 4), max_iter = 5)
  expect_error(som_reliability(model, data, n_boot = 0))
  expect_error(som_reliability(model, data, n_boot = 2, radius = "a"))
  expect_error(som_reliability(model, data, n_boot = 2, diagonals = NA))
  expect_error(som_reliability(model, data, n_boot = 2, weights = 1:3))
  expect_error(
    som_reliability(model, data, n_boot = 2, measures = "distortion")
  )
  expect_error(
    som_reliability(model, data, n_boot = 2, clusters = 3),
    "must be a function"
  )
})

test_that("the reliability of a GTM is printed and drawn", {
  skip_on_cran()
  d <- gtm_reliability_of(som_grid(5, 4, topology = "hexagonal"),
    clusters = function(map) super_cluster(map, k = 2)
  )
  result <- d$result
  printed <- cli::ansi_strip(format(result))
  expect_match(printed, "generative topographic mapping", all = FALSE)
  expect_match(printed, "posterior means at most", all = FALSE)
  expect_match(printed, "Log-likelihood", all = FALSE)
  expect_output(print(result), "Stability of the super-clusters")
  expect_named(
    glance(result)[1:8],
    c(
      "n_boot", "radius", "chance", "significant", "stability",
      "log_likelihood", "log_likelihood_in_bag", "log_likelihood_out_of_bag"
    )
  )
  skip_if_not_installed("ggplot2")
  # the posterior means of the reference map, coloured by the stability
  stability <- ggplot2::fortify(result)
  means <- posterior_means(result$reference)
  expect_equal(stability$x, means$x)
  expect_equal(stability$y, means$y)
  expect_equal(stability$colour, result$observations$stability)
  errors <- ggplot2::fortify(result, type = "errors")
  expect_identical(
    levels(errors$measure), c("log-likelihood", "quantisation error")
  )
  expect_s3_class(ggplot2::autoplot(result), "ggplot")
  expect_s3_class(ggplot2::autoplot(result, type = "errors"), "ggplot")
  expect_s3_class(ggplot2::autoplot(result, type = "clusters"), "ggplot")
  skip_if_not_installed("vdiffr")
  ## isoband starts the polygons of the filled contours elsewhere on macOS
  skip_on_os("mac")
  vdiffr::expect_doppelganger(
    "stability of a GTM", ggplot2::autoplot(result)
  )
})
