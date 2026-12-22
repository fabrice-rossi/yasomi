## Lines, rings and maps with a single unit

test_that("the random initialisations of a single unit are one-row matrices", {
  X <- scale(iris[1:4])
  grid <- som_grid(1, 1)
  set.seed(1)
  for (method in c("observations", "partition", "uniform")) {
    init <- initial_prototypes(som_init_random(method), X, grid)
    expect_equal(dim(init), c(1L, 4L))
    coefficients <- initial_prototypes(som_init_random(method), dist(X), grid)
    expect_equal(dim(coefficients), c(1L, 150L))
    expect_equal(sum(coefficients), 1)
  }
  ## a single cluster gathers all the observations
  init <- initial_prototypes(som_init_random("partition"), X, grid)
  expect_equal(unname(init[1, ]), unname(colMeans(X)))
  weights <- rep(1:3, 50)
  init <- initial_prototypes(som_init_random("partition"), X, grid, weights)
  expect_equal(unname(init[1, ]), unname(colSums(X * weights) / sum(weights)))
  coefficients <- initial_prototypes(
    som_init_random("partition"), dist(X), grid
  )
  expect_equal(coefficients, matrix(1 / 150, 1, 150))
})

test_that("a single unit is the mean of the observations", {
  X <- scale(iris[1:4])
  distances <- sqrt(rowSums(sweep(X, 2, colMeans(X))^2))
  grid <- som_grid(1, 1)
  set.seed(2)
  maps <- list(
    fit(som_model(grid), X, keep_data = TRUE),
    fit(som_model(grid, init = som_init_random()), X, keep_data = TRUE),
    fit(som_model(grid), dist(X)),
    fit(som_model(grid, init = som_init_random()), dist(X)),
    fit(som_model(grid), as_kernel_matrix(tcrossprod(X)), keep_data = TRUE)
  )
  for (map in maps) {
    expect_equal(map$unit, rep(1, 150))
    expect_equal(quantisation_error(map), mean(distances^2))
    expect_equal(topographic_error(map), 0)
    ## no second best matching unit, hence no path
    expect_equal(kaski_lagus_error(map), mean(distances))
    expect_equal(som_energy(map), mean(distances^2))
    expect_equal(
      unname(as.matrix(prototype_distances(map), path = TRUE)),
      matrix(0, 1, 1)
    )
    links <- connectivity(map)
    expect_equal(nrow(links$edges), 0)
    expect_match(format(links)[1], "with 1 unit$")
  }
  ## the online algorithm ends near the mean
  online <- fit(som_model(grid, algorithm = som_online()), X, keep_data = TRUE)
  online_distances <- sqrt(rowSums(sweep(X, 2, online$prototypes[1, ])^2))
  expect_equal(quantisation_error(online), mean(online_distances^2))
  expect_equal(kaski_lagus_error(online), mean(online_distances))
  pred <- predict(maps[[1]], X[1:5, ], second_unit = TRUE)
  expect_equal(pred$.unit, rep(1L, 5))
  expect_equal(pred$.second_unit, rep(NA_integer_, 5))
  expect_equal(kaski_lagus_error(maps[[1]], X[1:5, ]), mean(distances[1:5]))
  expect_equal(
    relational_second_bmu(maps[[3]]$cache$Dalpha, maps[[3]]$cache$nf)$winners,
    cbind(rep(1L, 150), NA_integer_)
  )
  expect_match(
    format(fit(kmeans_model(1), X)), "1 cluster of 150 observations",
    all = FALSE
  )
})

test_that("the surface of a single row repeats its profile", {
  X <- scale(iris[1:4])
  grids <- list(
    som_grid(6, 1), som_grid(1, 6), som_grid(6, 1, wrap = "horizontal"),
    som_grid(6, 1, topology = "hexagonal")
  )
  for (grid in grids) {
    map <- fit(som_model(grid), X)
    row <- unname(grid$pts[1, 2])
    surface <- distance_surface(map, nx = 11, ny = 5)
    expect_equal(unique(surface$y), row + seq(-0.5, 0.5, length.out = 5))
    profiles <- matrix(surface$distance, nrow = 11)
    expect_equal(profiles, matrix(profiles[, 1], 11, 5))
    ## three lines by default, even with the outer band
    outer <- distance_surface(map, nx = 11, outer = TRUE)
    expect_equal(unique(outer$y), row + c(-0.5, 0, 0.5))
    expect_equal(range(outer$x), range(grid$pts[, 1]) + c(-0.5, 0.5))
    expect_equal(unique(distance_surface(map, nx = 11, ny = 1)$y), row)
  }
  ## the profile is close to the values of the u-matrix at the units: the
  ## middles of the next sides are three standard deviations further
  map <- fit(som_model(som_grid(6, 1)), X)
  surface <- distance_surface(map, nx = 6, ny = 3)
  expect_equal(surface$distance[1:6], u_matrix(map)$distance, tolerance = 1e-4)
  ## about four nodes per unit spacing along the row, three lines
  expect_equal(nrow(distance_surface(map)), 25 * 3)
  hexagonal <- fit(som_model(som_grid(6, 1, topology = "hexagonal")), X)
  expect_equal(length(unique(distance_surface(hexagonal)$y)), 3)
  expect_error(
    distance_surface(fit(som_model(som_grid(1, 1)), X)),
    class = "yasomi_error_dimension"
  )
})

test_that("the measures of a line and a ring count the steps along them", {
  X <- scale(iris[1:4])
  for (wrap in c("none", "horizontal")) {
    map <- fit(som_model(som_grid(10, 1, wrap = wrap)), X)
    pred <- predict(map, X, second_unit = TRUE)
    steps <- abs(pred$.unit - pred$.second_unit)
    if (wrap == "horizontal") {
      steps <- pmin(steps, 10 - steps)
    }
    expect_equal(topographic_error(map), mean(steps > 1))
  }
  ## the contiguous super-clusters of a line are intervals
  map <- fit(som_model(som_grid(12, 1)), X)
  clusters <- super_cluster(map, k = 4, contiguous = TRUE)$cluster
  expect_equal(sum(diff(clusters) != 0), 3)
})

test_that("the displays of lines and of a single unit draw without warning", {
  skip_if_not_installed("ggplot2")
  X <- scale(iris[1:4])
  for (grid in list(som_grid(8, 1), som_grid(8, 1, wrap = "horizontal"))) {
    map <- fit(som_model(grid), X)
    expect_no_warning(ggplot2::ggplot_build(
      ggplot2::autoplot(map, type = "u_matrix", form = "smooth")
    ))
  }
  map <- fit(som_model(som_grid(1, 1)), X, keep_data = TRUE)
  plots <- list(
    ggplot2::autoplot(map, type = "components"),
    ggplot2::autoplot(map, type = "components", common_scale = FALSE),
    ggplot2::autoplot(connectivity(map)),
    ggplot2::autoplot(describe_units(map))
  )
  for (plot in plots) {
    expect_no_warning(ggplot2::ggplot_build(plot))
  }
})
