# The displays of the generative topographic mapping (#157): the data
# layer against naive versions, the data of each display, and vdiffr
# snapshots.

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

#' The values of the units of a GTM smoothed at points of its latent space,
#' point by point over all the units, on the distances of its basis
#' functions (chords along the axes that wrap, of the sphere)
#' @noRd
naive_smooth <- function(map, values, points, sd) {
  grid <- map$model$grid
  values <- as.matrix(values)
  rows <- lapply(seq_len(nrow(points)), function(i) {
    point <- points[i, ]
    if (is_sphere(grid)) {
      squared <- (grid$diam / pi)^2 * colSums((t(grid$sphere) - point)^2)
    } else {
      lattice <- lattice_positions(grid$xdim, grid$ydim, grid$topology)
      periods <- grid_periods(grid)
      squared <- 0
      for (axis in 1:2) {
        d <- lattice[, axis] - point[axis]
        if (is.finite(periods[axis])) {
          d <- periods[axis] / pi * sin(pi * d / periods[axis])
        }
        squared <- squared + d^2
      }
    }
    weights <- exp(-squared / (2 * sd^2))
    colSums(weights * values) / sum(weights)
  })
  do.call(rbind, rows)
}

#' Random points of the latent space of a map: in the layout of the
#' lattice, beyond it along the axes that wrap, or on the unit sphere
#' @noRd
latent_sample <- function(grid, n) {
  if (is_sphere(grid)) {
    points <- matrix(stats::rnorm(3 * n), n)
    return(points / sqrt(rowSums(points^2)))
  }
  lattice <- lattice_positions(grid$xdim, grid$ydim, grid$topology)
  periods <- grid_periods(grid)
  sapply(1:2, function(axis) {
    low <- min(lattice[, axis])
    high <- max(lattice[, axis])
    if (is.finite(periods[axis])) {
      low <- low - periods[axis]
      high <- high + periods[axis]
    }
    stats::runif(n, low, high)
  })
}

test_that("the values of the units are smoothed over the map (#157)", {
  withr::local_seed(1)
  data <- gtm_data()
  for (grid in gtm_grids()) {
    map <- suppressWarnings(small_gtm(grid, data, max_iter = 5))
    values <- cbind(gtm_mass(map, NULL, NULL), seq_len(grid$size))
    points <- rbind(latent_points(grid), latent_sample(grid, 50))
    for (sd in c(0.5, 1)) {
      expect_equal(
        latent_smooth(map, values, points, sd),
        naive_smooth(map, values, points, sd),
        tolerance = 1e-12
      )
    }
  }
})

test_that("the smoothing of large maps drops only negligible units (#157)", {
  withr::local_seed(2)
  data <- gtm_data()
  grids <- list(
    som_grid(30, 20, topology = "hexagonal", wrap = "both"),
    som_grid(40, 12, wrap = "horizontal"),
    som_sphere(8)
  )
  for (grid in grids) {
    map <- suppressWarnings(small_gtm(grid, data, max_iter = 2))
    values <- matrix(gtm_mass(map, NULL, NULL))
    points <- latent_sample(grid, 300)
    for (sd in c(0.5, 1)) {
      expect_equal(
        latent_smooth(map, values, points, sd),
        naive_smooth(map, values, points, sd),
        tolerance = 1e-7
      )
    }
  }
})

test_that("the units close to points are all kept (#157)", {
  withr::local_seed(3)
  grid <- som_grid(30, 20, topology = "hexagonal", wrap = "both")
  centres <- lattice_positions(grid$xdim, grid$ydim, grid$topology)
  periods <- grid_periods(grid)
  # the points lie less than a period away from the units (with_shift()
  # moves the units by less than a period)
  low <- apply(centres, 2, min) - periods
  high <- apply(centres, 2, max) + periods - 8
  for (case in 1:20) {
    corner <- stats::runif(2, low, high)
    points <- sweep(matrix(stats::runif(20, 0, 8), 10), 2, corner, "+")
    kept <- near_centres(points, centres, periods, 3)
    squared <- 0
    for (axis in 1:2) {
      squared <- squared + chord(
        outer(-points[, axis], centres[, axis], "+"), periods[axis]
      )^2
    }
    close <- which(apply(squared, 2, min) <= 9)
    expect_true(all(close %in% kept))
  }
  # without wrapping, the distance to the box of the points
  points <- rbind(c(0, 0), c(2, 1))
  centres <- rbind(c(1, 0.5), c(5, 1), c(2, 4.5), c(-3, -4))
  expect_identical(near_centres(points, centres, c(Inf, Inf), 3), 1:2)
})

test_that("the distances along an axis are chords where it wraps (#157)", {
  expect_identical(chord(c(-3, 0, 2.5), Inf), c(-3, 0, 2.5))
  expect_equal(
    chord(c(0, 5, 10, -5, 15), 10), c(0, 10 / pi, 0, 10 / pi, 10 / pi)
  )
  expect_equal(chord(1e-4, 10), 1e-4, tolerance = 1e-8)
  differences <- seq(0, 5, by = 0.5)
  expect_true(all(diff(chord(differences, 10)) > 0))
})

test_that("the density of the fade is the smoothed mass (#157)", {
  data <- gtm_data()
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), data)
  points <- latent_surface(map, function(points) points)
  points <- as.matrix(points[c("value1", "value2")])
  mass <- gtm_mass(map, NULL, NULL)
  expect_equal(
    mass_density(map, points),
    as.vector(naive_smooth(map, mass, points, 1)) / mean(mass),
    tolerance = 1e-12
  )
  expect_equal(fade_alpha(c(0, 0.25, 0.5, 2)), c(0.85, 0.425, 0, 0))
})

test_that("the smooth displays cover the latent space (#157)", {
  grids <- gtm_grids()
  sheet <- grids$hexagonal
  expect_identical(latent_extent(sheet), apply(sheet$pts, 2, range))
  for (name in c("cylinder", "torus", "ring")) {
    grid <- grids[[name]]
    extent <- latent_extent(grid)
    periods <- grid_periods(grid)
    wrapped <- is.finite(periods)
    expect_equal(unname(apply(extent, 2, diff)[wrapped]), periods[wrapped])
    # centred on the units
    expect_equal(
      colMeans(extent)[wrapped], colMeans(apply(grid$pts, 2, range))[wrapped]
    )
  }
  for (name in c("line", "ring")) {
    extent <- latent_extent(grids[[name]])
    expect_equal(extent[, 2], grids[[name]]$pts[1, 2] + c(-0.5, 0.5))
  }
  # anticlockwise outlines
  signed_area <- function(outline) {
    following <- c(seq_len(nrow(outline))[-1], 1)
    sum(outline[, 1] * outline[following, 2] -
      outline[following, 1] * outline[, 2]) / 2
  }
  for (grid in grids) {
    outline <- latent_outline(grid)
    expect_identical(colnames(outline), c("x", "y"))
    expect_gt(signed_area(outline), 0)
  }
  sphere <- grids$sphere
  expect_equal(unname(latent_outline(sphere)), unname(sphere_outline(sphere)))
})

test_that("the smooth surfaces are periodic on the maps that wrap (#157)", {
  data <- gtm_data()
  for (name in c("cylinder", "torus")) {
    map <- small_gtm(gtm_grids()[[name]], data)
    by <- if (name == "torus") c(2, 1) else c(2, 0)
    for (shifted in list(map, with_shift(map, by))) {
      surface <- latent_surface(shifted, function(points) {
        mapping_at(shifted, points)
      })
      wrapped <- is.finite(grid_periods(map$model$grid))
      for (axis in which(wrapped)) {
        coordinate <- surface[[c("x", "y")[axis]]]
        low <- surface[coordinate == min(coordinate), ]
        high <- surface[coordinate == max(coordinate), ]
        expect_equal(low$value1, high$value1, tolerance = 1e-10)
        expect_equal(low$value4, high$value4, tolerance = 1e-10)
      }
    }
  }
})

test_that("the mapping is evaluated anywhere on the map (#157)", {
  withr::local_seed(4)
  data <- gtm_data()
  for (grid in gtm_grids()) {
    map <- small_gtm(grid, data)
    expect_equal(
      unname(mapping_at(map, latent_points(grid))), unname(map$prototypes),
      tolerance = 1e-12
    )
    expect_equal(
      magnification_at(map, latent_points(grid)), magnification(map),
      tolerance = 1e-12
    )
    if (is_sphere(grid)) next
    points <- latent_sample(grid, 10)
    expected <- unname(t(apply(points, 1, function(x) {
      mapped_point(map$model, map$mapping, x)
    })))
    expect_equal(unname(mapping_at(map, points)), expected, tolerance = 1e-12)
    # the magnification factors by finite differences
    step <- 1e-5
    line <- grid$ydim == 1L
    factors <- apply(points, 1, function(x) {
      jacobian <- vapply(1:2, function(axis) {
        move <- c(0, 0)
        move[axis] <- step
        (mapped_point(map$model, map$mapping, x + move) -
          mapped_point(map$model, map$mapping, x - move)) / (2 * step)
      }, double(ncol(data)))
      if (line) {
        return(sqrt(sum(jacobian[, 1]^2)))
      }
      sqrt(det(crossprod(jacobian)))
    })
    expect_equal(magnification_at(map, points), factors, tolerance = 1e-6)
  }
})

test_that("positions on the map of a sphere are brought back (#157)", {
  withr::local_seed(5)
  points <- latent_sample(som_sphere(2), 200)
  projections <- list(
    with_projection(som_sphere(3)),
    with_projection(som_sphere(3), centre = c(180, 30))
  )
  if (rlang::is_installed("sf")) {
    projections <- c(projections, list(
      with_projection(som_sphere(3), "+proj=moll", centre = c(40, -10)),
      with_projection(som_sphere(3), "+proj=robin +over")
    ))
  }
  for (grid in projections) {
    positions <- sphere_map(grid, points)
    expect_equal(sphere_unmap(grid, positions), points, tolerance = 1e-8)
    # beyond the outline, points of the sphere continuing the map
    outline <- sphere_outline(grid)
    outside <- rbind(
      c(max(outline[, 1]) * 1.05, 0), c(0, max(outline[, 2]) * 1.2),
      apply(outline, 2, max) * 0.95
    )
    back <- sphere_unmap(grid, outside)
    expect_equal(rowSums(back^2), rep(1, 3))
  }
  # beyond the poles, at the poles
  grid <- projections[[1]]
  outline <- sphere_outline(grid)
  pole <- sphere_unmap(grid, cbind(0, max(outline[, 2]) * 1.2))
  expect_equal(abs(drop(pole %*% grid$projection$rotation[3, ])), 1)
  # the inverse of Equal Earth
  lon <- stats::runif(100, -pi, pi)
  lat <- stats::runif(100, -pi / 2, pi / 2)
  plane <- plane_coordinates(lon, lat, "equal_earth")
  angles <- equal_earth_inverse(plane[, 1], plane[, 2])
  expect_equal(angles$lon, lon, tolerance = 1e-10)
  expect_equal(angles$lat, lat, tolerance = 1e-10)
  expect_equal(equal_earth_inverse(0, 10)$lat, pi / 2)
})

test_that("the closest points of a polygon are found (#157)", {
  withr::local_seed(6)
  polygon <- rbind(c(0, 0), c(4, 0), c(5, 3), c(1, 4))
  points <- matrix(stats::runif(60, -2, 7), 30)
  closest <- closest_on_polygon(points, polygon)
  following <- c(2:4, 1)
  for (i in seq_len(nrow(points))) {
    candidates <- t(vapply(1:4, function(k) {
      a <- polygon[k, ]
      b <- polygon[following[k], ]
      along <- sum((points[i, ] - a) * (b - a)) / sum((b - a)^2)
      a + min(max(along, 0), 1) * (b - a)
    }, double(2)))
    distances <- rowSums(sweep(candidates, 2, points[i, ])^2)
    expect_equal(closest[i, ], candidates[which.min(distances), ])
  }
})

test_that("the bands of the magnification factors grow geometrically (#157)", {
  expect_identical(
    magnification_breaks(c(0.36, 6.4)), c(0.2, 0.5, 1, 2, 5, 10)
  )
  expect_identical(
    magnification_breaks(c(2, 30)), c(2, 3, 5, 7, 10, 15, 20, 30)
  )
  expect_identical(
    magnification_breaks(c(1.05, 1.1)), pretty(c(1.05, 1.1), 8)
  )
  expect_identical(magnification_breaks(c(0, 2)), pretty(c(0, 2), 8))
  expect_identical(
    band_labels(c("(3e-04,0.001]", "(1,1.5]", "(10,20]")),
    c("(0.0003, 0.001]", "(1, 1.5]", "(10, 20]")
  )
})

test_that("the posterior means are displayed (#157)", {
  skip_if_not_installed("ggplot2")
  data <- gtm_data()
  rownames(data) <- paste0("o", seq_len(nrow(data)))
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), data)
  groups <- rep(c("a", "b"), length.out = nrow(data))
  means <- ggplot2::fortify(map, colour = groups, labels = TRUE)
  expected <- posterior_means(map)
  expect_equal(means$x, expected$x)
  expect_equal(means$y, expected$y)
  expect_identical(
    means$unit, max.col(responsibilities(map), ties.method = "first")
  )
  expect_identical(means$colour, factor(groups))
  expect_identical(means$label, rownames(data))
  some <- data[1:3, ]
  shown <- ggplot2::fortify(map, new_data = some, labels = c("x", "", NA))
  expect_identical(nrow(shown), 3L)
  expect_identical(shown$label, c("x", "", NA))
  expect_s3_class(
    ggplot2::autoplot(map, colour = seq_len(nrow(data))), "ggplot"
  )
  plot <- ggplot2::autoplot(map, labels = c("x", rep("", nrow(data) - 1)))
  expect_identical(ggplot2::layer_data(plot, length(plot$layers))$label, "x")
  # the outline of the map without the magnification factors, the cells
  # with those of the units
  plot <- ggplot2::autoplot(map, background = "none")
  outline <- ggplot2::layer_data(plot, 1)
  expect_identical(nrow(outline), 4L)
  plot <- ggplot2::autoplot(map, form = "cells")
  expect_identical(
    nrow(ggplot2::layer_data(plot, 1)), nrow(grid_cells(map$model$grid))
  )
  # errors
  expect_error(
    ggplot2::fortify(map, colour = 1:3),
    class = "yasomi_error_dimension"
  )
  expect_error(ggplot2::fortify(map, colour = matrix(1:4, 2)), "vector")
  unnamed <- small_gtm(som_grid(6, 5), gtm_data())
  expect_error(
    ggplot2::fortify(unnamed, labels = TRUE),
    class = "yasomi_error_missing_data"
  )
  dataless <- without_coarse_warning(
    fit(gtm_model(som_grid(6, 5)), gtm_data(), keep_data = FALSE)
  )
  expect_error(ggplot2::fortify(dataless), class = "yasomi_error_missing_data")
})

test_that("the responsibilities are displayed, smoothed or in cells (#157)", {
  skip_if_not_installed("ggplot2")
  data <- gtm_data()
  rownames(data) <- paste0("o", seq_len(nrow(data)))
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), data)
  r <- responsibilities(map)
  smooth <- ggplot2::fortify(map, type = "responsibilities", observation = 7)
  expect_named(smooth, c("x", "y", "responsibility"))
  surface <- latent_surface(map, function(points) points)
  points <- as.matrix(surface[c("value1", "value2")])
  expect_equal(
    smooth$responsibility,
    as.vector(naive_smooth(map, r[7, ], points, 0.5)),
    tolerance = 1e-12
  )
  by_name <- ggplot2::fortify(map,
    type = "responsibilities", observation = "o7"
  )
  expect_identical(by_name, smooth)
  cells <- ggplot2::fortify(map,
    type = "responsibilities", observation = 7, form = "cells"
  )
  expect_identical(cells$responsibility, unname(r[7, cells$unit]))
  # the posterior mean drawn over them
  plot <- ggplot2::autoplot(map, type = "responsibilities", observation = 7)
  dot <- ggplot2::layer_data(plot, 2)
  expect_equal(c(dot$x, dot$y), unname(unlist(posterior_means(map)[7, ])))
  # errors
  expect_error(
    ggplot2::fortify(map, type = "responsibilities"), "needs an observation"
  )
  expect_error(
    ggplot2::fortify(map, type = "responsibilities", observation = "none"),
    "name an observation"
  )
  expect_error(
    ggplot2::fortify(map, type = "responsibilities", observation = 99),
    class = "yasomi_error_dimension"
  )
})

test_that("the posterior mass is displayed, smoothed or in cells (#157)", {
  skip_if_not_installed("ggplot2")
  data <- gtm_data()
  weights <- rep(1:2, length.out = nrow(data))
  map <- small_gtm(som_grid(6, 5), data, weights = weights)
  mass <- gtm_mass(map, NULL, NULL)
  expect_equal(sum(mass), sum(weights))
  expect_equal(sum(gtm_mass(map, data[1:5, ], NULL)), 5)
  cells <- ggplot2::fortify(map, type = "mass", form = "cells")
  expect_identical(cells$mass, mass[cells$unit])
  smooth <- ggplot2::fortify(map, type = "mass")
  expect_named(smooth, c("x", "y", "mass"))
  expect_identical(
    nrow(smooth), as.integer(prod(surface_nodes(map$model$grid, 10)))
  )
  # on a sphere, missing outside the map
  sphere <- small_gtm(som_sphere(2), data)
  smooth <- ggplot2::fortify(sphere, type = "mass")
  outline <- sphere_outline(sphere$model$grid)
  inside <- inside_polygon(cbind(smooth$x, smooth$y), outline)
  expect_identical(is.na(smooth$mass), !inside)
  expect_s3_class(ggplot2::autoplot(sphere, type = "mass"), "ggplot")
  # a line is drawn over the height of a unit
  line <- small_gtm(gtm_grids()$line, data)
  smooth <- ggplot2::fortify(line, type = "mass")
  expect_equal(range(smooth$y), line$model$grid$pts[1, 2] + c(-0.5, 0.5))
  expect_equal(
    smooth$mass[smooth$y == min(smooth$y)],
    smooth$mass[smooth$y == max(smooth$y)]
  )
})

test_that("the magnification factors are displayed (#157)", {
  skip_if_not_installed("ggplot2")
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), gtm_data())
  cells <- ggplot2::fortify(map, type = "magnification", form = "cells")
  expect_identical(cells$magnification, magnification(map)[cells$unit])
  smooth <- ggplot2::fortify(map, type = "magnification")
  expect_named(smooth, c("x", "y", "magnification"))
  surface <- latent_surface(map, function(points) points)
  points <- as.matrix(surface[c("value1", "value2")])
  expect_equal(smooth$magnification, magnification_at(map, points))
  plot <- ggplot2::autoplot(map, type = "magnification", form = "cells")
  expect_identical(plot$scales$get_scales("fill")$trans$name, "log-10")
  # on a sphere, missing outside the map, drawn in bands clipped to it
  sphere <- small_gtm(som_sphere(2), gtm_data())
  smooth <- ggplot2::fortify(sphere, type = "magnification")
  outline <- sphere_outline(sphere$model$grid)
  inside <- inside_polygon(cbind(smooth$x, smooth$y), outline)
  expect_identical(is.na(smooth$magnification), !inside)
  bands <- ggplot2::layer_data(
    ggplot2::autoplot(sphere, type = "magnification"), 1
  )
  expect_true(all(inside_polygon(cbind(bands$x, bands$y), outline * 1.001)))
  expect_identical(magnification_nodes(map$model$grid), 10)
  # only the size of the grid matters
  expect_identical(magnification_nodes(list(size = 1e4)), 3)
  expect_identical(magnification_nodes(list(size = 9e4)), 2)
})

test_that("the component planes show the mapping and its fit (#157)", {
  skip_if_not_installed("ggplot2")
  data <- gtm_data()
  data[3, 2] <- NA
  weights <- rep(c(1, 3), length.out = nrow(data))
  map <- small_gtm(som_grid(6, 5, topology = "hexagonal"), data,
    weights = weights
  )
  # the R squared, from the reconstructions of the observations
  rebuilt <- responsibilities(map) %*% map$prototypes
  expected <- vapply(seq_len(ncol(data)), function(j) {
    o <- !is.na(data[, j])
    w <- weights[o]
    mean <- sum(w * data[o, j]) / sum(w)
    1 - sum(w * (data[o, j] - rebuilt[o, j])^2) /
      sum(w * (data[o, j] - mean)^2)
  }, double(1))
  expect_equal(unname(gtm_r_squared(map, NULL)), expected)
  planes <- ggplot2::fortify(map, type = "components")
  expect_named(planes, c(
    "x", "y", "variable", "value", "relative", "r_squared", "density"
  ))
  expect_identical(levels(planes$variable), colnames(data))
  expect_equal(
    planes$r_squared, expected[as.integer(planes$variable)]
  )
  expect_true(all(planes$relative >= 0 & planes$relative <= 1))
  first <- planes[planes$variable == colnames(data)[1], ]
  points <- latent_surface(map, function(points) points)
  points <- as.matrix(points[c("value1", "value2")])
  expect_equal(first$value, mapping_at(map, points)[, 1])
  expect_equal(first$density, mass_density(map, points))
  unfaded <- ggplot2::fortify(map,
    type = "components", fade = FALSE,
    variables = 2:3, order = "correlation"
  )
  expect_false("density" %in% names(unfaded))
  expect_setequal(levels(unfaded$variable), colnames(data)[2:3])
  cells <- ggplot2::fortify(map, type = "components", form = "cells")
  expect_equal(
    cells$density, mass_density(map, latent_points(map$model$grid))[
      cells$unit
    ]
  )
  # without the data, neither R squared nor fade
  dataless <- without_coarse_warning(
    fit(gtm_model(som_grid(6, 5)), gtm_data(), keep_data = FALSE)
  )
  planes <- ggplot2::fortify(dataless, type = "components")
  expect_false(any(c("r_squared", "density") %in% names(planes)))
  expect_s3_class(
    ggplot2::autoplot(dataless, type = "components", common_scale = TRUE),
    "ggplot"
  )
  expect_error(
    ggplot2::fortify(map, type = "components", fade = NA), "fade"
  )
  # a constant variable: a plane in the middle of the scale, no R squared
  constant <- cbind(gtm_data(), zero = 0)
  for (grid in list(som_grid(6, 5), som_sphere(2))) {
    map <- small_gtm(grid, constant)
    expect_identical(
      unname(is.na(gtm_r_squared(map, NULL))), c(rep(FALSE, 4), TRUE)
    )
    planes <- ggplot2::fortify(map, type = "components", variables = "zero")
    expect_true(all(planes$relative %in% c(0.5, NA)))
    expect_s3_class(
      ggplot2::autoplot(map, type = "components", variables = "zero"),
      "ggplot"
    )
  }
})

test_that("the planes of a GTM of principal coordinates show the variables", {
  skip_if_not_installed("ggplot2")
  data <- gtm_data()
  grid <- som_grid(6, 5, topology = "hexagonal")
  reference <- small_gtm(grid, data)
  # all the axes: the planes of the data
  map <- small_gtm(grid, reduced_data(data, rank = 4))
  for (form in c("smooth", "cells")) {
    expect_equal(
      ggplot2::fortify(map,
        type = "components", form = form,
        variables = c("Petal.Width", "Sepal.Length")
      ),
      ggplot2::fortify(reference,
        type = "components", form = form,
        variables = c("Petal.Width", "Sepal.Length")
      )
    )
  }
  expect_equal(
    ggplot2::fortify(map, type = "components", order = "correlation"),
    ggplot2::fortify(reference, type = "components", order = "correlation")
  )
  # two axes: the mapping and the projections in the original variables
  reduction <- reduced_data(data, rank = 2)
  map <- small_gtm(grid, reduction)
  back <- function(values) {
    sweep(values %*% t(reduction$rotation), 2, reduction$centre, "+")
  }
  projections <- back(reduction$coordinates)
  rebuilt <- back(responsibilities(map) %*% map$prototypes)
  expected <- 1 - colSums((projections - rebuilt)^2) /
    colSums(sweep(projections, 2, colMeans(projections))^2)
  expect_equal(gtm_r_squared(map), expected)
  expect_equal(gtm_r_squared(map, c(4, 2)), expected[c(4, 2)])
  planes <- ggplot2::fortify(map, type = "components", variables = c(4, 2))
  expect_identical(
    levels(planes$variable), c("Petal.Width", "Sepal.Width")
  )
  expect_equal(
    planes$r_squared, unname(expected[c(4, 2)][as.integer(planes$variable)])
  )
  first <- planes[planes$variable == "Petal.Width", ]
  points <- latent_surface(map, function(points) points)
  points <- as.matrix(points[c("value1", "value2")])
  expect_equal(first$value, back(mapping_at(map, points))[, 4])
  plot <- ggplot2::autoplot(map, type = "components")
  expect_identical(
    unname(plot$facet$params$labeller(data.frame(
      variable = colnames(data)
    ))[[1]]),
    sprintf("%s (R\u00b2 %.2f)", colnames(data), expected)
  )
})

test_that("the GTM draws no cells behind its glyphs (#157)", {
  skip_if_not_installed("ggplot2")
  map <- small_gtm(som_grid(6, 5), gtm_data())
  plot <- ggplot2::autoplot(map, type = "prototypes")
  geoms <- vapply(plot$layers, function(layer) class(layer$geom)[1], "")
  expect_identical(unname(geoms), "GeomPath")
  som <- fit(som_model(som_grid(3, 3)), gtm_data())
  plot <- ggplot2::autoplot(som, type = "prototypes")
  geoms <- vapply(plot$layers, function(layer) class(layer$geom)[1], "")
  expect_identical(unname(geoms), c("GeomPolygon", "GeomPath"))
})

test_that("the borders end at the outline of the smooth displays (#157)", {
  skip_if_not_installed("ggplot2")
  data <- gtm_data()
  within <- function(borders, extent) {
    x <- c(borders$x, borders$xend)
    y <- c(borders$y, borders$yend)
    all(x >= extent[1, 1] - 1e-8 & x <= extent[2, 1] + 1e-8 &
      y >= extent[1, 2] - 1e-8 & y <= extent[2, 2] + 1e-8)
  }
  for (grid in gtm_grids()[c("hexagonal", "torus")]) {
    map <- small_gtm(grid, data)
    groups <- rep(1:2, length.out = grid$size)
    extent <- latent_extent(grid)
    for (type in c("mass", "magnification", "means", "components")) {
      plot <- ggplot2::autoplot(map, type = type, borders = groups)
      borders <- ggplot2::layer_data(plot, length(plot$layers))
      expect_true(within(borders, extent))
    }
  }
  # the sides of the cells of a sheet jut out of the rectangle of its units
  map <- small_gtm(gtm_grids()$hexagonal, data)
  groups <- rep(1:2, length.out = map$model$grid$size)
  plot <- ggplot2::autoplot(map,
    type = "mass", form = "cells", borders = groups
  )
  expect_false(
    within(ggplot2::layer_data(plot, 2), latent_extent(map$model$grid))
  )
})

test_that("the arguments that do not apply are ignored with a warning (#157)", {
  skip_if_not_installed("ggplot2")
  map <- small_gtm(som_grid(6, 5), gtm_data())
  expect_warning(
    ggplot2::fortify(map, type = "mass", fade = FALSE),
    class = "yasomi_warning_unused_argument"
  )
  expect_warning(
    ggplot2::fortify(map, type = "training", form = "cells"),
    class = "yasomi_warning_unused_argument"
  )
  expect_no_warning(ggplot2::fortify(map, type = "mass", form = "cells"))
  expect_no_warning(ggplot2::fortify(map,
    type = "responsibilities", observation = 1, form = "cells"
  ))
  training <- ggplot2::fortify(map, type = "training")
  expect_identical(training$log_likelihood, map$trace$log_likelihood)
  expect_s3_class(ggplot2::fortify(map, type = "projection"), "data.frame")
})

test_that("the displays of a GTM are drawn (#157)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  data <- gtm_data()
  groups <- factor(rep(c("a", "b", "c"), length.out = nrow(data)))
  map <- small_gtm(som_grid(8, 6, topology = "hexagonal"), data)
  vdiffr::expect_doppelganger(
    "gtm means over nothing",
    ggplot2::autoplot(map, colour = groups, background = "none")
  )
  vdiffr::expect_doppelganger(
    "gtm means over cells",
    ggplot2::autoplot(map, colour = groups, form = "cells")
  )
  vdiffr::expect_doppelganger(
    "gtm responsibilities",
    ggplot2::autoplot(map, type = "responsibilities", observation = 10)
  )
  vdiffr::expect_doppelganger(
    "gtm responsibilities in cells",
    ggplot2::autoplot(map,
      type = "responsibilities", observation = 10, form = "cells"
    )
  )
  vdiffr::expect_doppelganger(
    "gtm mass", ggplot2::autoplot(map, type = "mass")
  )
  vdiffr::expect_doppelganger(
    "gtm components",
    ggplot2::autoplot(map, type = "components", variables = 1:2)
  )
  vdiffr::expect_doppelganger(
    "gtm prototypes", ggplot2::autoplot(map, type = "prototypes")
  )
  vdiffr::expect_doppelganger(
    "gtm training", ggplot2::autoplot(map, type = "training")
  )
  torus <- small_gtm(gtm_grids()$torus, data)
  vdiffr::expect_doppelganger(
    "gtm mass of a torus with borders",
    ggplot2::autoplot(torus,
      type = "mass", borders = rep(1:2, length.out = torus$model$grid$size)
    )
  )
})

test_that("the filled contours of a GTM are drawn (#157)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  # isoband starts its polygons differently with libc++ (see test-autoplot.R)
  skip_on_os("mac")
  data <- gtm_data()
  map <- small_gtm(som_grid(8, 6, topology = "hexagonal"), data)
  vdiffr::expect_doppelganger(
    "gtm means", ggplot2::autoplot(map)
  )
  vdiffr::expect_doppelganger(
    "gtm magnification", ggplot2::autoplot(map, type = "magnification")
  )
  sphere <- small_gtm(som_sphere(2), data)
  vdiffr::expect_doppelganger(
    "gtm mass of a sphere", ggplot2::autoplot(sphere, type = "mass")
  )
  vdiffr::expect_doppelganger(
    "gtm components of a sphere",
    ggplot2::autoplot(sphere, type = "components", variables = 1)
  )
})

test_that("relational and kernel GTMs have the displays of their posterior (#157)", {
  skip_if_not_installed("ggplot2")
  data <- gtm_data()
  rownames(data) <- paste0("flower ", seq_len(nrow(data)))
  grid <- som_grid(8, 6, topology = "hexagonal")
  vector <- small_gtm(grid, data)
  maps <- list(
    small_gtm(grid, dist(data)),
    small_gtm(grid, as_kernel_matrix(tcrossprod(data)))
  )
  for (map in maps) {
    for (type in c("means", "magnification", "mass")) {
      expect_equal(
        ggplot2::fortify(map, type = type),
        ggplot2::fortify(vector, type = type),
        tolerance = 1e-8
      )
    }
    expect_equal(
      ggplot2::fortify(map, type = "responsibilities", observation = 3),
      ggplot2::fortify(vector, type = "responsibilities", observation = 3),
      tolerance = 1e-8
    )
    expect_equal(
      ggplot2::fortify(map, type = "training"),
      ggplot2::fortify(vector, type = "training"),
      tolerance = 1e-8
    )
  }
  expect_snapshot(error = TRUE, {
    ggplot2::autoplot(maps[[1]], type = "components")
    ggplot2::autoplot(maps[[2]], type = "prototypes")
    ggplot2::autoplot(maps[[1]], type = "projection")
  })
  # the glyphs of values given for the units
  shown <- ggplot2::fortify(maps[[1]],
    type = "prototypes", values = vector$prototypes
  )
  expect_equal(
    shown,
    ggplot2::fortify(vector, type = "prototypes", values = vector$prototypes)
  )
})
