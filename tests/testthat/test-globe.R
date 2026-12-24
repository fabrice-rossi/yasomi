## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

globe_map <- function(...) {
  X <- withr::with_seed(2, matrix(rnorm(300), 100, 3) %*% diag(c(3, 2, 1)))
  rownames(X) <- paste0("point ", seq_len(nrow(X)))
  fit(som_model(som_sphere(3, ...)), X, keep_data = TRUE)
}

## the angles between the rows of two matrices of unit vectors
row_angles <- function(a, b) {
  acos(pmin(pmax(rowSums(a * b), -1), 1))
}

test_that("the globe is a fine geodesic sphere turned to the map (#93)", {
  map <- with_projection(globe_map(), centre = c(90, 30))
  grid <- map$model$grid
  globe <- globe_data(map, NULL, rlang::current_env())
  ## six times finer than the grid
  fine <- geodesic_points(18L)
  expect_identical(nrow(globe$vertices), nrow(fine$points))
  expect_equal(rowSums(globe$vertices^2), rep(1, nrow(fine$points)))
  expect_identical(nrow(globe$triangles), nrow(fine$triangles))
  ## turned outwards
  corner <- function(k) globe$vertices[globe$triangles[, k], ]
  normals <- cross_products(corner(2) - corner(1), corner(3) - corner(1))
  expect_true(all(rowSums(normals * corner(1)) > 0))
  ## the centre of the map on the first axis, its north upwards
  rotation <- grid$projection$rotation
  centre <- c(0, cos(pi / 6), sin(pi / 6))
  expect_equal(drop(rotation %*% centre), c(1, 0, 0))
  north <- drop(rotation %*% c(0, 0, 1))
  expect_equal(north[2], 0)
  expect_gt(north[3], 0)
  expect_equal(globe$vertices, fine$points %*% t(rotation))
  ## the radius of the sphere of the grid
  expect_equal(globe$radius, grid$diam / pi)
  ## the smooth u-matrix between the extreme distances of neighbours
  values <- as.matrix(prototype_distances(map))[neighbour_pairs(grid)]
  expect_true(all(globe$value >= min(values) & globe$value <= max(values)))
  ## the observations around their units
  expect_identical(globe$unit, unname(map$unit))
  expect_equal(rowSums(globe$positions^2), rep(1, length(map$unit)))
  around <- grid$sphere[map$unit, ] %*% t(rotation)
  angles <- row_angles(globe$positions, around)
  expect_true(all(angles <= 0.35 / globe$radius + 1e-12))
  ## the first observation of a unit at the unit (acos() is not exact
  ## near 1)
  first <- !duplicated(map$unit)
  expect_true(all(angles[first] < 1e-7))
  smooth <- landscape_source(map, 0.3)$at
  expect_equal(globe$height, smooth(globe$positions %*% rotation))
})

test_that("the u-matrix is smoothed over the sphere (#93, #206)", {
  map <- globe_map()
  grid <- map$model$grid
  ## close to the mean u-matrix at the units (the sides between their
  ## neighbours weigh about 6%)
  values <- u_matrix(map)$distance
  at_units <- landscape_source(map, 0.3)$at(grid$sphere)
  expect_lt(max(abs(at_units - values)), 0.1 * diff(range(values)))
  ## the Nadaraya-Watson estimator of the distances between neighbours, at
  ## the middles of their arcs
  pairs <- neighbour_pairs(grid)
  middles <- grid$sphere[pairs[, 1], ] + grid$sphere[pairs[, 2], ]
  middles <- middles / sqrt(rowSums(middles^2))
  distances <- as.matrix(prototype_distances(map))[pairs]
  points <- geodesic_points(15L)$points
  sigma <- 0.25 * pi / grid$diam
  weights <- exp(-(2 - 2 * tcrossprod(points, middles)) / (2 * sigma^2))
  expect_equal(
    landscape_source(map, 0.25)$at(points),
    drop(weights %*% distances) / rowSums(weights)
  )
  ## a constant u-matrix stays constant
  flat <- map
  flat$prototypes[] <- 1
  expect_equal(landscape_source(flat, 0.3)$at(points), rep(0, nrow(points)))
})

test_that("the observations are spread on the sphere around their units", {
  centres <- rbind(c(0, 0, 1), c(1, 0, 0), c(0, 0.6, -0.8))
  basis <- tangent_basis(centres)
  for (e in basis) {
    expect_equal(rowSums(e^2), rep(1, 3))
    expect_equal(rowSums(e * centres), rep(0, 3))
  }
  expect_equal(rowSums(basis$e1 * basis$e2), rep(0, 3))
  ## eastwards away from the poles
  expect_equal(basis$e1[2, ], c(0, 1, 0))
  unit <- c(1, 2, 2, 3, 3, 3, 3, 3)
  positions <- spread_on_sphere(unit, centres, 0.2)
  expect_equal(rowSums(positions^2), rep(1, 8))
  angles <- row_angles(positions, centres[unit, ])
  expect_true(all(angles <= 0.2 + 1e-12))
  ## the angles of the flat spiral
  flat <- spread_positions(unit, matrix(0, 3, 2), 0.2)
  expect_equal(angles, sqrt(rowSums(flat^2)))
})

test_that("the triangles of a sphere are turned outwards", {
  points <- geodesic_points(2L)
  triangles <- points$triangles
  flipped <- seq(1, nrow(triangles), by = 3)
  triangles[flipped, ] <- triangles[flipped, c(1, 3, 2)]
  turned <- outward_triangles(points$points, triangles)
  corner <- function(k) points$points[turned[, k], ]
  normals <- cross_products(corner(2) - corner(1), corner(3) - corner(1))
  expect_true(all(rowSums(normals * corner(1)) > 0))
  expect_identical(
    outward_triangles(points$points, turned), turned
  )
})

test_that("the relief of the globe rises from the sphere of the grid", {
  globe <- globe_data(globe_map(), NULL, rlang::current_env())
  smooth <- globe_mesh(globe, 0)
  expect_equal(
    sqrt(rowSums(smooth$points^2)), rep(globe$radius, nrow(globe$vertices))
  )
  relief <- globe_mesh(globe, 0.3)
  norms <- sqrt(rowSums(relief$points^2))
  expect_equal(range(norms), globe$radius * c(1, 1.3))
  level <- (globe$value - min(globe$value)) / diff(range(globe$value))
  expect_equal(norms, globe$radius * (1 + 0.3 * level))
  expect_equal(
    relief$elevation(globe$value, globe$vertices), relief$points
  )
})

test_that("som_plotly() draws the globe of a sphere (#93)", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("viridisLite")
  map <- globe_map()
  globe <- globe_data(map, NULL, rlang::current_env())
  figure <- plotly_built(som_plotly(map, type = "surface"))
  expect_length(figure$data, 3)
  surface <- figure$data[[1]]
  expect_identical(surface$type, "mesh3d")
  points <- cbind(unlist(surface$x), unlist(surface$y), unlist(surface$z))
  expect_equal(points, globe$radius * globe$vertices, ignore_attr = TRUE)
  expect_identical(
    cbind(unlist(surface$i), unlist(surface$j), unlist(surface$k)),
    unname(globe$triangles) - 1L
  )
  expect_equal(unlist(surface$intensity), globe$value)
  expect_identical(surface$colorscale, colour_scale())
  ## the width of the kernel of the smooth u-matrix (#206)
  wide <- plotly_built(som_plotly(map, type = "surface", sigma = 0.6))
  expect_equal(
    unlist(wide$data[[1]]$intensity),
    globe_data(map, NULL, rlang::current_env(), sigma = 0.6)$value
  )
  ## the contour lines just above the globe, segments separated by gaps
  lines <- figure$data[[2]]
  expect_identical(lines$mode, "lines")
  expect_identical(lines$hoverinfo, "skip")
  expected <- mesh_contours(
    1.003 * globe$radius * globe$vertices, globe$triangles, globe$value,
    landscape_levels(globe$value)
  )
  x <- unlist(lapply(lines$x, function(x) if (is.null(x)) NA else x))
  expect_identical(length(x), 3L * nrow(expected$start))
  expect_equal(x[c(TRUE, FALSE, FALSE)], expected$start[, 1])
  expect_equal(x[c(FALSE, TRUE, FALSE)], expected$end[, 1])
  expect_true(all(is.na(x[c(FALSE, FALSE, TRUE)])))
  ## the observations just above the globe, with their tooltips
  dots <- figure$data[[3]]
  positions <- cbind(unlist(dots$x), unlist(dots$y), unlist(dots$z))
  expect_equal(
    positions, 1.01 * globe$radius * globe$positions,
    ignore_attr = TRUE
  )
  expect_match(unlist(dots$hovertext)[2], "^<b>point 2</b><br>unit ")
  expect_identical(figure$layout$scene$aspectmode, "data")
  ## coloured by numbers: the surface is grey
  figure <- plotly_built(
    som_plotly(map, type = "surface", values = map$data[, 1])
  )
  expect_identical(
    figure$data[[1]]$colorscale, landscape_colours(grey = TRUE)
  )
  expect_equal(
    unlist(figure$data[[3]]$marker$color), map$data[, 1],
    ignore_attr = TRUE
  )
  ## linked to other views
  skip_if_not_installed("crosstalk")
  shared <- crosstalk::SharedData$new(as.data.frame(map$data))
  figure <- plotly_built(som_plotly(map, type = "surface", link = shared))
  expect_identical(
    unname(unlist(figure$data[[3]]$key)), rownames(map$data)
  )
})

test_that("som_rgl() draws the globe of a sphere (#93)", {
  skip_if_not_installed("rgl")
  skip_if_not_installed("viridisLite")
  local_rgl()
  map <- globe_map()
  globe <- globe_data(map, NULL, rlang::current_env())
  scene <- globe_scene(map, NULL, 0, 0, rlang::current_env(), 0.3)
  expect_true(is_closed(scene$mesh))
  expect_gt(mesh_volume(scene$mesh), 0)
  ids <- som_rgl(map, values = factor(map$data[, 1] > 0))
  expect_named(ids, c("surface", "contours", "observations", "legend"))
  ## no relief by default, the centre of the map towards the viewer (the
  ## third axis of rgl), the north upwards (the second one)
  vertices <- rgl::rgl.attrib(ids$surface, "vertices")
  expect_equal(
    sqrt(rowSums(vertices^2)), rep(globe$radius, nrow(vertices)),
    tolerance = rgl_eps
  )
  expect_identical(
    rgl::rgl.attrib.count(ids$surface, "normals"), nrow(vertices)
  )
  ## rgl gives the corners of each triangle
  corners <- as.vector(t(globe$triangles))
  colours <- unname(rgl::rgl.attrib(ids$surface, "colors")[, 1:3])
  expect_equal(
    colours, rgb_of(vertex_colours(globe$value, grey = FALSE)[corners]),
    tolerance = rgl_eps
  )
  ## the contour lines just above the globe
  ends <- unname(rgl::rgl.attrib(ids$contours, "vertices"))
  expected <- mesh_contours(
    globe$radius * globe$vertices[, c(2, 3, 1)], globe$triangles,
    globe$value, landscape_levels(globe$value)
  )
  expect_equal(ends[c(TRUE, FALSE), ], 1.003 * expected$start, tolerance = rgl_eps)
  expect_equal(ends[c(FALSE, TRUE), ], 1.003 * expected$end, tolerance = rgl_eps)
  centres <- unname(rgl::rgl.attrib(ids$observations, "vertices"))
  expect_equal(
    centres, (globe$radius + 0.06) * globe$positions[, c(2, 3, 1)],
    tolerance = rgl_eps
  )
  ## with relief
  ids <- som_rgl(map, observations = FALSE, relief = 0.3)
  vertices <- rgl::rgl.attrib(ids$surface, "vertices")
  expect_equal(
    range(sqrt(rowSums(vertices^2))), globe$radius * c(1, 1.3),
    tolerance = rgl_eps
  )
  ## a globe has no base
  expect_warning(
    ids <- som_rgl(map, base = 0.1),
    class = "yasomi_warning_unused_argument"
  )
  expect_named(ids, c("surface", "contours", "observations"))
  ## the numbers take the viridis scale, the surface is grey
  ids <- som_rgl(map, values = map$data[, 1])
  colours <- unname(rgl::rgl.attrib(ids$surface, "colors")[, 1:3])
  expect_equal(
    colours, rgb_of(vertex_colours(globe$value, grey = TRUE)[corners]),
    tolerance = rgl_eps
  )
})

test_that("the globe of a constant u-matrix has no contour lines", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("viridisLite")
  map <- fit(
    som_model(som_sphere(1), init = som_init_given(matrix(0, 12, 2))),
    matrix(0, 5, 2)
  )
  figure <- plotly_built(som_plotly(map, type = "surface"))
  expect_identical(
    vapply(figure$data, `[[`, "", "type"), c("mesh3d", "scatter3d")
  )
  expect_identical(figure$data[[2]]$mode, "markers")
  skip_if_not_installed("rgl")
  local_rgl()
  expect_named(som_rgl(map), c("surface", "observations"))
})
