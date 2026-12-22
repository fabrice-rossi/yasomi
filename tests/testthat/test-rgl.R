## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

surface_extent <- function(map) {
  landscape_data(map, NULL, rlang::current_env())$surface
}

test_that("som_rgl() draws the landscape and the observations", {
  skip_if_not_installed("rgl")
  skip_if_not_installed("viridisLite")
  local_rgl()
  map <- plotly_map()
  ids <- som_rgl(map, values = iris$Species)
  expect_named(ids, c("surface", "contours", "observations", "legend"))
  expect_setequal(
    rgl::ids3d()$id, c(ids$surface, ids$contours, ids$observations)
  )
  expect_identical(rgl::ids3d("lights")$type, "light")
  surface <- surface_extent(map)
  nx <- length(surface$x)
  ny <- length(surface$y)
  side <- max(diff(range(surface$x)), diff(range(surface$y)))
  ## one quadrilateral per cell, from height 0 to 0.3 side
  vertices <- rgl::rgl.attrib(ids$surface, "vertices")
  expect_identical(nrow(vertices), 4L * (nx - 1L) * (ny - 1L))
  expect_equal(range(vertices[, "x"]), range(surface$x), tolerance = rgl_eps)
  expect_equal(range(vertices[, "y"]), range(surface$y), tolerance = rgl_eps)
  expect_equal(range(vertices[, "z"]), c(0, 0.3 * side), tolerance = rgl_eps)
  ## shaded smoothly
  expect_identical(
    rgl::rgl.attrib.count(ids$surface, "normals"), nrow(vertices)
  )
  ## the viridis scale, as the u-matrix of the flat displays
  colours <- unname(rgl::rgl.attrib(ids$surface, "colors")[, 1:3])
  expect_equal(
    colours[which.min(vertices[, "z"]), , drop = FALSE],
    rgb_of(viridis_colours(256)[1]),
    tolerance = rgl_eps
  )
  expect_equal(
    colours[which.max(vertices[, "z"]), , drop = FALSE],
    rgb_of(viridis_colours(256)[256]),
    tolerance = rgl_eps
  )
  ## the contour lines, just above the surface
  value <- as.vector(t(surface$z))
  expected <- mesh_contours(
    cbind(
      rep(surface$x, times = ny), rep(surface$y, each = nx),
      landscape_scale(surface$z, 0.3 * side)(value) + 0.003 * side
    ),
    grid_triangles(nx, ny), value, landscape_levels(value)
  )
  ends <- unname(rgl::rgl.attrib(ids$contours, "vertices"))
  expect_identical(nrow(ends), 2L * nrow(expected$start))
  expect_equal(ends[c(TRUE, FALSE), ], expected$start, tolerance = rgl_eps)
  expect_equal(ends[c(FALSE, TRUE), ], expected$end, tolerance = rgl_eps)
  expect_equal(
    unname(rgl::rgl.attrib(ids$contours, "colors")[1, 1:3]),
    as.vector(rgb_of(contour_colour())),
    tolerance = rgl_eps
  )
  ## the observations on the surface around their units, coloured by species
  landscape <- landscape_data(map, NULL, rlang::current_env())
  centres <- rgl::rgl.attrib(ids$observations, "vertices")
  expect_equal(
    unname(centres[, 1:2]), landscape$positions,
    tolerance = rgl_eps
  )
  elevation <- landscape_scale(surface$z, 0.3 * side)
  expect_equal(
    unname(centres[, 3]), elevation(landscape$height) + 0.06,
    tolerance = rgl_eps
  )
  ## a single radius
  expect_equal(
    unname(rgl::rgl.attrib(ids$observations, "radii")[, 1]), 0.06,
    tolerance = rgl_eps
  )
  species <- unname(rgl::rgl.attrib(ids$observations, "colors")[, 1:3])
  expect_equal(
    species, rgb_of(hue_colours(3)[iris$Species]),
    tolerance = rgl_eps
  )
})

## the width and the height of a PNG file, from its header
png_size <- function(file) {
  header <- readBin(file, "raw", 24L)
  bytes <- as.integer(header)
  c(sum(bytes[17:20] * 256^(3:0)), sum(bytes[21:24] * 256^(3:0)))
}

test_that("som_rgl() draws a legend finer than the window", {
  skip_if_not_installed("rgl")
  skip_if_not_installed("viridisLite")
  local_rgl()
  map <- plotly_map()
  ## the current graphics device of R is kept
  grDevices::pdf(NULL)
  device <- grDevices::dev.cur()
  withr::defer(grDevices::dev.off(device))
  ids <- som_rgl(map, values = iris$Species)
  expect_identical(grDevices::dev.cur(), device)
  expect_equal(rgl::ids3d("background")$id, as.vector(ids$legend))
  file <- rgl::material3d("texture", id = ids$legend)
  viewport <- rgl::par3d("viewport")
  expect_identical(
    png_size(file), 3 * c(viewport[["width"]], viewport[["height"]])
  )
})

test_that("som_rgl() colours the observations by numerical values", {
  skip_if_not_installed("rgl")
  skip_if_not_installed("viridisLite")
  local_rgl()
  map <- plotly_map()
  values <- iris$Sepal.Length
  values[3] <- NA
  ids <- som_rgl(map, values = values, relief = 0.5)
  expect_named(ids, c("surface", "contours", "observations", "legend"))
  colours <- unname(rgl::rgl.attrib(ids$observations, "colors")[, 1:3])
  expected <- scale_colours(values, range(values, na.rm = TRUE))
  ## the surface is grey, from light valleys to dark ridges
  vertices <- rgl::rgl.attrib(ids$surface, "vertices")
  shades <- unname(rgl::rgl.attrib(ids$surface, "colors")[, 1:3])
  expect_equal(
    shades[which.min(vertices[, "z"]), , drop = FALSE], rgb_of(grey(0.95)),
    tolerance = rgl_eps
  )
  expect_equal(
    shades[which.max(vertices[, "z"]), , drop = FALSE],
    rgb_of(grey(0.95 - 0.65)),
    tolerance = rgl_eps
  )
  expect_equal(colours, rgb_of(expected), tolerance = rgl_eps)
  expect_equal(colours[3, ], rep(127 / 255, 3), tolerance = rgl_eps)
  legend <- observation_colours(values)$legend
  expect_identical(trimws(legend$name), c("5", "6", "7"))
  expect_identical(legend$colour, scale_colours(5:7, c(4.3, 7.9)))
  surface <- surface_extent(map)
  side <- max(diff(range(surface$x)), diff(range(surface$y)))
  heights <- rgl::rgl.attrib(ids$surface, "vertices")[, "z"]
  expect_equal(max(heights), 0.5 * side, tolerance = rgl_eps)
})

test_that("som_rgl() draws the observations in one colour without values", {
  skip_if_not_installed("rgl")
  skip_if_not_installed("viridisLite")
  local_rgl()
  map <- plotly_map()
  ids <- som_rgl(map)
  expect_named(ids, c("surface", "contours", "observations"))
  ## a single colour
  colours <- rgl::rgl.attrib(ids$observations, "colors")
  expect_identical(nrow(colours), 1L)
  expect_equal(
    unname(colours[, 1:3, drop = FALSE]), rgb_of("#333333"),
    tolerance = rgl_eps
  )
  ids <- som_rgl(map, values = iris$Species, observations = FALSE)
  expect_named(ids, c("surface", "contours"))
  expect_identical(rgl::ids3d()$type, c("quads", "lines"))
})

test_that("som_rgl() draws in the current device, cleared", {
  skip_if_not_installed("rgl")
  local_rgl()
  map <- plotly_map()
  device <- rgl::open3d()
  rgl::points3d(1, 1, 1)
  ids <- som_rgl(map, values = iris$Species)
  ids <- som_rgl(map)
  expect_identical(as.integer(rgl::cur3d()), as.integer(device))
  expect_setequal(rgl::ids3d()$id, unlist(ids))
  expect_length(rgl::ids3d("lights")$id, 1L)
})

test_that("the base of the landscape makes a closed solid", {
  skip_if_not_installed("rgl")
  local_rgl()
  map <- plotly_map()
  surface <- surface_extent(map)
  side <- max(diff(range(surface$x)), diff(range(surface$y)))
  elevation <- landscape_scale(surface$z, 2)
  colours <- vertex_colours(as.vector(t(surface$z)), grey = TRUE)
  mesh <- landscape_mesh(surface, elevation, 0.5, colours)
  expect_true(is_closed(mesh))
  expect_gt(mesh_volume(mesh), 0)
  expect_equal(min(mesh$vb[3, ]), -0.5)
  expect_identical(mesh$material$color[seq_along(colours)], colours)
  ## without base, an open surface
  open <- landscape_mesh(surface, elevation, 0, colours)
  expect_false(is_closed(open))
  expect_null(open$it)
  ## the solid exported for 3D printing: two triangles per quadrilateral
  skip_if_not_installed("viridisLite")
  ids <- som_rgl(map, observations = FALSE, contours = FALSE, base = 0.1)
  expect_named(ids, "surface")
  heights <- unlist(lapply(ids$surface, function(id) {
    rgl::rgl.attrib(id, "vertices")[, "z"]
  }))
  expect_equal(min(heights), -0.1 * side, tolerance = rgl_eps)
  file <- withr::local_tempfile(fileext = ".stl")
  rgl::writeSTL(file)
  triangles <- 2 * ncol(mesh$ib) + ncol(mesh$it)
  expect_identical(file.size(file), 84 + 50 * triangles)
})

test_that("som_rgl() draws the landscapes of a single row and of other maps", {
  skip_if_not_installed("rgl")
  skip_if_not_installed("viridisLite")
  local_rgl()
  X <- scale(iris[1:4])
  row <- fit(som_model(som_grid(6, 1)), X)
  ids <- som_rgl(row, base = 0.05)
  vertices <- do.call(rbind, lapply(ids$surface, function(id) {
    rgl::rgl.attrib(id, "vertices")
  }))
  expect_equal(range(vertices[, "y"]), c(0.5, 1.5))
  surface <- surface_extent(row)
  expect_true(is_closed(landscape_mesh(
    surface, landscape_scale(surface$z, 1), 0.2,
    vertex_colours(as.vector(t(surface$z)), grey = FALSE)
  )))
  ## without relief, a flat surface with its contour lines
  ids <- som_rgl(row, relief = 0)
  expect_identical(
    unique(rgl::rgl.attrib(ids$surface, "vertices")[, "z"]), 0
  )
  expect_gt(rgl::rgl.attrib.count(ids$contours, "vertices"), 0L)
  relational <- fit(som_model(som_grid(4, 3)), dist(X[1:40, ]))
  ids <- som_rgl(relational, values = iris$Species[1:40])
  expect_identical(
    rgl::rgl.attrib.count(ids$observations, "vertices"), 40L
  )
})

test_that("a flat landscape lies at height zero", {
  surface <- list(x = 1:3, y = 1:2, z = matrix(2, 2, 3))
  elevation <- landscape_scale(surface$z, 4)
  expect_identical(elevation(c(2, 2)), c(0, 0))
  mesh <- landscape_mesh(surface, elevation, 1, rep(grey(0.95), 6))
  expect_identical(unique(mesh$vb[3, ]), c(0, -1))
  expect_identical(unique(mesh$material$color), c(grey(0.95), "#BFBFBF"))
  expect_true(is_closed(mesh))
  expect_equal(mesh_volume(mesh), 2)
})

test_that("som_rgl() smooths the u-matrix with the width given (#206)", {
  skip_if_not_installed("rgl")
  skip_if_not_installed("viridisLite")
  local_rgl()
  map <- plotly_map()
  landscape <- landscape_data(map, NULL, rlang::current_env(), sigma = 1)
  narrow <- landscape_data(map, NULL, rlang::current_env())
  expect_false(isTRUE(all.equal(landscape$height, narrow$height)))
  ids <- som_rgl(map, sigma = 1)
  surface <- landscape$surface
  side <- max(diff(range(surface$x)), diff(range(surface$y)))
  elevation <- landscape_scale(surface$z, 0.3 * side)
  centres <- rgl::rgl.attrib(ids$observations, "vertices")
  expect_equal(
    unname(centres[, 3]), elevation(landscape$height) + 0.06,
    tolerance = rgl_eps
  )
})

test_that("som_rgl() checks its arguments", {
  skip_if_not_installed("rgl")
  local_rgl()
  map <- plotly_map()
  devices <- rgl::rgl.dev.list()
  ## the message of match.arg() with a single choice depends on R
  expect_error(som_rgl(map, type = "hits"), "surface")
  expect_snapshot(error = TRUE, {
    som_rgl(map, relief = -1)
    som_rgl(map, base = -1)
    som_rgl(map, observations = NA)
    som_rgl(map, contours = "yes")
    som_rgl(map, sigma = 0)
    som_rgl(map, values = 1:3)
    som_rgl(map, glyph = "stars")
  })
  ## no device opened
  expect_identical(rgl::rgl.dev.list(), devices)
})
