## the null device of rgl, and the devices opened by the test closed at its
## end
local_rgl <- function(env = parent.frame()) {
  withr::local_options(rgl.useNULL = TRUE, .local_envir = env)
  before <- rgl::rgl.dev.list()
  withr::defer(
    for (device in setdiff(rgl::rgl.dev.list(), before)) {
      rgl::close3d(device)
    },
    envir = env
  )
}

## the faces of a mesh, a list of vectors of vertex indices
mesh_faces <- function(mesh) {
  faces <- function(m) {
    if (!is.null(m)) lapply(seq_len(ncol(m)), function(k) m[, k])
  }
  c(faces(mesh$it), faces(mesh$ib))
}

## whether each edge of a mesh is shared by two faces in opposite directions
is_closed <- function(mesh) {
  edges <- do.call(rbind, lapply(mesh_faces(mesh), function(face) {
    cbind(face, c(face[-1], face[1]))
  }))
  forward <- paste(edges[, 1], edges[, 2])
  !anyDuplicated(forward) && setequal(forward, paste(edges[, 2], edges[, 1]))
}

## the signed volume enclosed by a mesh, positive when its faces are turned
## outwards
mesh_volume <- function(mesh) {
  v <- t(mesh$vb[1:3, ])
  sum(vapply(mesh_faces(mesh), function(face) {
    sum(vapply(seq(2, length(face) - 1), function(k) {
      det(v[face[c(1, k, k + 1)], ])
    }, numeric(1)))
  }, numeric(1))) / 6
}

## rgl stores the coordinates in single precision
single <- 1e-6

## the red, green and blue components of colours, between 0 and 1
rgb_of <- function(colours) unname(t(grDevices::col2rgb(colours))) / 255

surface_extent <- function(map) {
  landscape_data(map, NULL, rlang::current_env())$surface
}

test_that("som_rgl() draws the landscape and the observations", {
  skip_if_not_installed("rgl")
  local_rgl()
  map <- plotly_map()
  ids <- som_rgl(map, values = iris$Species)
  expect_named(ids, c("surface", "observations", "legend"))
  expect_setequal(rgl::ids3d()$id, c(ids$surface, ids$observations))
  expect_identical(rgl::ids3d("lights")$type, "light")
  surface <- surface_extent(map)
  nx <- length(surface$x)
  ny <- length(surface$y)
  side <- max(diff(range(surface$x)), diff(range(surface$y)))
  ## one quadrilateral per cell, from height 0 to 0.3 side
  vertices <- rgl::rgl.attrib(ids$surface, "vertices")
  expect_identical(nrow(vertices), 4L * (nx - 1L) * (ny - 1L))
  expect_equal(range(vertices[, "x"]), range(surface$x), tolerance = single)
  expect_equal(range(vertices[, "y"]), range(surface$y), tolerance = single)
  expect_equal(range(vertices[, "z"]), c(0, 0.3 * side), tolerance = single)
  ## light valleys, dark ridges
  colours <- unname(rgl::rgl.attrib(ids$surface, "colors")[, 1:3])
  expect_equal(
    colours[which.min(vertices[, "z"]), , drop = FALSE], rgb_of(grey(0.95)),
    tolerance = single
  )
  expect_equal(
    colours[which.max(vertices[, "z"]), , drop = FALSE],
    rgb_of(grey(0.95 - 0.65)),
    tolerance = single
  )
  ## the observations on the surface around their units, coloured by species
  landscape <- landscape_data(map, NULL, rlang::current_env())
  centres <- rgl::rgl.attrib(ids$observations, "vertices")
  expect_equal(
    unname(centres[, 1:2]), landscape$positions,
    tolerance = single
  )
  elevation <- landscape_scale(surface$z, 0.3 * side)
  expect_equal(
    unname(centres[, 3]), elevation(landscape$height) + 0.06,
    tolerance = single
  )
  ## a single radius
  expect_equal(
    unname(rgl::rgl.attrib(ids$observations, "radii")[, 1]), 0.06,
    tolerance = single
  )
  species <- unname(rgl::rgl.attrib(ids$observations, "colors")[, 1:3])
  expect_equal(
    species, rgb_of(hue_colours(3)[iris$Species]),
    tolerance = single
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
  expect_named(ids, c("surface", "observations", "legend"))
  colours <- unname(rgl::rgl.attrib(ids$observations, "colors")[, 1:3])
  expected <- scale_colours(values, range(values, na.rm = TRUE))
  expect_equal(colours, rgb_of(expected), tolerance = single)
  expect_equal(colours[3, ], rep(127 / 255, 3), tolerance = single)
  legend <- observation_colours(values)$legend
  expect_identical(trimws(legend$name), c("5", "6", "7"))
  expect_identical(legend$colour, scale_colours(5:7, c(4.3, 7.9)))
  surface <- surface_extent(map)
  side <- max(diff(range(surface$x)), diff(range(surface$y)))
  heights <- rgl::rgl.attrib(ids$surface, "vertices")[, "z"]
  expect_equal(max(heights), 0.5 * side, tolerance = single)
})

test_that("som_rgl() draws the observations in one colour without values", {
  skip_if_not_installed("rgl")
  local_rgl()
  map <- plotly_map()
  ids <- som_rgl(map)
  expect_named(ids, c("surface", "observations"))
  ## a single colour
  colours <- rgl::rgl.attrib(ids$observations, "colors")
  expect_identical(nrow(colours), 1L)
  expect_equal(
    unname(colours[, 1:3, drop = FALSE]), rgb_of("#333333"),
    tolerance = single
  )
  ids <- som_rgl(map, values = iris$Species, observations = FALSE)
  expect_named(ids, "surface")
  expect_identical(rgl::ids3d()$type, "quads")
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
  mesh <- landscape_mesh(surface, elevation, 0.5)
  expect_true(is_closed(mesh))
  expect_gt(mesh_volume(mesh), 0)
  expect_equal(min(mesh$vb[3, ]), -0.5)
  ## without base, an open surface
  open <- landscape_mesh(surface, elevation, 0)
  expect_false(is_closed(open))
  expect_null(open$it)
  ## the solid exported for 3D printing: two triangles per quadrilateral
  ids <- som_rgl(map, observations = FALSE, base = 0.1)
  expect_named(ids, "surface")
  heights <- unlist(lapply(ids$surface, function(id) {
    rgl::rgl.attrib(id, "vertices")[, "z"]
  }))
  expect_equal(min(heights), -0.1 * side, tolerance = single)
  file <- withr::local_tempfile(fileext = ".stl")
  rgl::writeSTL(file, ids = ids$surface)
  triangles <- 2 * ncol(mesh$ib) + ncol(mesh$it)
  expect_identical(file.size(file), 84 + 50 * triangles)
})

test_that("som_rgl() draws the landscapes of a single row and of other maps", {
  skip_if_not_installed("rgl")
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
    surface, landscape_scale(surface$z, 1), 0.2
  )))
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
  mesh <- landscape_mesh(surface, elevation, 1)
  expect_identical(unique(mesh$vb[3, ]), c(0, -1))
  expect_identical(unique(mesh$material$color), c(grey(0.95), "#BFBFBF"))
  expect_true(is_closed(mesh))
  expect_equal(mesh_volume(mesh), 2)
})

test_that("som_rgl() checks its arguments", {
  skip_if_not_installed("rgl")
  local_rgl()
  map <- plotly_map()
  devices <- rgl::rgl.dev.list()
  ## the message of match.arg() with a single choice depends on R
  expect_error(som_rgl(map, type = "hits"), "surface")
  expect_snapshot(error = TRUE, {
    som_rgl(map, relief = 0)
    som_rgl(map, base = -1)
    som_rgl(map, observations = NA)
    som_rgl(map, values = 1:3)
    som_rgl(map, glyph = "stars")
  })
  ## no device opened
  expect_identical(rgl::rgl.dev.list(), devices)
})
