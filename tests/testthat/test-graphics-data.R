## The data layer of the graphics against the values of the base graphics of
## yasomi 0.3.0.9000, recorded in fixtures/graphics-reference.rds by
## fixtures/make-graphics-reference.R (never regenerated).

graphics_reference <- function() {
  readRDS(test_path("fixtures", "graphics-reference.rds"))$results
}

## the distances between the prototypes of a recorded case
graphics_reference_distances <- function(case) {
  grid <- som_grid(case$spec$xdim, case$spec$ydim,
    topology = case$spec$topology
  )
  new_som_prototype_dist(c(stats::dist(case$prototypes)), grid)
}

## a surface recorded as list(x, y, z) in the long form of distance_surface()
surface_as_long <- function(surface) {
  data.frame(
    x = rep(surface$x, times = length(surface$y)),
    y = rep(surface$y, each = length(surface$x)),
    distance = as.vector(surface$z)
  )
}

## The surface of the u-matrix interpolated as distance_surface() did
## before #206: the recorded surfaces of distance.grid() check this
## interpolation (terrain_interp(), still used by the smooth component
## planes), while distance_surface() smooths the distances between
## neighbouring prototypes since #206.
interpolated_surface <- function(pd, form = "mean", nx = NULL, ny = NULL,
                                 outer = FALSE) {
  grid <- attr(pd, "grid")
  single_row <- all(grid$pts[, 2] == grid$pts[1, 2])
  rows <- if (is.null(ny)) 3L else ny
  values <- u_matrix(pd, form = form)
  if (grid$topology == "rectangular") {
    lattice_x <- sort(unique(values$x))
    lattice_y <- sort(unique(values$y))
    if (is.null(nx) && is.null(ny) && !outer) {
      values <- values[order(values$y, values$x), ]
      return(data.frame(
        x = values$x, y = values$y, distance = values$distance,
        row.names = NULL
      ))
    }
    xo <- if (is.null(nx)) {
      lattice_x
    } else {
      seq(min(lattice_x), max(lattice_x), length.out = nx)
    }
    yo <- if (is.null(ny)) {
      lattice_y
    } else {
      seq(min(lattice_y), max(lattice_y), length.out = ny)
    }
  } else {
    refinement <- if (form == "mean") 2 else 4
    xo <- seq(min(grid$pts[, 1]), max(grid$pts[, 1]),
      length.out = nx %||% (refinement * grid$xdim + 1)
    )
    yo <- seq(min(grid$pts[, 2]), max(grid$pts[, 2]),
      length.out = ny %||% (refinement * grid$ydim + 1)
    )
  }
  if (outer) {
    xo <- c(min(xo) - 0.5, xo, max(xo) + 0.5)
    yo <- c(min(yo) - 0.5, yo, max(yo) + 0.5)
  }
  if (single_row) {
    yo <- grid$pts[1, 2] +
      if (rows > 1L) seq(-0.5, 0.5, length.out = rows) else 0
  }
  continued <- periodic_values(
    grid, cbind(values$x, values$y), values$distance
  )
  surface <- interpolated_nodes(
    continued$points, continued$values, xo,
    if (single_row) grid$pts[1, 2] else yo,
    delta = if (form == "mean") 1.1 else 0.6,
    depth = choose_depth(nrow(continued$points))
  )
  if (single_row) {
    surface <- rep(surface, times = length(yo))
  }
  data.frame(
    x = rep(xo, times = length(yo)),
    y = rep(yo, each = length(xo)),
    distance = surface
  )
}

## values interpolated by terrain_interp() at the nodes of a regular grid
interpolated_nodes <- function(points, values, xo, yo, delta, depth) {
  model <- terrain_interp(points, values, depth, delta)
  as.vector(stats::predict(model, as.matrix(expand.grid(xo, yo))))
}

## the recorded surfaces of a single row changed deliberately
single_row_changes <- function() {
  c(
    "rect_6x1/mean_interp", "rect_6x1/full_interp", "rect_6x1/mean_outer",
    "hex_1x5/mean", "hex_1x5/mean_interp", "hex_1x5/mean_outer"
  )
}

## values at positions, keyed by the rounded positions
values_by_position <- function(x, y, values) {
  keep <- !is.na(values)
  key <- paste(round(x[keep], 6), round(y[keep], 6))
  stats::setNames(values[keep], key)[order(key)]
}

## the segments of a polyline with NA separators, as sorted point pairs
polyline_segments <- function(lines) {
  n <- nrow(lines)
  starts <- seq_len(n - 1)
  starts <- starts[!is.na(lines[starts, 1]) & !is.na(lines[starts + 1, 1])]
  segment_keys(
    lines[starts, 1], lines[starts, 2],
    lines[starts + 1, 1], lines[starts + 1, 2]
  )
}

segment_keys <- function(x, y, xend, yend) {
  first <- paste(round(x, 6), round(y, 6))
  second <- paste(round(xend, 6), round(yend, 6))
  sort(ifelse(first < second, paste(first, second), paste(second, first)))
}

test_that("the recorded grids are the current grids", {
  for (case in graphics_reference()) {
    pd <- graphics_reference_distances(case)
    expect_equal(attr(pd, "grid")$pts, case$pts)
  }
})

test_that("u_matrix() reproduces the mean distances of the u-matrix", {
  for (case in graphics_reference()) {
    um <- u_matrix(graphics_reference_distances(case))
    expected <- case$plotted$mean
    expect_equal(um$unit, seq_len(nrow(case$pts)))
    expect_equal(cbind(um$x, um$y), unname(case$pts))
    expect_equal(um$distance, expected$values)
  }
})

test_that("u_matrix() reproduces the full u-matrix at half scale", {
  for (case in graphics_reference()) {
    um <- u_matrix(graphics_reference_distances(case), form = "full")
    plotted <- case$plotted$full
    ## the base graphics drew the full u-matrix on a separate grid with
    ## twice as many lines, in which units are one apart
    expected <- values_by_position(
      1 + (plotted$pts[, 1] - 1) / 2, 1 + (plotted$pts[, 2] - 1) / 2,
      plotted$values
    )
    actual <- values_by_position(um$x, um$y, um$distance)
    expect_equal(actual, expected)
    expect_equal(sum(!is.na(um$unit)), nrow(case$pts))
  }
})

test_that("u_matrix() accepts fitted maps", {
  map <- fit_reference_map("numeric")
  expect_equal(u_matrix(map), u_matrix(prototype_distances(map)))
  expect_snapshot(u_matrix(map$model$grid), error = TRUE)
})

test_that("the interpolation of the u-matrix reproduces distance.grid()", {
  calls <- list(
    mean = list(form = "mean"),
    full = list(form = "full"),
    mean_interp = list(form = "mean", nx = 9, ny = 7),
    full_interp = list(form = "full", nx = 11),
    mean_outer = list(form = "mean", outer = TRUE)
  )
  ## deliberate changes, tested below: the full surface of hexagonal grids
  ## with an even number of rows or a single one failed; the subdivision
  ## depth of rectangular grids depended on their number of columns; the
  ## surface of a single row repeated it on lines of the same height
  changed <- c(
    "hex_5x4/full", "hex_5x4/full_interp", "hex_1x5/full",
    "hex_1x5/full_interp", "rect_5x4/full_interp", single_row_changes()
  )
  reference <- graphics_reference()
  for (name in names(reference)) {
    case <- reference[[name]]
    pd <- graphics_reference_distances(case)
    for (call in names(calls)) {
      if (paste0(name, "/", call) %in% changed) {
        next
      }
      expected <- case$surfaces[[call]]
      expect_false(inherits(expected, "reference_error"))
      actual <- do.call(interpolated_surface, c(list(pd), calls[[call]]))
      expect_equal(actual, surface_as_long(expected),
        tolerance = 1e-10, label = paste0(name, "/", call)
      )
    }
  }
})

test_that("the surfaces of a single row repeat the recorded profile", {
  calls <- list(
    mean = list(form = "mean"),
    mean_interp = list(form = "mean", nx = 9, ny = 7),
    full_interp = list(form = "full", nx = 11),
    mean_outer = list(form = "mean", outer = TRUE)
  )
  reference <- graphics_reference()
  for (change in single_row_changes()) {
    parts <- strsplit(change, "/", fixed = TRUE)[[1]]
    case <- reference[[parts[1]]]
    pd <- graphics_reference_distances(case)
    row <- unname(attr(pd, "grid")$pts[1, 2])
    ## distance.grid() gave the values interpolated along the row on every
    ## line, all at the height of the row, but the lines of the outer band
    expected <- case$surfaces[[parts[2]]]
    profile <- expected$z[, which(abs(expected$y - row) < 1e-9)[1]]
    actual <- do.call(interpolated_surface, c(list(pd), calls[[parts[2]]]))
    lines <- if (is.null(calls[[parts[2]]]$ny)) 3 else calls[[parts[2]]]$ny
    expect_equal(unique(actual$y), row + seq(-0.5, 0.5, length.out = lines),
      label = change
    )
    expect_equal(unique(actual$x), expected$x, label = change)
    expect_equal(actual$distance, rep(profile, lines),
      tolerance = 1e-10, label = change
    )
  }
})

test_that("the recorded failures of distance.grid() are fixed", {
  reference <- graphics_reference()
  for (name in c("hex_5x4", "hex_1x5")) {
    case <- reference[[name]]
    expect_s3_class(case$surfaces$full, "reference_error")
    pd <- graphics_reference_distances(case)
    surface <- interpolated_surface(pd, form = "full")
    grid <- attr(pd, "grid")
    ## a single row spreads over three lines
    lines <- if (grid$ydim == 1) 3 else 4 * grid$ydim + 1
    expect_equal(nrow(surface), (4 * grid$xdim + 1) * lines)
    expect_true(all(is.finite(surface$distance)))
  }
})

test_that("the depth of the interpolation follows the number of points", {
  case <- graphics_reference()$rect_5x4
  pd <- graphics_reference_distances(case)
  expected <- surface_as_long(case$surfaces$full_interp)
  ## 63 points: the base graphics used the depth of 9 points, the number of
  ## columns of the full u-matrix
  um <- u_matrix(pd, form = "full")
  old_depth <- interpolated_nodes(cbind(um$x, um$y), um$distance,
    unique(expected$x), unique(expected$y),
    delta = 0.6, depth = choose_depth(9)
  )
  expect_equal(old_depth, expected$distance, tolerance = 1e-10)
  expect_equal(choose_depth(63), 2)
  actual <- interpolated_surface(pd, form = "full", nx = 11)
  expect_equal(actual[c("x", "y")], expected[c("x", "y")])
  expect_false(isTRUE(all.equal(actual$distance, expected$distance)))
})

test_that("grid_edges() gives the segments of grid2lines()", {
  for (case in graphics_reference()) {
    pd <- graphics_reference_distances(case)
    edges <- grid_edges(attr(pd, "grid"))
    expect_equal(
      segment_keys(edges$x, edges$y, edges$xend, edges$yend),
      polyline_segments(case$lines)
    )
    expect_true(all(edges$from < edges$to))
  }
})

test_that("grid_edges() uses the given positions", {
  grid <- som_grid(3, 2, topology = "hexagonal")
  positions <- grid$pts * 2
  edges <- grid_edges(grid, positions = as.data.frame(positions))
  plain <- grid_edges(grid)
  expect_equal(edges[c("from", "to")], plain[c("from", "to")])
  expect_equal(edges$x, 2 * plain$x)
  expect_equal(edges$yend, 2 * plain$yend)
  expect_equal(nrow(plain), 9)
  map <- fit_reference_map("numeric")
  expect_equal(grid_edges(map), grid_edges(map$model$grid))
  expect_snapshot(
    {
      grid_edges(grid, positions = positions[, 1])
      grid_edges(grid, positions = positions[-1, ])
      grid_edges(grid, positions = cbind(positions, 1))
      grid_edges(grid, positions = matrix("a", 6, 2))
      grid_edges(list())
    },
    error = TRUE
  )
})

test_that("grid_cells() gives cells that tile the plane", {
  for (topology in c("rectangular", "hexagonal")) {
    grid <- som_grid(4, 3, topology = topology)
    cells <- grid_cells(grid)
    n_vertices <- if (topology == "rectangular") 4 else 6
    expect_named(cells, c("unit", "x", "y"))
    expect_equal(cells$unit, rep(seq_len(grid$size), each = n_vertices))
    centres <- grid$pts[cells$unit, ]
    radius <- sqrt((cells$x - centres[, 1])^2 + (cells$y - centres[, 2])^2)
    expected <- if (topology == "rectangular") sqrt(2) / 2 else 1 / sqrt(3)
    expect_equal(radius, rep(expected, nrow(cells)))
    ## neighbouring cells share two vertices
    keys <- paste(round(cells$x, 6), round(cells$y, 6))
    shared <- vapply(seq_len(nrow(grid_edges(grid))), function(i) {
      edge <- grid_edges(grid)[i, ]
      length(intersect(
        keys[cells$unit == edge$from],
        keys[cells$unit == edge$to]
      ))
    }, integer(1))
    expect_true(all(shared == 2L))
  }
})

test_that("grid_cells() scales the cells", {
  grid <- som_grid(3, 1)
  cells <- grid_cells(grid, scale = c(1, 0.5, NA))
  expect_equal(unique(cells$unit), 1:2)
  expect_equal(diff(range(cells$x[cells$unit == 2])), 0.5)
  expect_equal(grid_cells(grid, scale = 0)$x, rep(1:3, each = 4))
  map <- fit_reference_map("numeric")
  expect_equal(grid_cells(map), grid_cells(map$model$grid))
  expect_snapshot(
    {
      grid_cells(grid, scale = -1)
      grid_cells(grid, scale = c(1, 2))
      grid_cells(grid, scale = "a")
    },
    error = TRUE
  )
})

## The smooth u-matrix written directly (#206): the distances between
## neighbouring prototypes at the middles of their segments (one mean
## distance at the middle of the diagonals of a square), with all their
## copies across the edges of a cylinder or a torus, smoothed by a Gaussian
## of all of them.
naive_surface <- function(pd, nodes, sigma = 0.3) {
  grid <- attr(pd, "grid")
  pairs <- neighbour_pairs(grid, diagonals = TRUE)
  middles <- (grid$pts[pairs[, 1], , drop = FALSE] +
    grid$pts[pairs[, 2], , drop = FALSE] + attr(pairs, "shift")) / 2
  ## the middles brought back within a period of the first unit, so that
  ## the diagonals of a square across the edges meet
  periods <- grid_periods(grid)
  for (k in which(is.finite(periods))) {
    middles[, k] <- grid$pts[1, k] +
      (middles[, k] - grid$pts[1, k]) %% periods[k]
  }
  key <- paste(round(middles[, 1], 6), round(middles[, 2], 6))
  distances <- tapply(as.matrix(pd)[pairs], key, mean)
  middles <- middles[match(names(distances), key), , drop = FALSE]
  shifts <- as.matrix(expand.grid(
    if (is.finite(periods[1])) periods[1] * (-3:3) else 0,
    if (is.finite(periods[2])) periods[2] * (-3:3) else 0
  ))
  sums <- weights <- numeric(nrow(nodes))
  for (k in seq_len(nrow(shifts))) {
    copies <- sweep(middles, 2, shifts[k, ], "+")
    squared <- outer(nodes[, 1], copies[, 1], "-")^2 +
      outer(nodes[, 2], copies[, 2], "-")^2
    w <- exp(-squared / (2 * sigma^2))
    sums <- sums + drop(w %*% distances)
    weights <- weights + rowSums(w)
  }
  sums / weights
}

test_that("distance_surface() smooths the distances between neighbours (#206)", {
  X <- scale(iris[1:4])
  grids <- list(
    som_grid(6, 5, topology = "hexagonal"), som_grid(6, 5),
    som_grid(6, 4, topology = "hexagonal", wrap = "both"),
    som_grid(5, 4, wrap = "horizontal"), som_grid(5, 4, wrap = "both"),
    som_grid(4, 6, topology = "hexagonal", wrap = "vertical")
  )
  for (grid in grids) {
    map <- fit(som_model(grid), X)
    pd <- prototype_distances(map)
    surface <- distance_surface(map, nx = 23, ny = 17)
    expect_equal(unique(surface$x), seq(
      min(grid$pts[, 1]), max(grid$pts[, 1]),
      length.out = 23
    ))
    expect_equal(unique(surface$y), seq(
      min(grid$pts[, 2]), max(grid$pts[, 2]),
      length.out = 17
    ))
    expect_equal(surface$distance,
      naive_surface(pd, cbind(surface$x, surface$y)),
      tolerance = 1e-7
    )
    ## another standard deviation, about four nodes per unit spacing by
    ## default, half a unit more on every side with outer
    wide <- distance_surface(pd, sigma = 0.5, outer = TRUE)
    expect_equal(nrow(wide), prod(4 * c(grid$xdim, grid$ydim) + 3))
    expect_equal(range(wide$x), range(grid$pts[, 1]) + c(-0.5, 0.5))
    expect_equal(wide$distance,
      naive_surface(pd, cbind(wide$x, wide$y), sigma = 0.5),
      tolerance = 1e-7
    )
  }
})

test_that("the smooth u-matrix does not sag between the units (#206)", {
  ## all the neighbouring prototypes one apart: a flat surface
  grid <- som_grid(8, 6, topology = "hexagonal")
  pd <- new_som_prototype_dist(c(stats::dist(grid$pts)), grid)
  surface <- distance_surface(pd, nx = 50, ny = 40, outer = TRUE)
  expect_equal(surface$distance, rep(1, nrow(surface)))
  ## within the range of the distances, close to the mean u-matrix at the
  ## units
  map <- fit(som_model(grid), scale(iris[1:4]))
  pd <- prototype_distances(map)
  pairs <- neighbour_pairs(grid)
  distances <- as.matrix(pd)[pairs]
  surface <- distance_surface(pd, nx = 50, ny = 40)
  expect_true(all(surface$distance >= min(distances) &
    surface$distance <= max(distances)))
  um <- u_matrix(pd)
  at_units <- edge_smoother(pd, 0.3)(cbind(um$x, um$y))
  expect_lt(
    max(abs(at_units - um$distance)), 0.05 * diff(range(um$distance))
  )
})

test_that("the smooth u-matrix of a single row repeats the row (#206)", {
  X <- scale(iris[1:4])
  for (grid in list(som_grid(6, 1), som_grid(1, 6), som_grid(7, 1, wrap = "horizontal"))) {
    pd <- prototype_distances(fit(som_model(grid), X))
    row <- unname(grid$pts[1, 2])
    surface <- distance_surface(pd, nx = 31)
    expect_equal(unique(surface$y), row + c(-0.5, 0, 0.5))
    profile <- naive_surface(pd, cbind(unique(surface$x), row))
    expect_equal(surface$distance, rep(profile, 3), tolerance = 1e-7)
    expect_equal(unique(distance_surface(pd, ny = 1)$y), row)
  }
})

test_that("the smooth u-matrix of a sphere is smoothed on the sphere (#206)", {
  grid <- som_sphere(2)
  map <- fit(som_model(grid), scale(iris[1:4]))
  pd <- prototype_distances(map)
  surface <- distance_surface(map, nx = 30, ny = 16)
  outline <- sphere_outline(grid)
  nodes <- cbind(surface$x, surface$y)
  inside <- inside_polygon(nodes, outline)
  expect_identical(!is.na(surface$distance), inside)
  ## the Gaussian of the chords to the middles of the arcs, on the sphere
  ## where neighbouring units are one apart on average
  pairs <- neighbour_pairs(grid)
  middles <- grid$sphere[pairs[, 1], ] + grid$sphere[pairs[, 2], ]
  middles <- middles / sqrt(rowSums(middles^2))
  points <- sphere_unmap(grid, nodes[inside, ])
  scale <- grid$diam / pi
  chords <- (2 - 2 * tcrossprod(points, middles)) * scale^2
  weights <- exp(-chords / (2 * 0.3^2))
  expect_equal(
    surface$distance[inside],
    drop(weights %*% as.matrix(pd)[pairs]) / rowSums(weights),
    tolerance = 1e-7
  )
})

test_that("u_matrix() and distance_surface() handle small grids", {
  pd <- new_som_prototype_dist(numeric(0), som_grid(1, 1))
  expect_equal(nrow(u_matrix(pd, form = "full")), 1)
  expect_true(is.nan(u_matrix(pd)$distance))
  pd <- new_som_prototype_dist(c(1, 2, 3), som_grid(3, 1))
  expect_equal(u_matrix(pd)$distance, c(1, 2, 3))
  expect_equal(u_matrix(pd, form = "full")$distance, c(1, 2, 3, 1, 3))
  expect_snapshot(
    {
      distance_surface(pd, nx = 0)
      distance_surface(pd, outer = NA)
      distance_surface(pd, sigma = 0)
    },
    error = TRUE
  )
})

test_that("the boxes of the interpolation hold the points within their bounds", {
  withr::with_seed(2, {
    pts <- cbind(round(runif(300, 0, 10), 1), round(runif(300, 0, 6), 1))
  })
  # a point on the bounds of several boxes, and a box without points
  pts <- rbind(pts, c(5, 3))
  all_boxes <- rbind(boxes(pts, 2, 0.6), c(20, 20, 21, 21))
  inside <- function(box) {
    which(pts[, 1] >= box[1] & pts[, 2] >= box[2] &
      pts[, 1] <= box[3] & pts[, 2] <= box[4])
  }
  members <- box_members(all_boxes, pts)
  expect_identical(members, lapply(seq_len(nrow(all_boxes)), function(i) {
    inside(all_boxes[i, ])
  }))
  expect_identical(members[[nrow(all_boxes)]], integer())
  expect_gt(sum(vapply(members, function(m) 301L %in% m, logical(1))), 1)
})

test_that("the boxes of the interpolation with no point or one point extrapolate (#162)", {
  # points along the diagonal: the boxes of the other corners hold none,
  # and one box holds a single point
  pts <- cbind(c(0, 1, 2, 3, 3.9, 10), c(0, 1, 2, 3, 3.9, 10))
  z <- c(1, 2, 3, 4, 5, 9)
  model <- terrain_interp(pts, z, depth = 1, delta = 0.5)
  members <- box_members(model$boxes, pts)
  expect_identical(lengths(members), c(5L, 0L, 0L, 1L))
  # an empty box interpolates the closest points to its centre: here all
  for (i in 2:3) {
    expect_equal(model$models[[i]]$points, pts[order(
      rowSums((pts - rep(colMeans(matrix(model$boxes[i, ], 2, byrow = TRUE)),
        each = nrow(pts)
      ))^2)
    ), ])
  }
  expect_equal(predict(model, pts), z)
  # the boxes of the other corners hold a single new point each
  expect_true(all(is.finite(predict(model, cbind(c(0, 10), c(10, 0))))))
  # at most `nearest` of them
  single <- terrain_interp(pts, z, depth = 1, delta = 0.5, nearest = 2)
  expect_identical(nrow(single$models[[2]]$points), 2L)
  expect_identical(nrow(single$models[[4]]$points), 1L)
})

test_that("the interpolation reports a singular system", {
  # two equal points: the system of the radial basis functions is singular
  pts <- rbind(c(0, 0), c(0, 0), c(1, 1))
  expect_error(gaussian_rbf_interp(pts, 1:3), "singular")
})

test_that("the borders are the sides shared by cells of different groups", {
  for (topology in c("rectangular", "hexagonal")) {
    grid <- som_grid(5, 4, topology = topology)
    withr::local_seed(1)
    groups <- sample(1:3, 20, replace = TRUE)
    borders <- grid_borders(grid, groups)
    pairs <- which(abs(grid$dist - 1) < 1e-8 & upper.tri(grid$dist), arr.ind = TRUE)
    different <- pairs[groups[pairs[, 1]] != groups[pairs[, 2]], , drop = FALSE]
    expect_identical(nrow(borders), nrow(different))
    expect_true(all(groups[borders$from] != groups[borders$to]))
    expect_true(all(borders$from < borders$to))
    ## both ends of each border are vertices of the two cells
    cells <- grid_cells(grid)
    vertex <- function(unit, x, y) {
      cell <- cells[cells$unit == unit, ]
      any(abs(cell$x - x) < 1e-8 & abs(cell$y - y) < 1e-8)
    }
    for (i in seq_len(nrow(borders))) {
      for (unit in c(borders$from[i], borders$to[i])) {
        expect_true(vertex(unit, borders$x[i], borders$y[i]))
        expect_true(vertex(unit, borders$xend[i], borders$yend[i]))
      }
    }
  }
  map <- fit(som_model(som_grid(3, 2)), matrix(rnorm(20), 10))
  expect_identical(nrow(grid_borders(map, rep(1, 6))), 0L)
  expect_identical(
    grid_borders(map, c("a", "a", "b", "a", "a", "b")),
    grid_borders(map$model$grid, c(1, 1, 2, 1, 1, 2))
  )
  ## the units of no group are in a group of their own, as in the editor of
  ## som_plotly()
  expect_identical(
    grid_borders(map, c(1, 1, NA, 1, NA, NA)),
    grid_borders(map, c(1, 1, 0, 1, 0, 0))
  )
  expect_identical(nrow(grid_borders(map, rep(NA, 6))), 0L)
  expect_snapshot(grid_borders(map, 1:3), error = TRUE)
})
