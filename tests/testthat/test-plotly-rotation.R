## An R port of inst/js/plotly-rotation.js: the figure built by plotly
## (plotly_built()) rotated as the page does, to be compared with the figure
## of the map shifted by with_shift().

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

## the positions of the units under a shift of the page
rotation_positions <- function(spec, shift) {
  by <- unlist(spec$start) + shift
  xdim <- spec$xdim
  ydim <- spec$ydim
  u <- seq_len(xdim * ydim) - 1
  columns <- by[1] %% xdim
  rows <- by[2] %% ydim
  column <- u %% xdim
  row <- u %/% xdim
  new_row <- (row - rows) %% ydim
  if (isTRUE(spec$hexagonal)) {
    column <- (column + (row %% 2) / 2 + (rows %% 2) / 2 - (new_row %% 2) / 2) %%
      xdim
  }
  target <- new_row * xdim + (column + columns) %% xdim + 1
  cbind(unlist(spec$x)[target], unlist(spec$y)[target])
}

## the periods of the map, 0 along a direction that does not wrap
rotation_periods <- function(spec) {
  height <- if (isTRUE(spec$hexagonal)) sqrt(3) / 2 else 1
  wrap <- unlist(spec$wrap)
  c(if (wrap[1]) spec$xdim else 0, if (wrap[2]) spec$ydim * height else 0)
}

## the copies along the periods of a point within the frame of the units
## widened by `margin`
rotation_copies <- function(spec, units, point, margin) {
  periods <- rotation_periods(spec)
  margin <- unlist(margin) + 1e-3
  xlim <- range(units[, 1]) + c(-1, 1) * margin[1]
  ylim <- range(units[, 2]) + c(-1, 1) * margin[2]
  k <- expand.grid(x = -2:2, y = -2:2)
  copies <- cbind(point[1] + k$x * periods[1], point[2] + k$y * periods[2])
  inside <- copies[, 1] >= xlim[1] & copies[, 1] <= xlim[2] &
    copies[, 2] >= ylim[1] & copies[, 2] <= ylim[2]
  unique(copies[inside, , drop = FALSE])
}

## a key of a point modulo the periods
rotation_key <- function(spec, point) {
  periods <- rotation_periods(spec)
  reduced <- ifelse(periods > 0, point %% pmax(periods, 1), point)
  reduced <- ifelse(periods > 0 & reduced > periods - 1e-6,
    reduced - periods, reduced
  )
  paste(round(reduced * 1e4), collapse = ",")
}

## the units within a thousandth of the nearest one
rotation_nearest <- function(units, point) {
  distances <- sqrt((units[, 1] - point[1])^2 + (units[, 2] - point[2])^2)
  which(distances <= min(distances) + 1e-3)
}

## the pieces of coordinates separated by NA, identical ones once
rotation_pieces <- function(x, y) {
  x <- unlist(lapply(x, function(v) if (is.null(v)) NA else v))
  y <- unlist(lapply(y, function(v) if (is.null(v)) NA else v))
  gap <- is.na(x) | is.na(y)
  group <- cumsum(gap)[!gap]
  rows <- split(which(!gap), group)
  pieces <- unname(lapply(rows, function(i) cbind(x[i], y[i])))
  pieces[!duplicated(lapply(pieces, c))]
}

## the centre of a piece, its last vertex left out when it closes it
rotation_centre <- function(piece) {
  n <- nrow(piece)
  if (n > 1 && all(piece[n, ] == piece[1, ])) {
    piece <- piece[-n, , drop = FALSE]
  }
  colMeans(piece)
}

## the coordinates of a trace rotated by `by`; a trace of periodic points
## gives them as a set, with their tooltips (see u_matrix_plotly())
rotated_trace <- function(trace, spec, by, margin) {
  before <- rotation_positions(spec, c(0, 0))
  after <- rotation_positions(spec, by)
  moved <- after - before
  n <- length(trace$x)
  given <- unlist(trace$meta$unit_of)
  if (length(given) != n) {
    given <- unlist(trace$meta$units)
  }
  if (isTRUE(trace$meta$periodic)) {
    x <- unlist(trace$x)
    y <- unlist(trace$y)
    units <- !is.na(given)
    points <- cbind(x[units] + moved[given[units], 1],
      y[units] + moved[given[units], 2],
      tip = which(units)
    )
    between <- which(!units)
    keys <- vapply(between, function(i) rotation_key(spec, c(x[i], y[i])), "")
    copies <- lapply(between[!duplicated(keys)], function(i) {
      copies <- rotation_copies(spec, after, c(x[i], y[i]) + moved[1, ], margin)
      cbind(copies, tip = rep(i, nrow(copies)))
    })
    points <- rbind(points, do.call(rbind, copies))
    return(point_set(points[, 1], points[, 2], trace$hovertext[points[, 3]]))
  }
  lines <- identical(trace$fill, "toself") ||
    grepl("lines", trace$mode %||% "")
  if (lines && length(given) != n) {
    pieces <- rotation_pieces(trace$x, trace$y)
    return(unlist(lapply(pieces, function(piece) {
      lapply(rotation_nearest(before, rotation_centre(piece)), function(u) {
        sweep(piece, 2, moved[u, ], "+")
      })
    }), recursive = FALSE))
  }
  x <- unlist(lapply(trace$x, function(v) if (is.null(v)) NA else v))
  y <- unlist(lapply(trace$y, function(v) if (is.null(v)) NA else v))
  units <- vapply(seq_len(n), function(i) {
    if (is.na(x[i]) || is.na(y[i])) {
      return(NA_integer_)
    }
    if (length(given) == n && !is.na(given[i])) {
      return(as.integer(given[i]))
    }
    rotation_nearest(before, c(x[i], y[i]))[1]
  }, 1L)
  cbind(x + moved[units, 1], y + moved[units, 2])
}

## the points of a trace as a sorted set, with their tooltips
point_set <- function(x, y, text = NULL) {
  text <- if (length(text) == length(x)) unlist(text) else ""
  sort(paste(sprintf("%.3f %.3f", x + 0, y + 0), text))
}

## the vertices of the paths of the shapes on the map, identical ones
## once, rotated by `by`, with their fill colours; the periodic ones
## (see u_matrix_plotly()) at their copies within the frame of the units
rotated_shapes <- function(shapes, spec, by, margin = NULL) {
  before <- rotation_positions(spec, c(0, 0))
  after <- rotation_positions(spec, by)
  moved <- after - before
  shapes <- Filter(function(shape) identical(shape$type, "path"), shapes)
  periodic <- vapply(shapes, function(shape) {
    identical(shape$name, "yasomi-periodic")
  }, NA)
  keys <- vapply(seq_along(shapes), function(i) {
    shape <- shapes[[i]]
    where <- if (periodic[i]) {
      rotation_key(spec, rotation_centre(shape_vertices(shape)))
    } else {
      shape$path
    }
    paste(where, shape$fillcolor %||% "")
  }, "")
  keep <- !duplicated(keys)
  unlist(Map(function(shape, periodic) {
    piece <- shape_vertices(shape)
    centre <- rotation_centre(piece)
    offsets <- if (periodic) {
      copies <- rotation_copies(spec, after, centre + moved[1, ], margin)
      sweep(copies, 2, centre)
    } else {
      moved[rotation_nearest(before, centre), , drop = FALSE]
    }
    lapply(seq_len(nrow(offsets)), function(k) {
      sweep(piece, 2, offsets[k, ], "+")
    })
  }, shapes[keep], periodic[keep]), recursive = FALSE)
}

## the vertices of the path of a shape, with its fill colour
shape_vertices <- function(shape) {
  numbers <- regmatches(
    shape$path, gregexpr("-?[0-9.]+(e-?[0-9]+)?", shape$path)
  )[[1]]
  structure(matrix(as.numeric(numbers), ncol = 2, byrow = TRUE),
    fill = shape$fillcolor %||% ""
  )
}

## whether two lists of pieces hold the same pieces (and fill colours),
## within `tol`
same_pieces <- function(a, b, tol = 2e-4) {
  key <- function(piece) {
    paste(c(round(c(piece), 2), attr(piece, "fill")), collapse = " ")
  }
  a <- a[!duplicated(vapply(a, key, ""))]
  b <- b[!duplicated(vapply(b, key, ""))]
  found <- function(piece, others) {
    any(vapply(others, function(other) {
      identical(dim(other), dim(piece)) &&
        identical(attr(other, "fill"), attr(piece, "fill")) &&
        max(abs(other - piece)) < tol
    }, NA))
  }
  all(vapply(a, found, NA, others = b)) && all(vapply(b, found, NA, others = a))
}

## checks a figure rotated by `by` against the figure of the shifted map
expect_rotation <- function(map, by, ...) {
  built <- plotly_built(som_plotly(map, ...))
  spec <- built$layout$meta$rotation
  margin <- built$layout$meta$periodic$margin
  start <- map$model$grid$shift %||% c(0L, 0L)
  shifted <- plotly_built(som_plotly(with_shift(map, by = start + by), ...))
  expect_length(built$data, length(shifted$data))
  for (i in seq_along(built$data)) {
    trace <- built$data[[i]]
    expected <- shifted$data[[i]]
    if (length(trace$x) == 0L) {
      next
    }
    rotated <- rotated_trace(trace, spec, by, margin)
    if (is.character(rotated)) {
      expect_identical(rotated, point_set(
        unlist(expected$x), unlist(expected$y), expected$hovertext
      ))
    } else if (is.list(rotated)) {
      expect_true(
        same_pieces(rotated, rotation_pieces(expected$x, expected$y)),
        label = paste("the pieces of trace", i)
      )
    } else {
      expect_equal(rotated[, 1], unlist(expected$x), tolerance = 1e-6)
      expect_equal(rotated[, 2], unlist(expected$y), tolerance = 1e-6)
    }
  }
  if (length(built$layout$shapes)) {
    expect_true(same_pieces(
      rotated_shapes(built$layout$shapes, spec, by, margin),
      lapply(shifted$layout$shapes, shape_vertices)
    ), label = "the shapes")
  }
}

## the names of the buttons added to the toolbar, plotly's own ones (strings)
## left out
toolbar_buttons <- function(figure) {
  buttons <- Filter(is.list, figure$x$config$modeBarButtonsToAdd)
  vapply(buttons, `[[`, "", "name")
}

rotation_map <- function(grid) {
  set.seed(3)
  fit(som_model(grid), scale(iris[1:4]))
}

test_that("som_plotly() rotates a ring, a cylinder or a torus", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("htmlwidgets")
  map <- rotation_map(som_grid(8, 6, topology = "hexagonal", wrap = "both"))
  figure <- som_plotly(map, type = "u_matrix")
  scripts <- figure_scripts(figure)
  expect_true(any(grepl("yasomiRotation", scripts, fixed = TRUE)))
  ## the buttons of the toolbar
  expect_identical(
    toolbar_buttons(figure), c("Rotate the map", "Reset the rotation")
  )
  buttons <- Filter(is.list, figure$x$config$modeBarButtonsToAdd)
  expect_match(buttons[[1]]$click, "yasomiRotation.toggle()", fixed = TRUE)
  expect_match(buttons[[2]]$click, "yasomiRotation.reset()", fixed = TRUE)
  ## the grid
  spec <- plotly_built(figure)$layout$meta$rotation
  expect_equal(spec$xdim, 8)
  expect_equal(spec$ydim, 6)
  expect_true(spec$hexagonal)
  expect_identical(unlist(spec$wrap), c(TRUE, TRUE))
  expect_identical(unlist(spec$start), c(0L, 0L))
  expect_equal(
    cbind(unlist(spec$x), unlist(spec$y)),
    unname(map$model$grid$pts),
    tolerance = 1e-6
  )
  ## the button of the selection kept on a linked map
  flowers <- crosstalk::SharedData$new(iris, group = "rotation")
  figure <- som_plotly(map, link = flowers)
  expect_identical(
    toolbar_buttons(figure),
    c("Clear the selection", "Rotate the map", "Reset the rotation")
  )
  ## the shift of a shifted map
  shifted <- with_shift(map, by = c(3, 1))
  spec <- plotly_built(som_plotly(shifted))$layout$meta$rotation
  expect_identical(unlist(spec$start), c(3L, 1L))
  ## not a flat map, a sphere, the smooth u-matrix nor a projection
  no_rotation <- function(object, ...) {
    figure <- som_plotly(object, ...)
    expect_length(toolbar_buttons(figure), 0L)
    expect_null(plotly_built(figure)$layout$meta$rotation)
  }
  no_rotation(rotation_map(som_grid(4, 3)))
  no_rotation(rotation_map(som_sphere(1)))
  no_rotation(map, type = "u_matrix", form = "smooth")
  no_rotation(map, type = "projection")
})

test_that("the rotation of the page draws the shifted map", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("htmlwidgets")
  torus <- rotation_map(som_grid(8, 6, topology = "hexagonal", wrap = "both"))
  groups <- cutree(hclust(prototype_distances(torus), "ward.D2"), 3)
  for (by in list(c(1, 0), c(0, 1), c(5, 3), c(-2, -1))) {
    expect_rotation(torus, by, borders = groups)
    expect_rotation(torus, by, type = "u_matrix", form = "polygon")
    expect_rotation(torus, by, type = "u_matrix", form = "full")
    expect_rotation(torus, by, type = "gradient")
    expect_rotation(torus, by, type = "prototypes", glyph = "stars")
  }
  ## from a shifted map, with the points of the observations
  shifted <- with_shift(torus, by = c(3, 1))
  flowers <- crosstalk::SharedData$new(iris, group = "rotation")
  expect_rotation(shifted, c(2, 1), type = "data", link = flowers)
  ## a rectangular cylinder, its columns only
  cylinder <- rotation_map(som_grid(7, 4, wrap = "horizontal"))
  expect_rotation(cylinder, c(3, 0), type = "components")
  expect_rotation(cylinder, c(-1, 0), type = "labels")
  expect_rotation(cylinder, c(2, 0), type = "u_matrix", form = "full")
  ## a hexagonal cylinder that wraps vertically, by two rows
  vertical <- rotation_map(
    som_grid(5, 6, topology = "hexagonal", wrap = "vertical")
  )
  expect_rotation(vertical, c(0, 2), type = "u_matrix", form = "full")
  expect_rotation(vertical, c(0, -4), borders = rep(1:3, each = 10))
  ## the cells of the components in the arguments of the menu move with
  ## the map, as those of the map
  built <- plotly_built(som_plotly(cylinder, type = "components"))
  spec <- built$layout$meta$rotation
  shifted <- plotly_built(som_plotly(
    with_shift(cylinder, by = c(3, 0)),
    type = "components"
  ))
  args <- function(figure) {
    figure$layout$updatemenus[[1]]$buttons[[2]]$args
  }
  shapes <- Find(function(arg) !is.null(arg$shapes), args(built))$shapes
  expected <- Find(function(arg) !is.null(arg$shapes), args(shifted))$shapes
  expect_true(same_pieces(
    rotated_shapes(shapes, spec, c(3, 0)), lapply(expected, shape_vertices)
  ))
})
