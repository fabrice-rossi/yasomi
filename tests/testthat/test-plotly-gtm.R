## The displays of plotly of a GTM (#157): the traces and the layout of the
## built figures. The responsibilities drawn on a click are computed by a
## script (inst/js/plotly-responsibilities.js, checked headless against
## latent_smooth()); its port in R here checks that the figure holds what
## it needs.

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

## a GTM of the helper data, with named observations
plotly_gtm <- function(grid = som_grid(8, 6, topology = "hexagonal"), ...) {
  data <- gtm_data()
  rownames(data) <- paste0("flower ", seq_len(nrow(data)))
  small_gtm(grid, data, ...)
}

## the values of a heatmap or contour trace of a built figure, row by row
grid_values <- function(trace) {
  as.vector(t(trace$z))
}

## the traces of a built figure marked by meta$gtm_role
role_trace <- function(figure, role) {
  marked <- Filter(
    function(trace) identical(trace$meta$gtm_role, role),
    figure$data
  )
  expect_length(marked, 1L)
  marked[[1]]
}

## the smoothing of inst/js/plotly-responsibilities.js, written in R from
## the information of the figure
page_smooth <- function(meta, x, y, observation) {
  dimension <- meta$dimension
  centres <- matrix(unlist(meta$centres), ncol = dimension, byrow = TRUE)
  if (dimension == 3L) {
    points <- matrix(unlist(meta$points), ncol = 3L, byrow = TRUE) *
      meta$scale
  } else {
    positions <- cbind(rep(x, times = length(y)), rep(y, each = length(x)))
    points <- cbind(
      positions[, 1] - meta$offset[[1]],
      if (is.null(meta$line)) positions[, 2] - meta$offset[[2]] else meta$line
    )
  }
  periods <- unlist(meta$periods)
  squared <- 0
  for (axis in seq_len(dimension)) {
    difference <- outer(points[, axis], centres[, axis], "-")
    if (periods[axis] > 0) {
      difference <- periods[axis] / pi *
        abs(sin(pi * difference / periods[axis]))
    }
    squared <- squared + difference^2
  }
  weights <- exp(-squared / (2 * meta$sd^2)) * (squared <= meta$cutoff^2)
  values <- numeric(nrow(centres))
  values[unlist(meta$units[[observation]]) + 1L] <-
    unlist(meta$values[[observation]])
  as.vector(weights %*% values) / rowSums(weights)
}

test_that("som_plotly() draws the displays of a GTM (#157)", {
  skip_if_not_installed("plotly")
  map <- plotly_gtm()
  size <- map$model$grid$size
  types <- c(
    "means", "responsibilities", "magnification", "mass", "components",
    "prototypes", "projection"
  )
  for (type in types) {
    figure <- som_plotly(map, type = type, observation = 2) |>
      suppressWarnings(classes = "yasomi_warning_unused_argument")
    built <- plotly_built(figure)
    ## the tooltips of the units at the units, except on the means
    hover <- Filter(function(trace) {
      length(trace$hovertext) == size && identical(trace$type, "scatter")
    }, built$data)
    if (type == "means") {
      expect_length(hover, 0L)
    } else {
      expect_true(length(hover) >= 1L)
      expect_match(hover[[1]]$hovertext[3], "^<b>Unit 3</b>")
    }
    ## the scripts: the responsibilities on the means, the tooltips of the
    ## glyphs, the touch screens last
    scripts <- figure_scripts(figure)
    expect_identical(
      responsibility_script() %in% scripts, type == "means"
    )
  }
  ## the training is that of autoplot()
  expect_s3_class(som_plotly(map, type = "training"), "plotly")
  ## the method of the GTM, not that of the self-organising maps
  expect_snapshot(error = TRUE, {
    som_plotly(map, type = "hits")
  })
})

test_that("the smooth surfaces of a GTM are coded heatmaps (#157)", {
  skip_if_not_installed("plotly")
  map <- plotly_gtm()
  grid <- map$model$grid
  figure <- plotly_built(som_plotly(map, type = "mass"))
  surface <- figure$data[[1]]
  expect_identical(surface$type, "heatmap")
  display <- gtm_display(map, "mass", list(form = "smooth"), character())
  nodes <- plotly_nodes(display$data$x, display$data$y)
  expect_equal(unlist(surface$x), nodes$x)
  expect_equal(unlist(surface$y), nodes$y)
  ## integers, in steps of about a ten-thousandth of the range
  z <- grid_values(surface)
  expect_true(all(z == round(z)))
  values <- display$data$mass[nodes$rows]
  limits <- range(values)
  step <- 10^(floor(log10(diff(limits))) - 3)
  expect_equal(z * step, values, tolerance = step)
  expect_equal(c(surface$zmin, surface$zmax), limits / step)
  ## the colour bar gives the values
  ticks <- unlist(surface$colorbar$tickvals) * step
  expect_equal(unlist(surface$colorbar$ticktext), format_values(ticks))
  expect_true(all(ticks >= limits[1] & ticks <= limits[2]))
  ## the mass of each unit in the tooltips
  hover <- figure$data[[2]]
  expect_equal(cbind(unlist(hover$x), unlist(hover$y)), unname(grid$pts))
  mass <- colSums(responsibilities(map))
  expect_match(hover$hovertext[5], paste0(
    "posterior mass: ", format_values(mass[5]), "$"
  ))
  ## in cells, shapes under the tooltips, which carry the colour bar
  figure <- plotly_built(som_plotly(map, type = "mass", form = "cells"))
  expect_length(figure$layout$shapes, grid$size)
  expect_equal(unlist(figure$data[[1]]$marker$color), mass)
})

test_that("plotly_nodes() keeps one node in two of fine surfaces (#157)", {
  x <- seq(0, 4, by = 0.1)
  y <- seq(0, 2, by = 0.1)
  positions <- cbind(rep(x, times = length(y)), rep(y, each = length(x)))
  nodes <- plotly_nodes(positions[, 1], positions[, 2])
  expect_equal(nodes$x, x[seq(1, 41, by = 2)])
  expect_equal(nodes$y, y[seq(1, 21, by = 2)])
  expect_equal(
    positions[nodes$rows, ],
    cbind(rep(nodes$x, times = length(nodes$y)), rep(nodes$y, each = 21))
  )
  ## coarser surfaces, or an even number of nodes, are kept whole
  coarse <- plotly_nodes(rep(seq(0, 4, by = 0.25), 3), rep(1:3, each = 17))
  expect_identical(coarse$rows, seq_len(51))
  even <- plotly_nodes(rep(seq(0, 3.9, by = 0.1), 3), rep(1:3, each = 40))
  expect_identical(even$rows, seq_len(120))
})

test_that("the magnification of a GTM is drawn in the bands of autoplot() (#157)", {
  skip_if_not_installed("plotly")
  map <- plotly_gtm()
  figure <- plotly_built(som_plotly(map, type = "magnification"))
  bands <- figure$data[[1]]
  expect_identical(bands$type, "contour")
  surface <- magnification_surface(map)
  breaks <- magnification_breaks(surface$magnification)
  n <- length(breaks) - 1L
  expect_identical(bands$contours$end, 1000 * n)
  expect_identical(bands$contours$size, 1000)
  expect_identical(unlist(bands$colorbar$tickvals), 1000 * (0:n))
  expect_identical(
    unlist(bands$colorbar$ticktext),
    format(breaks, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)
  )
  ## each factor in its band, in thousandths of a band
  nodes <- plotly_nodes(surface$x, surface$y)
  values <- surface$magnification[nodes$rows]
  position <- grid_values(bands) / 1000
  band <- findInterval(values, breaks, all.inside = TRUE)
  expect_true(all(position >= band - 1 - 1e-3 & position <= band + 1e-3))
  at_break <- breaks[band] + (position - band + 1) *
    (breaks[band + 1L] - breaks[band])
  expect_equal(at_break, values, tolerance = 1e-3)
  ## in cells, a logarithmic scale labelled by the factors
  factors <- magnification(map)
  figure <- plotly_built(som_plotly(map,
    type = "magnification", form = "cells"
  ))
  hover <- figure$data[[1]]
  expect_equal(unlist(hover$marker$color), log10(factors))
  ticks <- log_ticks(factors)
  expect_equal(unlist(hover$marker$colorbar$tickvals), ticks$tickvals)
  expect_equal(10^ticks$tickvals, as.numeric(ticks$ticktext),
    tolerance = 1e-3
  )
})

test_that("the responsibilities of a GTM show the posterior mean (#157)", {
  skip_if_not_installed("plotly")
  map <- plotly_gtm()
  figure <- plotly_built(som_plotly(map,
    type = "responsibilities", observation = "flower 4", tooltip = "value"
  ))
  row <- responsibilities(map)[4, ]
  expect_match(
    figure$data[[2]]$hovertext[7],
    paste0("responsibility: ", format_values(row[7]), "$")
  )
  dot <- figure$data[[3]]
  expect_equal(
    c(dot$x, dot$y), unlist(posterior_means(map)[4, c("x", "y")]),
    ignore_attr = TRUE
  )
  expect_identical(dot$hovertext, "<b>flower 4</b><br>posterior mean")
})

test_that("the component planes of a GTM switch variables by a menu (#157)", {
  skip_if_not_installed("plotly")
  map <- plotly_gtm()
  size <- map$model$grid$size
  figure <- plotly_built(som_plotly(map, type = "components"))
  variables <- colnames(map$prototypes)
  p <- length(variables)
  ## a heatmap per variable, the fade, the tooltips
  expect_length(figure$data, p + 2L)
  types <- vapply(figure$data, `[[`, "", "type")
  expect_identical(types, c(rep("heatmap", p + 1L), "scatter"))
  visible <- vapply(figure$data, function(trace) !isFALSE(trace$visible), NA)
  expect_identical(visible, c(TRUE, rep(FALSE, p - 1L), TRUE, TRUE))
  fade <- figure$data[[p + 1L]]
  expect_identical(fade$name, "fade")
  expect_false(fade$showscale)
  menu <- figure$layout$updatemenus[[1]]
  expect_identical(menu$name, "yasomi-components")
  r_squared <- gtm_r_squared(map, NULL)
  expect_identical(
    vapply(menu$buttons, `[[`, "", "label"),
    sprintf("%s (R\u00b2 %.2f)", variables, r_squared)
  )
  ## the third button shows the third plane and its tooltips
  button <- menu$buttons[[3]]
  expect_identical(button$method, "restyle")
  expect_identical(unlist(button$args[[2]]), c(seq_len(p), p + 2L) - 1L)
  shown <- unlist(button$args[[1]]$visible)
  expect_identical(shown, c(seq_len(p) == 3L, TRUE))
  tooltips <- button$args[[1]]$hovertext
  expect_true(all(vapply(tooltips[seq_len(p)], is.null, NA)))
  expect_match(tooltips[[p + 1L]][2], paste0(
    "<b>", variables[3], ": ", format_values(map$prototypes[2, 3]), "</b>"
  ))
  expect_identical(button$args[[1]]$meta[[p + 1L]]$highlight, 3L)
  ## the values of the third plane
  display <- gtm_display(map, "components", list(
    form = "smooth", common_scale = FALSE, order = "data", fade = TRUE
  ), character())
  plane <- display$data[display$data$variable == variables[3], ]
  nodes <- plotly_nodes(plane$x, plane$y)
  heatmap <- figure$data[[3]]
  step <- 10^(floor(log10(diff(range(plane$value[nodes$rows])))) - 3)
  expect_equal(grid_values(heatmap) * step, plane$value[nodes$rows],
    tolerance = step
  )
  expect_identical(heatmap$colorbar$title$text, variables[3])
  ## the fade, from the posterior mass
  ## in thousandths
  expect_lte(
    max(abs(grid_values(fade) / 1000 - fade_alpha(plane$density[nodes$rows]))),
    5e-4 + 1e-12
  )
  ## no fade, a common scale
  figure <- plotly_built(som_plotly(map,
    type = "components", fade = FALSE, common_scale = TRUE
  ))
  expect_length(figure$data, p + 1L)
  limits <- vapply(figure$data[seq_len(p)], function(trace) {
    c(trace$zmin, trace$zmax) * 10^(floor(log10(diff(range(
      display$data$value
    )))) - 3)
  }, numeric(2))
  expect_equal(limits[, 1], limits[, 4])
  expect_identical(figure$data[[1]]$colorbar$title$text, "value")
  ## in cells, the fade covers the cells of every variable
  figure <- plotly_built(som_plotly(map, type = "components", form = "cells"))
  shapes <- figure$layout$shapes
  expect_length(shapes, 2L * size)
  faded <- vapply(shapes[size + seq_len(size)], `[[`, "", "fillcolor")
  expect_true(all(startsWith(faded, "rgba(255,255,255,")))
  button <- figure$layout$updatemenus[[1]]$buttons[[2]]
  expect_identical(button$args[[2]]$shapes[size + seq_len(size)], shapes[
    size + seq_len(size)
  ])
  figure <- plotly_built(som_plotly(map,
    type = "components", form = "cells", fade = FALSE
  ))
  expect_length(figure$layout$shapes, size)
  ## without the data, neither R squared nor fade
  bare <- without_coarse_warning(fit(
    gtm_model(som_grid(8, 6, topology = "hexagonal")), gtm_data(),
    keep_data = FALSE
  ))
  figure <- plotly_built(som_plotly(bare, type = "components"))
  expect_length(figure$data, p + 1L)
  expect_identical(
    vapply(figure$layout$updatemenus[[1]]$buttons, `[[`, "", "label"),
    variables
  )
})

test_that("the planes of a GTM of principal coordinates give the variables", {
  skip_if_not_installed("plotly")
  data <- gtm_data()
  grid <- som_grid(8, 6, topology = "hexagonal")
  ## all the axes: the figure of the GTM of the data
  map <- small_gtm(grid, reduced_data(data, rank = 4))
  reference <- small_gtm(grid, data)
  for (form in c("smooth", "cells")) {
    expect_equal(
      plotly_built(som_plotly(map, type = "components", form = form))$data,
      plotly_built(som_plotly(reference, type = "components", form = form))$
        data
    )
  }
  ## a wide map: the glyphs of the variables of the planes
  withr::local_seed(1)
  x <- matrix(stats::rnorm(200 * 120), 200)
  x[, 1:3] <- x[, 1:3] + rep(c(0, 4), each = 100)
  colnames(x) <- paste0("w", 1:120)
  wide <- small_gtm(som_grid(6, 5), reduced_data(x, rank = 3))
  figure <- plotly_built(
    som_plotly(wide, type = "components", variables = c("w7", "w2"))
  )
  hover <- figure$data[[length(figure$data)]]
  expect_identical(unlist(hover$meta$variables), c("w7", "w2"))
  expect_identical(hover$meta$highlight, 1L)
  expect_match(unlist(hover$hovertext)[1], paste0(
    "<b>w7: ", format_values(original_prototypes(wide, 7)[1, 1]), "</b>"
  ), fixed = TRUE)
  button <- figure$layout$updatemenus[[1]]$buttons[[2]]
  expect_identical(button$args[[1]]$meta[[3]]$highlight, 2L)
})

test_that("the posterior means of a GTM describe the observations (#157)", {
  skip_if_not_installed("plotly")
  map <- plotly_gtm()
  n <- length(map$unit)
  size <- map$model$grid$size
  colour <- factor(rep(c("a", "b"), length.out = n))
  groups <- rep(1:3, length.out = size)
  figure <- som_plotly(map, colour = colour, borders = groups, labels = TRUE)
  built <- plotly_built(figure)
  data <- built$data
  ## the background, the responsibilities, the levels, the labels, the
  ## borders
  background <- role_trace(built, "background")
  expect_identical(background$type, "contour")
  heatmap <- role_trace(built, "responsibilities")
  expect_false(heatmap$visible)
  dot <- role_trace(built, "mean")
  expect_false(dot$visible)
  levels <- Filter(function(trace) !is.null(trace$meta$observations), data)
  expect_length(levels, 2L)
  expect_identical(vapply(levels, `[[`, "", "name"), c("a", "b"))
  means <- posterior_means(map)
  rows <- which(colour == "b")
  expect_identical(unlist(levels[[2]]$meta$observations), rows - 1L)
  expect_equal(unlist(levels[[2]]$x), means$x[rows])
  expect_equal(unlist(levels[[2]]$meta$unit_of), unname(map$unit[rows]))
  largest <- apply(responsibilities(map), 1, max)
  i <- rows[2]
  expect_identical(levels[[2]]$hovertext[2], paste0(
    "<b>flower ", i, "</b><br>unit ", map$unit[i], ", responsibility ",
    format_values(largest[i]), ", group ", groups[map$unit[i]],
    "<br>colour: b"
  ))
  ## the glyph of the prototype of the unit of each observation
  expect_length(levels[[2]]$customdata, length(rows))
  labels <- Filter(function(trace) identical(trace$mode, "text"), data)[[1]]
  expect_identical(unlist(labels$text), paste("flower", seq_len(n)))
  expect_identical(data[[length(data)]]$line$width, 3)
  expect_identical(
    built$layout$title$text,
    "Click an observation to draw its responsibilities"
  )
  ## numerical colours: one trace with its colour bar
  built <- plotly_built(som_plotly(map, colour = seq_len(n)))
  levels <- Filter(
    function(trace) !is.null(trace$meta$observations),
    built$data
  )
  expect_length(levels, 1L)
  expect_equal(unlist(levels[[1]]$marker$color), seq_len(n))
  expect_true(levels[[1]]$marker$showscale)
  ## the background in cells, or none
  built <- plotly_built(som_plotly(map, form = "cells"))
  expect_length(built$layout$shapes, size)
  bar <- role_trace(built, "background")
  expect_equal(unlist(bar$marker$color), log10(magnification(map)))
  built <- plotly_built(som_plotly(map, background = "none", tooltip = NULL))
  expect_length(built$layout$shapes, 1L)
  expect_length(Filter(function(trace) {
    identical(trace$meta$gtm_role, "background")
  }, built$data), 0L)
  levels <- Filter(
    function(trace) !is.null(trace$meta$observations),
    built$data
  )
  expect_null(levels[[1]]$customdata)
  expect_identical(levels[[1]]$hovertext[1], paste0(
    "<b>flower 1</b><br>unit ", map$unit[1], ", responsibility ",
    format_values(largest[1])
  ))
})

test_that("the figure holds the responsibilities of the observations (#157)", {
  skip_if_not_installed("plotly")
  grids <- list(
    hexagonal = som_grid(8, 6, topology = "hexagonal"),
    torus = som_grid(8, 6, topology = "hexagonal", wrap = "both"),
    ring = som_grid(10, 1, wrap = "horizontal"),
    sphere = som_sphere(2)
  )
  for (name in names(grids)) {
    map <- plotly_gtm(grids[[name]])
    grid <- map$model$grid
    built <- plotly_built(som_plotly(map))
    meta <- built$layout$meta$responsibilities
    r <- responsibilities(map)
    ## the units of at least a thousandth of the largest responsibility
    for (i in c(1L, 17L)) {
      kept <- unlist(meta$units[[i]]) + 1L
      expect_identical(kept, which(r[i, ] >= 1e-3 * max(r[i, ])))
      expect_equal(unlist(meta$values[[i]]), signif(r[i, kept], 4))
    }
    expect_identical(unlist(meta$names), paste("flower", seq_len(nrow(r))))
    ## the smoothing of the page from the figure is that of the display
    heatmap <- role_trace(built, "responsibilities")
    x <- unlist(heatmap$x)
    y <- unlist(heatmap$y)
    nodes <- responsibility_nodes(grid)
    expect_equal(x, nodes$x)
    expect_equal(y, nodes$y)
    stored <- numeric(ncol(r))
    stored[unlist(meta$units[[17]]) + 1L] <- unlist(meta$values[[17]])
    latent <- if (is_sphere(grid)) {
      round(1000 * nodes$latent) / 1000
    } else {
      nodes$latent
    }
    expected <- as.vector(latent_smooth(map, matrix(stored), latent, 0.5))
    expect_equal(page_smooth(meta, x, y, 17L), expected, tolerance = 1e-6)
    ## close to the smoothing of all the responsibilities
    exact <- as.vector(latent_smooth(map, matrix(r[17, ]), nodes$latent, 0.5))
    expect_equal(page_smooth(meta, x, y, 17L), exact, tolerance = 0.02)
  }
})

test_that("the responsibilities are drawn at half the nodes of fine maps (#157)", {
  grid <- som_grid(24, 18)
  nodes <- responsibility_nodes(grid)
  expect_equal(c(length(nodes$x), length(nodes$y)), surface_nodes(grid, 5))
  ## coarse surfaces of large maps are kept
  large <- som_grid(100, 60)
  per_unit <- magnification_nodes(large)
  expect_lt(per_unit, 6)
  expect_equal(
    length(responsibility_nodes(large)$x), surface_nodes(large, per_unit)[1]
  )
})

test_that("the displays of plotly of a GTM link their observations (#157)", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("crosstalk")
  map <- plotly_gtm()
  shared <- crosstalk::SharedData$new(data.frame(id = seq_along(map$unit)))
  for (type in c("means", "projection")) {
    figure <- som_plotly(map, type = type, link = shared)
    expect_linked_selection(figure)
  }
  built <- plotly_built(som_plotly(map, link = shared))
  levels <- Filter(
    function(trace) !is.null(trace$meta$observations),
    built$data
  )
  expect_identical(unlist(levels[[1]]$key), as.character(seq_along(map$unit)))
  expect_snapshot(error = TRUE, {
    som_plotly(map, link = shared, new_data = gtm_data()[1:5, ])
  })
  expect_warning(
    som_plotly(map, type = "mass", link = shared),
    class = "yasomi_warning_unused_argument"
  )
})

test_that("the displays of plotly of a GTM draw borders and spheres (#157)", {
  skip_if_not_installed("plotly")
  map <- plotly_gtm()
  size <- map$model$grid$size
  groups <- rep(1:2, each = size / 2)
  built <- plotly_built(som_plotly(map, type = "mass", borders = groups))
  borders <- built$data[[length(built$data)]]
  segments <- clip_segments(
    grid_borders(map$model$grid, groups), latent_outline(map$model$grid)
  )
  expect_equal(unlist(borders$x), as.vector(rbind(
    segments$x, segments$xend, NA
  )))
  ## no cells behind the glyphs of a GTM, switched by buttons
  built <- plotly_built(som_plotly(map, type = "prototypes"))
  expect_false(any(vapply(built$data, function(trace) {
    identical(trace$line$color, "#D9D9D9")
  }, NA)))
  menus <- vapply(built$layout$updatemenus, `[[`, "", "name")
  expect_true("yasomi-glyphs" %in% menus)
  built <- plotly_built(som_plotly(map, type = "prototypes", glyph = "bars"))
  menus <- vapply(built$layout$updatemenus, `[[`, "", "name")
  expect_false("yasomi-glyphs" %in% menus)
  ## the map of a sphere under a white mask
  sphere <- plotly_gtm(som_sphere(2))
  built <- plotly_built(som_plotly(sphere, type = "magnification"))
  expect_identical(built$layout$shapes[[1]]$fillrule, "evenodd")
  meta <- plotly_built(som_plotly(sphere))$layout$meta$responsibilities
  expect_identical(meta$dimension, 3L)
  expect_false(anyNA(unlist(meta$points)))
})

test_that("som_plotly() draws relational GTMs (#157)", {
  skip_if_not_installed("plotly")
  data <- gtm_data()
  rownames(data) <- paste0("flower ", seq_len(nrow(data)))
  grid <- som_grid(8, 6, topology = "hexagonal")
  vector <- small_gtm(grid, data)
  kernel_map <- small_gtm(grid, as_kernel_matrix(tcrossprod(data)))
  ## the prototypes of the kernel GTM have no glyph
  parts <- c("observations", "group", "value")
  for (type in c("means", "responsibilities", "magnification", "mass")) {
    options <- list(type = type, tooltip = parts)
    if (type == "responsibilities") options$observation <- 1
    figure <- plotly::plotly_build(
      rlang::exec(som_plotly, kernel_map, !!!options)
    )$x
    expected <- plotly::plotly_build(
      rlang::exec(som_plotly, vector, !!!options)
    )$x
    expect_identical(length(figure$data), length(expected$data))
    for (k in seq_along(figure$data)) {
      expect_equal(figure$data[[k]]$x, expected$data[[k]]$x, tolerance = 1e-8)
      expect_equal(figure$data[[k]]$z, expected$data[[k]]$z, tolerance = 1e-6)
      expect_identical(figure$data[[k]]$hovertext, expected$data[[k]]$hovertext)
    }
  }
})
