# The landscape of the magnification factors of a GTM, drawn by som_rgl()
# and the "surface" display of som_plotly() (#222).

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

test_that("the landscape of a GTM is that of its magnification factors", {
  for (grid in gtm_grids()) {
    map <- landscape_gtm(grid)
    source <- landscape_source(map, 0.3)
    expect_true(source$log)
    ## at the units, the factors of magnification()
    at_units <- if (is_sphere(grid)) grid$sphere else grid$pts
    expect_equal(10^source$at(at_units), magnification(map))
    ## the observations are at their posterior means
    means <- as.matrix(posterior_means(map))
    if (is_sphere(grid)) {
      expect_equal(rowSums(source$positions^2), rep(1, 50),
        ignore_attr = TRUE
      )
      angles <- sphere_lonlat(grid, source$positions)
      flat <- plane_coordinates(
        angles$lon, angles$lat, grid$projection$name
      ) * grid$projection$scale
      expect_equal(flat, means, ignore_attr = TRUE)
    } else {
      expect_equal(source$positions, means, ignore_attr = TRUE)
    }
  }
  ## the levels of the contour lines are the breaks of the flat display
  factors <- c(0.12, 0.5, 3.4)
  breaks <- magnification_breaks(factors)
  expect_equal(
    10^magnification_levels(log10(factors)),
    breaks[breaks > 0.12 & breaks < 3.4]
  )
  expect_identical(magnification_levels(c(1, 1)), numeric())
  ## the sphere of a mean at its centre takes the mode
  sphere <- som_sphere(1)
  even <- rbind(rep(1 / 12, 12), c(1, rep(0, 11)))
  expect_equal(sphere_means(sphere, even), sphere$sphere[c(1, 1), ])
})

test_that("the landscape follows the units moved by with_shift() (#222)", {
  map <- landscape_gtm(som_grid(8, 1, wrap = "horizontal"))
  moved <- with_shift(map, c(3, 0))
  expect_equal(
    landscape_source(moved, 0.3)$at(moved$model$grid$pts),
    log10(magnification(map))
  )
  landscape <- landscape_data(moved, NULL, rlang::current_env())
  surface <- magnification_surface(moved)
  expect_equal(
    10^as.vector(t(landscape$surface$z)), surface$magnification
  )
  expect_equal(
    surface_heights(landscape$surface, moved$model$grid$pts),
    log10(magnification(map)),
    tolerance = 1e-2
  )
})

test_that("the surfaces in space of a GTM hold its factors (#222)", {
  torus <- landscape_gtm(som_grid(8, 6, wrap = "both"))
  tube <- tube_data(torus, NULL, rlang::current_env())
  ## five nodes per unit spacing
  expect_identical(nrow(tube$vertices), as.integer(40 * 30))
  positions <- as.matrix(expand.grid(
    min(torus$model$grid$pts[, 1]) + (0:39) / 5,
    min(torus$model$grid$pts[, 2]) + (0:29) / 5
  ))
  expect_equal(
    10^tube$value,
    magnification_at(torus, latent_at(torus$model$grid, positions))
  )
  expect_true(all(tube$levels > min(tube$value)))
  sphere <- landscape_gtm(som_sphere(3))
  globe <- globe_data(sphere, NULL, rlang::current_env())
  ## three times finer than the grid
  expect_identical(nrow(globe$vertices), as.integer(10 * 9^2 + 2))
  turned <- globe$vertices %*% sphere$model$grid$projection$rotation
  expect_equal(10^globe$value, magnification_at(sphere, turned))
  expect_equal(
    10^globe$height,
    magnification_at(
      sphere, globe$positions %*% sphere$model$grid$projection$rotation
    )
  )
})

test_that("som_rgl() draws the magnification factors of a GTM (#222)", {
  skip_if_not_installed("rgl")
  skip_if_not_installed("viridisLite")
  local_rgl()
  map <- landscape_gtm()
  ids <- som_rgl(map, values = flower_groups())
  expect_named(ids, c("surface", "contours", "observations", "legend"))
  landscape <- landscape_data(map, NULL, rlang::current_env())
  surface <- landscape$surface
  side <- landscape_side(surface)
  elevation <- landscape_scale(surface$z, 0.3 * side)
  vertices <- rgl::rgl.attrib(ids$surface, "vertices")
  expect_equal(range(vertices[, "z"]), c(0, 0.3 * side), tolerance = rgl_eps)
  ## the spheres on the surface, at the posterior means, their size
  ## following that of the map
  radius <- 0.007 * side
  spheres <- rgl::rgl.attrib(ids$observations, "vertices")
  expect_equal(unname(spheres),
    unname(cbind(
      as.matrix(posterior_means(map)), elevation(landscape$height) + radius
    )),
    tolerance = rgl_eps
  )
  expect_equal(
    unique(as.vector(rgl::rgl.attrib(ids$observations, "radii"))), radius,
    tolerance = rgl_eps
  )
  ## a solid
  ids <- som_rgl(map, observations = FALSE, contours = FALSE, base = 0.1)
  expect_named(ids, "surface")
  ## the surfaces in space
  for (grid in list(
    som_sphere(2), som_grid(6, 5, wrap = "horizontal"),
    som_grid(6, 5, wrap = "both")
  )) {
    expect_named(
      som_rgl(landscape_gtm(grid), relief = 0.2),
      c("surface", "contours", "observations")
    )
  }
  ## it has no u-matrix to smooth
  expect_error(som_rgl(map, sigma = 1), class = "rlib_error_dots_nonempty")
  light <- without_coarse_warning(
    fit(map$model, gtm_data(), keep_data = FALSE)
  )
  expect_snapshot(som_rgl(light), error = TRUE)
})

test_that("som_plotly() draws the landscape of a GTM (#222)", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("viridisLite")
  skip_if_not_installed("htmlwidgets")
  skip_if_not_installed("htmltools")
  map <- landscape_gtm()
  groups <- flower_groups()
  figure <- plotly_built(som_plotly(map, type = "surface", colour = groups))
  types <- vapply(figure$data, `[[`, "", "type")
  expect_identical(types, c("surface", rep("scatter3d", 4)))
  surface <- figure$data[[1]]
  ## the logarithms of the factors in thousandths, one node in two
  nodes <- surface_grid(map$model$grid, 10)
  factors <- magnification_at(map, nodes$latent)
  factors <- matrix(factors, nrow = length(nodes$y), byrow = TRUE)
  odd <- function(x) seq(1, length(x), by = 2)
  factors <- factors[odd(nodes$y), odd(nodes$x)]
  z <- matrix(unlist(surface$z), nrow = nrow(factors), byrow = !is.matrix(
    surface$z
  ))
  expect_equal(z, round(1000 * log10(factors)))
  text <- matrix(unlist(surface$text),
    nrow = nrow(factors), byrow = !is.matrix(surface$text)
  )
  expect_identical(text[1, 1], paste(
    "magnification", format_factors(factors[1, 1])
  ))
  expect_equal(as.numeric(sub("magnification ", "", text)),
    signif(as.vector(factors), 3),
    ignore_attr = TRUE
  )
  ## the colour bar, labelled by the breaks
  levels <- as.numeric(unlist(surface$colorbar$ticktext))
  expect_equal(unlist(surface$colorbar$tickvals), 1000 * log10(levels),
    tolerance = 1e-3
  )
  ## the observations at their posterior means, coloured by group
  points <- figure$data[3:5]
  expect_identical(vapply(points, `[[`, "", "name"), levels(groups))
  means <- posterior_means(map)
  first <- which(groups == "setosa")
  expect_equal(unlist(points[[1]]$x), means$x[first], ignore_attr = TRUE)
  expect_match(points[[1]]$hovertext[[1]], "flower 1")
  ## a grey surface under numerical colours
  numeric <- plotly_built(som_plotly(map, type = "surface", colour = 1:50))
  expect_identical(numeric$data[[1]]$colorscale[[1]][[2]], "#F2F2F2")
  ## the meshes of the surfaces in space
  for (grid in list(som_sphere(2), som_grid(6, 5, wrap = "both"))) {
    curved <- landscape_gtm(grid)
    mesh <- plotly_built(som_plotly(curved, type = "surface"))$data[[1]]
    expect_identical(mesh$type, "mesh3d")
    expect_true(all(unlist(mesh$intensity) %% 1 == 0))
    expect_match(unlist(mesh$text), "^magnification [0-9.]+$")
  }
  expect_warning(som_plotly(map, type = "surface", fade = FALSE),
    class = "yasomi_warning_unused_argument"
  )
  expect_error(som_plotly(map, type = "surface", colour = 1:3),
    class = "yasomi_error_dimension"
  )
  skip_if_not_installed("crosstalk")
  shared <- crosstalk::SharedData$new(as.data.frame(gtm_data()))
  linked <- plotly_built(som_plotly(map, type = "surface", link = shared))
  keyed <- Filter(function(trace) !is.null(trace$key), linked$data)
  expect_length(keyed, 1L)
})
