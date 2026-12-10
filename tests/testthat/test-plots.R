# Snapshots of the base graphics of yasomi, kept as a safety net until the
# graphics move to ggplot2 (#24).

for (grid in names(reference_grids())) {
  test_that(paste("plot.som_grid() draws the grid:", grid), {
    sg <- reference_grids()[[grid]]
    values <- seq_len(sg$size)
    vdiffr::expect_doppelganger(paste("grid", grid), function() plot(sg))
    vdiffr::expect_doppelganger(
      paste("grid", grid, "colours"),
      function() plot(sg, colour_values = values, main = "Values")
    )
    vdiffr::expect_doppelganger(
      paste("grid", grid, "colours with key"),
      function() plot(sg, colour_values = values, with_key = TRUE)
    )
    vdiffr::expect_doppelganger(
      paste("grid", grid, "sizes"),
      function() plot(sg, size_values = values / sg$size, col = "blue")
    )
  })

  test_that(paste("plot.som() draws prototypes and data:", grid), {
    fit <- fit_reference_map("numeric", grid = grid)
    for (type in c("parallel", "stars", "barplot")) {
      vdiffr::expect_doppelganger(
        paste("map", grid, "prototypes", type),
        function() plot(fit, type = type)
      )
    }
    for (type in c("parallel", "stars")) {
      vdiffr::expect_doppelganger(
        paste("map", grid, "data", type),
        function() plot(fit, mode = "data", type = type)
      )
    }
    withr::with_pdf(NULL, {
      expect_error(plot(fit, mode = "data", type = "barplot"),
        class = "yasomi_error_unsupported"
      )
    })
    vdiffr::expect_doppelganger(
      paste("map", grid, "prototypes with grid"),
      function() plot(fit, with_grid = TRUE, global_scale = TRUE)
    )
    vdiffr::expect_doppelganger(
      paste("map", grid, "prototypes with red grid"),
      function() plot(fit, with_grid = TRUE, grid_border = "red")
    )
    vdiffr::expect_doppelganger(
      paste("map", grid, "barplot centred"),
      function() plot(fit, type = "barplot", barplot_align = "center")
    )
  })

  test_that(paste("component planes, hit maps and u-matrices:", grid), {
    fit <- fit_reference_map("numeric", grid = grid)
    vdiffr::expect_doppelganger(
      paste("component plane", grid),
      function() component_plane(fit, dim = 2)
    )
    vdiffr::expect_doppelganger(
      paste("hit map", grid),
      function() hit_map(fit)
    )
    vdiffr::expect_doppelganger(
      paste("u-matrix", grid),
      function() u_matrix(fit)
    )
    pd <- prototype_distances(fit)
    vdiffr::expect_doppelganger(
      paste("prototype distances mean", grid),
      function() plot(pd)
    )
    vdiffr::expect_doppelganger(
      paste("prototype distances full", grid),
      function() plot(pd, mode = "full")
    )
  })
}

test_that("plot.som_tune() draws the tuning results", {
  data <- reference_data()
  grid <- reference_grids()$hex
  model <- som_model(grid, steps = 10)
  radii <- seq(2, 2 / 3 * grid$diam, length.out = 4)
  tune <- som_tune(model, data$train,
    max_radius = radii, criterion = kaski_lagus_error
  )
  vdiffr::expect_doppelganger("tuning", function() plot(tune))
  vdiffr::expect_doppelganger(
    "tuning absolute",
    function() plot(tune, relative = FALSE, sqrt_quant = FALSE)
  )
  two_dims <- som_tune(model, data$train,
    max_radius = radii[1:2], neighbourhood = c("gaussian", "linear")
  )
  expect_error(plot(two_dims), class = "yasomi_error_unsupported")
})

test_that("plot.som_tune() draws the quantisation errors (#32)", {
  data <- reference_data()
  grid <- reference_grids()$hex
  tune <- som_tune(som_model(grid, steps = 10), data$train,
    max_radius = seq(2, 2 / 3 * grid$diam, length.out = 4)
  )
  vdiffr::expect_doppelganger("tuning quantisation", function() plot(tune))
})

test_that("component_plane() requires a numerical map", {
  expect_error(component_plane(fit_reference_map("kernel")),
    class = "yasomi_error_unsupported"
  )
})
