# Snapshots of the base graphics of yasomi, kept as a safety net until the
# graphics move to ggplot2 (#24).

for (grid in names(reference_grids())) {
  test_that(paste("plot.som_grid() draws the grid:", grid), {
    sg <- reference_grids()[[grid]]
    values <- seq_len(sg$size)
    vdiffr::expect_doppelganger(paste("grid", grid), function() plot(sg))
    vdiffr::expect_doppelganger(
      paste("grid", grid, "colours"),
      function() plot(sg, colorValues = values, main = "Values")
    )
    vdiffr::expect_doppelganger(
      paste("grid", grid, "colours with key"),
      function() plot(sg, colorValues = values, withkey = TRUE)
    )
    vdiffr::expect_doppelganger(
      paste("grid", grid, "sizes"),
      function() plot(sg, sizeValues = values / sg$size, col = "blue")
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
      function() plot(fit, with.grid = TRUE, global.scale = TRUE)
    )
    vdiffr::expect_doppelganger(
      paste("map", grid, "barplot centred"),
      function() plot(fit, type = "barplot", barplot.align = "center")
    )
  })

  test_that(paste("component planes, hit maps and u-matrices:", grid), {
    fit <- fit_reference_map("numeric", grid = grid)
    vdiffr::expect_doppelganger(
      paste("component plane", grid),
      function() componentPlane(fit, dim = 2)
    )
    vdiffr::expect_doppelganger(
      paste("hit map", grid),
      function() hitMap(fit)
    )
    vdiffr::expect_doppelganger(
      paste("u-matrix", grid),
      function() umatrix(fit)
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

test_that("plot.somtune() draws the tuning results", {
  data <- reference_data()
  grid <- reference_grids()$hex
  tune <- som.tune(data$train, grid,
    control = som.tunecontrol(grid,
      nradii = 4, innernradii = 10,
      criterion = kaski_lagus_error
    )
  )
  vdiffr::expect_doppelganger("tuning", function() plot(tune))
  vdiffr::expect_doppelganger(
    "tuning absolute",
    function() plot(tune, relative = FALSE, sqrt.quant = FALSE)
  )
  two_dims <- som.tune(data$train, grid,
    control = som.tunecontrol(grid,
      nradii = 2, innernradii = 10,
      kernel = c("gaussian", "linear")
    )
  )
  expect_error(plot(two_dims), class = "yasomi_error_unsupported")
})

test_that("plot.somtune() draws the quantisation errors", {
  skip("plot.somtune() fails with the quantisation criterion (#32)")
  data <- reference_data()
  grid <- reference_grids()$hex
  tune <- som.tune(data$train, grid,
    control = som.tunecontrol(grid, nradii = 4, innernradii = 10)
  )
  vdiffr::expect_doppelganger("tuning quantisation", function() plot(tune))
})

test_that("componentPlane() requires a numerical map", {
  expect_error(componentPlane(fit_reference_map("kernel")),
    class = "yasomi_error_unsupported"
  )
})
