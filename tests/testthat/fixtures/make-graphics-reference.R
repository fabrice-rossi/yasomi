## Reference values of the base graphics of yasomi 0.3.0.9000 (phase 5b of the
## modernisation), recorded before they were replaced by the data layer of the
## ggplot2 graphics. test-graphics-data.R checks that the data layer gives the
## same values.
##
## Run from the package root, on the commit that introduced this script (the
## base graphics are removed afterwards):
##   Rscript tests/testthat/fixtures/make-graphics-reference.R
## Never rerun it later.
##
## The prototypes are fixed matrices, not fitted maps: the values depend only
## on the distances between the prototypes and on the grid.

pkgload::load_all(quiet = TRUE)

graphics_reference_grids <- list(
  rect_5x4 = list(xdim = 5, ydim = 4, topology = "rectangular"),
  hex_5x4 = list(xdim = 5, ydim = 4, topology = "hexagonal"),
  hex_4x5 = list(xdim = 4, ydim = 5, topology = "hexagonal"),
  rect_2x2 = list(xdim = 2, ydim = 2, topology = "rectangular"),
  hex_2x3 = list(xdim = 2, ydim = 3, topology = "hexagonal"),
  rect_6x1 = list(xdim = 6, ydim = 1, topology = "rectangular"),
  hex_1x5 = list(xdim = 1, ydim = 5, topology = "hexagonal")
)

## the values given to plot.som_grid() by plot.som_prototype_dist(): the
## function is replaced in the namespace (where S3 dispatch finds it first)
## while the values are captured
captured <- NULL
capture_grid_plot <- function(x, colour_values = NA, ...) {
  captured <<- list(pts = x$pts, xdim = x$xdim, ydim = x$ydim,
                    topology = x$topology, values = colour_values)
  invisible(NULL)
}
yasomi_ns <- asNamespace("yasomi")
original_plot_grid <- get("plot.som_grid", envir = yasomi_ns)
replace_grid_plot <- function(f) {
  if (bindingIsLocked("plot.som_grid", yasomi_ns)) {
    unlockBinding("plot.som_grid", yasomi_ns)
  }
  assign("plot.som_grid", f, envir = yasomi_ns)
  registerS3method("plot", "som_grid", f, envir = yasomi_ns)
}
replace_grid_plot(capture_grid_plot)

record <- function(expr) {
  tryCatch(expr, error = function(e) {
    structure(list(message = conditionMessage(e)), class = "reference_error")
  })
}

set.seed(20261211)
results <- lapply(graphics_reference_grids, function(spec) {
  grid <- som_grid(spec$xdim, spec$ydim, topology = spec$topology)
  prototypes <- matrix(stats::rnorm(grid$size * 3), ncol = 3)
  pd <- new_som_prototype_dist(c(stats::dist(prototypes)), grid)
  fake_map <- structure(list(model = list(grid = grid)),
                        class = c("som_numeric", "som_fit"))
  plotted <- lapply(c(mean = "mean", full = "full"), function(mode) {
    captured <<- NULL
    record({
      plot(pd, mode = mode)
      captured
    })
  })
  surfaces <- list(
    mean = record(distance.grid(pd, mode = "mean")),
    full = record(distance.grid(pd, mode = "full")),
    mean_interp = record(distance.grid(pd, mode = "mean", nxo = 9, nyo = 7)),
    full_interp = record(distance.grid(pd, mode = "full", nxo = 11)),
    mean_outer = record(distance.grid(pd, mode = "mean", outer = TRUE))
  )
  list(
    spec = spec,
    prototypes = prototypes,
    pts = grid$pts,
    plotted = plotted,
    surfaces = surfaces,
    lines = record(grid2lines(fake_map, grid$pts))
  )
})

replace_grid_plot(original_plot_grid)

reference <- list(
  yasomi_version = as.character(utils::packageVersion("yasomi")),
  r_version = R.version.string,
  date = as.character(Sys.Date()),
  results = results
)
saveRDS(reference, "tests/testthat/fixtures/graphics-reference.rds",
        version = 3)
