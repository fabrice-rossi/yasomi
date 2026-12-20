# Helpers of the tests of the displays of ggiraph (#148, #157).

#' The interactive layer of a figure of som_girafe(ggplot = TRUE): its
#' data, once built, with the tooltips and the units (data_id)
#' @noRd
hover_data <- function(plot, layer = length(plot$layers)) {
  expect_true(inherits(plot$layers[[layer]]$geom, "GeomInteractive") ||
    any(grepl("^GeomInteractive", class(plot$layers[[layer]]$geom))))
  ggplot2::layer_data(plot, layer)
}

#' The tooltip of each unit in the data of an interactive layer
#' @noRd
unit_tooltips <- function(data, size) {
  first <- !duplicated(data$data_id) & !is.na(data$data_id)
  tooltips <- character(size)
  tooltips[as.integer(data$data_id[first])] <- data$tooltip[first]
  tooltips
}
