#' Colour coding of data with a self-organising map
#'
#' `colour_code()` maps observations to integers in an organised way: close
#' observations should be assigned close integers, and conversely. The
#' coding is obtained by fitting a one-dimensional self-organising map (a
#' chain of `n_colours` units) to the data: the code of an observation is the
#' index of its best matching unit. Its main use is a colour-based linking
#' between views of the data (Vesanto, 2002).
#'
#' @param data a matrix or a data frame of observations.
#' @param n_colours the number of colours, i.e. of units of the map.
#' @param weights optional weights of the observations, as in [fit()].
#' @returns An integer vector with the code, between 1 and `n_colours`, of each
#'   observation.
#' @references Vesanto, J. (2002) *Data Exploration Process Based on the
#'   Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
#'   Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
#'   Computing Series No. 115.
#' @family graphical tools
#' @examples
#' indicators <- c("life_expectancy", "fertility", "internet", "urban")
#' X <- scale(na.omit(countries[indicators]))
#' code <- colour_code(X, 50)
#' pairs(X, bg = hcl.colors(50)[code], pch = 21)
#' @export
colour_code <- function(data, n_colours, weights = NULL) {
  onedimgrid <- som_grid(xdim = n_colours, ydim = 1, topology = "rectangular")
  colorsom <- fit(som_model(onedimgrid, steps = 20), data, weights = weights)
  colorsom$unit
}
