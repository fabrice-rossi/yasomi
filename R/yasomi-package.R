#' @details
#' yasomi fits self-organising maps (SOM) with the batch algorithm, to vector
#' data, to dissimilarity data (relational SOM) and to kernel matrices
#' (kernel SOM), with data weights, Heskes' assignment rule and automated
#' parameter tuning. It also provides a batch k-means and its kernel version,
#' and visualisations of the fitted maps.
#'
#' @section Main functions:
#'
#' - [somgrid()] creates the prior structure of a map, a rectangular or
#'   hexagonal grid.
#' - [batchsom()] fits a map to vector data ([batchsom.default()]), to
#'   dissimilarities ([batchsom.dist()]) or to a kernel matrix
#'   ([batchsom.kernelmatrix()], see [as.kernelmatrix()]), from prototypes
#'   initialised by [sominit.pca()] or [sominit.random()]; its documentation
#'   describes the annealing schedule, the neighbourhood kernels and the
#'   assignment rules. [som.tune()] selects its parameters.
#' - [error.quantisation()] and [error.kaskilagus()] measure the quality of a
#'   fitted map; [predict()] (e.g. [predict.somnum()]) maps new observations
#'   to its units and [mapToUnit()] maps additional variables.
#' - [plot.som()], [umatrix()], [componentPlane()], [hitMap()],
#'   [plot.som_grid()] and [distance.grid()] display a fitted map, based on
#'   [prototype.distances()] for the distances between the prototypes of
#'   neighbouring units; [colorCode()] colours data with a one dimensional
#'   map.
#' - [batchkmeans()] clusters vector data or a kernel matrix with the batch
#'   k-means algorithm.
#'
#' @section Vignettes:
#'
#' - `vignette("introduction", package = "yasomi")`: an introduction to the
#'   package;
#' - `vignette("grids", package = "yasomi")`: the prior structures and the
#'   neighbourhood kernels, with their mathematical definitions.
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom e1071 allShortestPaths
#' @importFrom grDevices heat.colors rainbow
#' @importFrom graphics axis barplot layout locator par plot.new plot.window
#'   polygon rect strheight
#' @importFrom proxy as.dist dist
#' @importFrom stats cov.wt prcomp predict princomp runif
#' @useDynLib yasomi
## usethis namespace: end
NULL
