#' @section Main functions:
#'
#' - [som_grid()] creates the prior structure of a map, a rectangular or
#'   hexagonal grid.
#' - [som_model()] specifies a map: its grid, its neighbourhood, its
#'   annealing schedule, its training algorithm ([som_batch()]) and the
#'   initialisation of its prototypes ([som_init_pca()],
#'   [som_init_random()], [som_init_given()]); its documentation describes
#'   the annealing schedule, the neighbourhood kernels and the assignment
#'   rules. [update()] changes a specification, [som_tune()] selects its
#'   parameters.
#' - [fit()] fits a map to vector data, to dissimilarities or to a kernel
#'   matrix (see [as_kernel_matrix()]).
#' - [quantisation_error()] and [kaski_lagus_error()] measure the quality of a
#'   fitted map; [predict()] (e.g. [predict.som_numeric()]) maps new observations
#'   to its units and [split_by_unit()] maps additional variables.
#' - [plot.som_fit()], [u_matrix()], [component_plane()], [hit_map()],
#'   [plot.som_grid()] and [distance.grid()] display a fitted map, based on
#'   [prototype_distances()] for the distances between the prototypes of
#'   neighbouring units; [colour_code()] colours data with a one-dimensional
#'   map.
#' - [kmeans_model()] specifies a batch k-means, which [fit()] applies to
#'   vector data or to a kernel matrix.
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
#' @importFrom grDevices heat.colors rainbow
#' @importFrom graphics axis barplot layout locator par plot.new plot.window
#'   polygon rect strheight
#' @importFrom proxy as.dist dist
#' @importFrom stats cov.wt prcomp predict princomp runif
#' @importFrom Rcpp sourceCpp
#' @useDynLib yasomi, .registration = TRUE
## usethis namespace: end
NULL
