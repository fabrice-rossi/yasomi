#' @section Main functions:
#'
#' - [som_grid()] creates the prior structure of a map, a rectangular or
#'   hexagonal grid, flat or wrapped into a cylinder or a torus, and
#'   [som_sphere()] a geodesic sphere; [suggest_grid()] suggests the size of
#'   a grid for a data set.
#' - [som_model()] specifies a map: its grid, its neighbourhood, its
#'   annealing schedule, the scaling of vector data, its training algorithm
#'   (the batch algorithm [som_batch()], with optional robust or adaptive
#'   weights, the online algorithm [som_online()] or the median map
#'   [som_median()]) and the initialisation of its prototypes
#'   ([som_init_pca()], [som_init_random()], [som_init_layout()],
#'   [som_init_given()]); its
#'   documentation describes the annealing schedule, the neighbourhood
#'   kernels and the assignment rules. [update()] changes a specification,
#'   [som_tune()] selects its parameters.
#' - [fit()] fits a map to vector data (possibly with missing values, and
#'   with factors, through a formula), to dissimilarities (one or several),
#'   to a kernel matrix (see [as_kernel_matrix()]), to a contingency table
#'   (KORRESP) or to a survey (KDISJ, see [disjunctive_table()]);
#'   [nystrom_data()] approximates large dissimilarities or kernels, and
#'   [reduced_data()] gives the principal coordinates of sparse data.
#' - [quantisation_error()], [topographic_error()], [kaski_lagus_error()]
#'   and [som_energy()] measure the quality of a fitted map,
#'   [training_quality()] along its training; [connectivity()],
#'   [topographic_function()], [trustworthiness()], [co_ranking()] and
#'   [topographic_product()] measure its topology preservation;
#'   [predict()] (e.g. [predict.som_numeric()]) maps new observations to its
#'   units, [som_impute()] imputes missing values and [split_by_unit()] maps
#'   additional variables.
#' - [super_cluster()] groups the units of a map into super-clusters, which
#'   [summary()][summary.som_super_cluster()] describes;
#'   [som_reliability()] assesses the reliability of a map and of its
#'   super-clusters by bootstrap.
#' - [describe_units()] describes the units or the super-clusters by the
#'   variables, [variable_importance()] measures the importance of the
#'   variables, [som_association()] the association of other variables with
#'   the map, and [project_graph()] projects a graph of the observations
#'   onto the map.
#' - The [autoplot()][autoplot.som_fit()] methods of ggplot2 display a fitted
#'   map (hit map, u-matrix, component planes, glyphs of the prototypes or of
#'   the data, labels, projection in the data space, multidimensional
#'   scaling of the prototypes), its prior structure
#'   ([autoplot.som_grid()]), the distances between its prototypes
#'   ([autoplot.som_prototype_dist()], based on [prototype_distances()]) and
#'   the results of the other functions, e.g. [som_tune()]
#'   ([autoplot.som_tune()]). [grid_cells()], [grid_edges()], [u_matrix()]
#'   and [distance_surface()] give their data as data frames, for custom
#'   displays. [colour_code()] colours data with a one-dimensional map.
#' - [som_plotly()] and [som_girafe()] draw the same displays as interactive
#'   figures, with plotly and ggiraph, and [som_rgl()] the landscape of a
#'   map in three dimensions.
#' - [gtm_model()] specifies a generative topographic mapping, the
#'   probabilistic counterpart of the self-organising map, which [fit()]
#'   fits by the EM algorithm to the same data as a map, tables excepted
#'   (see [fit.gtm_model()]), with a Student noise against outliers
#'   ([gtm_robust()]), saliencies of the variables ([gtm_saliency()]) or
#'   multinomial factors. The measures of the maps apply to it,
#'   [responsibilities()], [posterior_means()], [logLik()][logLik.gtm_fit()]
#'   and [magnification()] give its own outputs, and it has displays of its
#'   own ([autoplot()][autoplot.gtm_fit()]).
#' - [kmeans_model()] specifies a k-means, a map without neighbourhood,
#'   which [fit()] applies to the same data as a map, tables excepted, with
#'   the same options of [som_batch()] (see [fit.kmeans_model()]). It is
#'   described as a map and drawn by charts of its clusters
#'   ([autoplot()][autoplot.kmeans_fit()]).
#'
#' @section Vignettes:
#'
#' - `vignette("yasomi", package = "yasomi")`: getting started with the
#'   package;
#' - `vignette("grids", package = "yasomi")`: the prior structures, the
#'   neighbourhood kernels and the annealing of the radii, with their
#'   mathematical definitions;
#' - `vignette("structures", package = "yasomi")`: sheets, cylinders, tori,
#'   spheres, lines and rings, and the data that each suits;
#' - `vignette("quality", package = "yasomi")`: the measures of the quality
#'   and of the topology preservation of a map, and the diagnostics of its
#'   training;
#' - `vignette("clustering", package = "yasomi")`: the super-clusters of a
#'   map and the reliability of a map and of its super-clusters;
#' - `vignette("large-maps", package = "yasomi")`: emergent maps of about a
#'   thousand units;
#' - `vignette("interpretation", package = "yasomi")`: the description of
#'   the units and of the super-clusters by the variables, the importance
#'   of the variables, the geometry of the prototypes and the projection of
#'   graphs onto a map;
#' - `vignette("vectors", package = "yasomi")`: the maps of vector data with
#'   missing values or outliers, and the adaptive weights of the variables;
#' - `vignette("mixed-data", package = "yasomi")`: the maps of numerical
#'   variables and factors, through formulas;
#' - `vignette("dissimilarities", package = "yasomi")`: the maps of
#'   dissimilarity and kernel data, the median map and the maps of several
#'   dissimilarities;
#' - `vignette("contingency", package = "yasomi")`: the maps of contingency
#'   tables (KORRESP) and of surveys (KDISJ);
#' - `vignette("online", package = "yasomi")`: the online training
#'   algorithm and maps of larger data;
#' - `vignette("gtm", package = "yasomi")`: the generative topographic
#'   mapping, compared with the self-organising map;
#' - `vignette("gtm-explained", package = "yasomi")`: a generative
#'   topographic mapping built step by step on data in the plane.
#'
#' @section Package options:
#'
#' - `yasomi.threads`: the number of threads (OpenMP) used to search the
#'   best matching units of vector data, in the batch training, the
#'   assignments of the online training, [predict()] and the quality
#'   measures, and to compute the responsibilities of a generative
#'   topographic mapping (1 by default). The results do not depend on it.
#'   It has no effect when yasomi was compiled without OpenMP support.
#'
"_PACKAGE"

## usethis namespace: start
#' @importFrom stats as.dist dist predict runif
#' @importFrom Rcpp sourceCpp
#' @importFrom rlang .data %||%
#' @useDynLib yasomi, .registration = TRUE
## usethis namespace: end
NULL
