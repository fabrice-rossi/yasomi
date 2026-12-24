# yasomi: Yet Another Self-Organising Map Implementation

Implements Kohonen's Self-Organising Map (SOM) with a batch training
algorithm, for numerical data, for dissimilarity data (relational SOM)
and for kernel data (kernel SOM), with data weights, Heskes' assignment
rule and automated parameter tuning. Also provides batch k-means
variants and visualisations of fitted maps (u-matrix, component planes,
hit maps, colour coding of the prior structure).

## Main functions

- [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  creates the prior structure of a map, a rectangular or hexagonal grid.

- [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  specifies a map: its grid, its neighbourhood, its annealing schedule,
  the scaling of vector data, its training algorithm (the batch
  algorithm
  [`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
  with optional robust or adaptive weights, the online algorithm
  [`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md)
  or the median map
  [`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md))
  and the initialisation of its prototypes
  ([`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
  [`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
  [`som_init_layout()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
  [`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md));
  its documentation describes the annealing schedule, the neighbourhood
  kernels and the assignment rules.
  [`update()`](https://rdrr.io/r/stats/update.html) changes a
  specification,
  [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
  selects its parameters.

- [`fit()`](https://generics.r-lib.org/reference/fit.html) fits a map to
  vector data (possibly with missing values), to dissimilarities (one or
  several), to a kernel matrix (see
  [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md))
  or to a contingency table (KORRESP).

- [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md),
  [`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md),
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
  and
  [`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md)
  measure the quality of a fitted map,
  [`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)
  along its training;
  [`connectivity()`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md),
  [`topographic_function()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_function.md),
  [`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)
  and
  [`topographic_product()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_product.md)
  measure its topology preservation;
  [`predict()`](https://rdrr.io/r/stats/predict.html) (e.g.
  [`predict.som_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md))
  maps new observations to its units,
  [`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md)
  imputes missing values and
  [`split_by_unit()`](https://fabrice-rossi.github.io/yasomi/reference/split_by_unit.md)
  maps additional variables.

- [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
  groups the units of a map into super-clusters, which
  [summary()](https://fabrice-rossi.github.io/yasomi/reference/summary.som_super_cluster.md)
  describes;
  [`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
  assesses the reliability of a map and of its super-clusters by
  bootstrap.

- [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
  describes the units or the super-clusters by the variables,
  [`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)
  measures the importance of the variables,
  [`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md)
  the association of other variables with the map, and
  [`project_graph()`](https://fabrice-rossi.github.io/yasomi/reference/project_graph.md)
  projects a graph of the observations onto the map.

- The
  [autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
  methods of ggplot2 display a fitted map (hit map, u-matrix, component
  planes, glyphs of the prototypes or of the data, labels, projection in
  the data space, multidimensional scaling of the prototypes), its prior
  structure
  ([`autoplot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md)),
  the distances between its prototypes
  ([`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md),
  based on
  [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md))
  and the results of the other functions, e.g.
  [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
  ([`autoplot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_tune.md)).
  [`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md),
  [`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md),
  [`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)
  and
  [`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)
  give their data as data frames, for custom displays.
  [`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md)
  colours data with a one-dimensional map.

- [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
  specifies a generative topographic mapping, the probabilistic
  counterpart of the self-organising map, which
  [`fit()`](https://generics.r-lib.org/reference/fit.html) fits to
  vector data by the EM algorithm (see
  [`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)):
  the measures and the displays of the maps apply to it, and
  [`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
  [`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
  [logLik()](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md)
  and
  [`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md)
  give its own outputs.

- [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)
  specifies a k-means, a map without neighbourhood, which
  [`fit()`](https://generics.r-lib.org/reference/fit.html) applies to
  the same data as a map, tables excepted, with the same options of
  [`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md)
  (see
  [`fit.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)).

## Vignettes

- [`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md):
  getting started with the package;

- [`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md):
  the prior structures, the neighbourhood kernels and the annealing of
  the radii, with their mathematical definitions;

- [`vignette("quality", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md):
  the measures of the quality and of the topology preservation of a map,
  and the diagnostics of its training;

- [`vignette("clustering", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md):
  the super-clusters of a map and the reliability of a map and of its
  super-clusters;

- [`vignette("interpretation", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/interpretation.md):
  the description of the units and of the super-clusters by the
  variables, the importance of the variables, the geometry of the
  prototypes and the projection of graphs onto a map;

- [`vignette("vectors", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/vectors.md):
  the maps of vector data with missing values or outliers, and the
  adaptive weights of the variables;

- [`vignette("dissimilarities", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md):
  the maps of dissimilarity and kernel data, the median map and the maps
  of several dissimilarities;

- [`vignette("contingency", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/contingency.md):
  the maps of contingency tables (KORRESP);

- [`vignette("online", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/online.md):
  the online training algorithm and maps of larger data;

- [`vignette("gtm", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/gtm.md):
  the generative topographic mapping, compared with the self-organising
  map.

## Package options

- `yasomi.threads`: the number of threads (OpenMP) used to search the
  best matching units of vector data, in the batch training, the
  assignments of the online training,
  [`predict()`](https://rdrr.io/r/stats/predict.html) and the quality
  measures (1 by default). The results do not depend on it. It has no
  effect when yasomi was compiled without OpenMP support.

## See also

Useful links:

- <https://fabrice-rossi.github.io/yasomi/>

- <https://github.com/fabrice-rossi/yasomi>

- Report bugs at <https://github.com/fabrice-rossi/yasomi/issues>

## Author

**Maintainer**: Fabrice Rossi <Fabrice.Rossi@apiacoa.org>
([ORCID](https://orcid.org/0000-0003-4638-1286)) \[copyright holder\]

Authors:

- Fabrice Rossi <Fabrice.Rossi@apiacoa.org>
  ([ORCID](https://orcid.org/0000-0003-4638-1286)) \[copyright holder\]
