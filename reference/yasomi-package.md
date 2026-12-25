# yasomi: Yet Another Self-Organising Map Implementation

Fits self-organising maps (SOM), as described by Kohonen (2001)
[doi:10.1007/978-3-642-56927-2](https://doi.org/10.1007/978-3-642-56927-2)
, and generative topographic mappings (GTM), as described by Bishop,
Svensén and Williams (1998)
[doi:10.1162/089976698300017953](https://doi.org/10.1162/089976698300017953)
, behind a single interface that also covers the k-means. The three
models are fitted to numerical data with missing values, to factors, and
to dissimilarities and kernels, following Hammer and Hasenfuss (2010)
[doi:10.1162/NECO_a_00012](https://doi.org/10.1162/NECO_a_00012) and
Boulet, Jouve, Rossi and Villa (2008)
[doi:10.1016/j.neucom.2007.12.026](https://doi.org/10.1016/j.neucom.2007.12.026)
. Maps are also fitted to contingency tables and surveys, following
Cottrell, Ibbou and Letrémy (2004)
[doi:10.1016/j.neunet.2004.07.010](https://doi.org/10.1016/j.neunet.2004.07.010)
. They are laid on grids, cylinders, tori and spheres, and trained by
batch or online algorithms, with variants that resist outliers or select
the variables. Fitted maps are assessed by measures of quantisation and
of topology preservation and by bootstrap, clustered, described by the
variables, and displayed with 'ggplot2', 'plotly', 'ggiraph' and 'rgl'.
The methods follow the conventions of 'tidymodels', and a 'tidyclust'
model is provided.

## Main functions

- [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  creates the prior structure of a map, a rectangular or hexagonal grid,
  flat or wrapped into a cylinder or a torus, and
  [`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md)
  a geodesic sphere;
  [`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md)
  suggests the size of a grid for a data set.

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
  vector data (possibly with missing values, and with factors, through a
  formula), to dissimilarities (one or several), to a kernel matrix (see
  [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)),
  to a contingency table (KORRESP) or to a survey (KDISJ, see
  [`disjunctive_table()`](https://fabrice-rossi.github.io/yasomi/reference/disjunctive_table.md));
  [`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md)
  approximates large dissimilarities or kernels, and
  [`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)
  gives the principal coordinates of sparse data.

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
  [`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md),
  [`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)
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

- [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  and
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
  draw the same displays as interactive figures, with plotly and
  ggiraph, and
  [`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)
  the landscape of a map in three dimensions.

- [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
  specifies a generative topographic mapping, the probabilistic
  counterpart of the self-organising map, which
  [`fit()`](https://generics.r-lib.org/reference/fit.html) fits by the
  EM algorithm to the same data as a map, tables excepted (see
  [`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)),
  with a Student noise against outliers
  ([`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md)),
  saliencies of the variables
  ([`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md))
  or multinomial factors. The measures of the maps apply to it,
  [`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
  [`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
  [logLik()](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md)
  and
  [`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md)
  give its own outputs, and it has displays of its own
  ([autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md)).

- [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)
  specifies a k-means, a map without neighbourhood, which
  [`fit()`](https://generics.r-lib.org/reference/fit.html) applies to
  the same data as a map, tables excepted, with the same options of
  [`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md)
  (see
  [`fit.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)).
  It is described as a map and drawn by charts of its clusters
  ([autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md)).

## Vignettes

- [`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md):
  getting started with the package;

- [`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md):
  the prior structures, the neighbourhood kernels and the annealing of
  the radii, with their mathematical definitions;

- [`vignette("structures", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/structures.md):
  sheets, cylinders, tori, spheres, lines and rings, and the data that
  each suits;

- [`vignette("quality", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md):
  the measures of the quality and of the topology preservation of a map,
  and the diagnostics of its training;

- [`vignette("clustering", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md):
  the super-clusters of a map and the reliability of a map and of its
  super-clusters;

- [`vignette("large-maps", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/large-maps.md):
  emergent maps of about a thousand units;

- [`vignette("interpretation", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/interpretation.md):
  the description of the units and of the super-clusters by the
  variables, the importance of the variables, the geometry of the
  prototypes and the projection of graphs onto a map;

- [`vignette("vectors", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/vectors.md):
  the maps of vector data with missing values or outliers, and the
  adaptive weights of the variables;

- [`vignette("mixed-data", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/mixed-data.md):
  the maps of numerical variables and factors, through formulas;

- [`vignette("dissimilarities", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md):
  the maps of dissimilarity and kernel data, the median map and the maps
  of several dissimilarities;

- [`vignette("contingency", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/contingency.md):
  the maps of contingency tables (KORRESP) and of surveys (KDISJ);

- [`vignette("online", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/online.md):
  the online training algorithm and maps of larger data;

- [`vignette("gtm", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/gtm.md):
  the generative topographic mapping, compared with the self-organising
  map;

- [`vignette("gtm-explained", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/gtm-explained.md):
  a generative topographic mapping built step by step on data in the
  plane.

## Package options

- `yasomi.threads`: the number of threads (OpenMP) used to search the
  best matching units of vector data, in the batch training, the
  assignments of the online training,
  [`predict()`](https://rdrr.io/r/stats/predict.html) and the quality
  measures, and to compute the responsibilities of a generative
  topographic mapping (1 by default). The results do not depend on it.
  It has no effect when yasomi was compiled without OpenMP support.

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
