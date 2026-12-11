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
  its training algorithm
  ([`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md))
  and the initialisation of its prototypes
  ([`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
  [`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
  [`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md));
  its documentation describes the annealing schedule, the neighbourhood
  kernels and the assignment rules.
  [`update()`](https://rdrr.io/r/stats/update.html) changes a
  specification,
  [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
  selects its parameters.

- [`fit()`](https://generics.r-lib.org/reference/fit.html) fits a map to
  vector data, to dissimilarities or to a kernel matrix (see
  [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)).

- [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)
  and
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
  measure the quality of a fitted map;
  [`predict()`](https://rdrr.io/r/stats/predict.html) (e.g.
  [`predict.som_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md))
  maps new observations to its units and
  [`split_by_unit()`](https://fabrice-rossi.github.io/yasomi/reference/split_by_unit.md)
  maps additional variables.

- The
  [autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
  methods of ggplot2 display a fitted map (hit map, u-matrix, component
  planes, glyphs of the prototypes or of the data, projection in the
  data space), its prior structure
  ([`autoplot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md)),
  the distances between its prototypes
  ([`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md),
  based on
  [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md))
  and the results of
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

- [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)
  specifies a batch k-means, which
  [`fit()`](https://generics.r-lib.org/reference/fit.html) applies to
  vector data or to a kernel matrix.

## Vignettes

- [`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md):
  getting started with the package;

- [`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md):
  the prior structures, the neighbourhood kernels and the annealing of
  the radii, with their mathematical definitions;

- [`vignette("dissimilarities", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md):
  the maps of dissimilarity and kernel data.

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
