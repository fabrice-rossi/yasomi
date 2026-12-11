# Package index

## Specifying a self-organising map

Functions for describing a map before fitting it: its prior structure,
its neighbourhood kernel and radii, its training algorithm and the
initialisation of its prototypes.

- [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  [`summary(`*`<som_grid>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  [`format(`*`<som_grid>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  [`print(`*`<som_grid>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  : Prior structure of a self-organising map
- [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  : Specify a self-organising map
- [`update(`*`<som_model>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)
  : Change the arguments of a SOM specification
- [`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md)
  : Batch training algorithm of a self-organising map
- [`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  [`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  [`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  [`initial_prototypes()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  : Initialisations of the prototypes of a self-organising map

## Fitting and using a map

Functions for fitting a map to vector data, dissimilarities or a kernel
matrix, assigning new data to its units and describing it.

- [`fit(`*`<som_model>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)
  : Fit a self-organising map to data
- [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)
  [`as.dist(`*`<kernel_matrix>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)
  : Turn a matrix or a dissimilarity matrix into a kernel matrix
- [`predict(`*`<som_numeric>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)
  [`predict(`*`<som_relational>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)
  [`predict(`*`<som_kernel>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)
  : Assign new observations to the units of a self-organising map
- [`augment(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
  [`tidy(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
  [`glance(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
  : Tidy summaries of a fitted self-organising map
- [`format(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md)
  [`print(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md)
  [`summary(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md)
  [`format(`*`<summary_som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md)
  [`print(`*`<summary_som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md)
  : Describe a fitted self-organising map
- [`split_by_unit()`](https://fabrice-rossi.github.io/yasomi/reference/split_by_unit.md)
  : Map additional variables to the units of a self-organising map

## Quality of a map

Functions for measuring the quality of a map and the distances between
its prototypes.

- [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)
  : Quantisation error of a self-organising map
- [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
  : Kaski and Lagus' error measure of a self-organising map
- [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)
  [`as.matrix(`*`<som_prototype_dist>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)
  : Distances between the prototypes of a self-organising map

## Tuning a map

Functions for choosing the parameters of a map by a grid search.

- [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
  [`format(`*`<som_tune>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
  [`print(`*`<som_tune>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
  : Tune the parameters of a self-organising map
- [`autoplot(`*`<som_tune>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_tune.md)
  [`fortify(`*`<som_tune>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_tune.md)
  : Plot the results of the tuning of a self-organising map

## Displaying a map

Methods of the
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
generic of ggplot2 that display a fitted map (hit map, u-matrix,
component planes, glyphs, projection), its prior structure and the
distances between its prototypes, and colour coding of the data with a
map.

- [`autoplot(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
  [`fortify(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
  : Plot a fitted self-organising map
- [`autoplot(`*`<som_grid>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md)
  [`fortify(`*`<som_grid>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md)
  : Plot the prior structure of a self-organising map
- [`autoplot(`*`<som_prototype_dist>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md)
  [`fortify(`*`<som_prototype_dist>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md)
  : Plot the distances between the prototypes of a self-organising map
- [`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md)
  : Colour coding of data with a self-organising map

## Data of the displays

Functions that give the data of the displays as data frames, for custom
displays.

- [`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md)
  : Cells of the prior structure of a self-organising map
- [`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md)
  : Edges between neighbouring units of a self-organising map
- [`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)
  : U-matrix of a self-organising map
- [`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)
  : Smooth surface of the distances between the prototypes of a map

## Batch k-means

Functions for the batch k-means and the kernel k-means.

- [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)
  : Specify a batch k-means clustering
- [`fit(`*`<kmeans_model>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)
  : Fit a batch k-means clustering to data
- [`format(`*`<kmeans_model>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md)
  [`print(`*`<kmeans_model>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md)
  [`format(`*`<kmeans_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md)
  [`print(`*`<kmeans_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md)
  : Describe a batch k-means specification or clustering

## Clustering with tidyclust

A self-organising map as a tidyclust model, fitted, predicted and tuned
with tidymodels.

- [`som_clust()`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)
  [`update(`*`<som_clust>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)
  [`format(`*`<som_clust>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)
  [`print(`*`<som_clust>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)
  : Self-organising maps in tidyclust
- [`xdim()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md)
  [`ydim()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md)
  [`topology()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md)
  [`neighbourhood()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md)
  [`max_radius()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md)
  : Tuning parameters of a self-organising map

## Re-exported functions

- [`reexports`](https://fabrice-rossi.github.io/yasomi/reference/reexports.md)
  [`fit`](https://fabrice-rossi.github.io/yasomi/reference/reexports.md)
  [`augment`](https://fabrice-rossi.github.io/yasomi/reference/reexports.md)
  [`tidy`](https://fabrice-rossi.github.io/yasomi/reference/reexports.md)
  [`glance`](https://fabrice-rossi.github.io/yasomi/reference/reexports.md)
  : Objects exported from other packages
