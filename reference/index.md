# Package index

## The package

Overview of the package, its vignettes and its options.

- [`yasomi`](https://fabrice-rossi.github.io/yasomi/reference/yasomi-package.md)
  [`yasomi-package`](https://fabrice-rossi.github.io/yasomi/reference/yasomi-package.md)
  : yasomi: Yet Another Self-Organising Map Implementation

## Specifying a self-organising map

Functions for describing a map before fitting it: its prior structure,
its neighbourhood kernel and radii, its training algorithm and the
initialisation of its prototypes.

- [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  [`summary(`*`<som_grid>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  [`format(`*`<som_grid>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  [`print(`*`<som_grid>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  : Prior structure of a self-organising map
- [`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md)
  : Spherical prior structure of a self-organising map
- [`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md)
  : Suggest a prior structure for data
- [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  : Specify a self-organising map
- [`update(`*`<som_model>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)
  : Change the arguments of a SOM specification
- [`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md)
  : Batch training algorithm of a self-organising map
- [`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md)
  : Robust updates of the batch algorithm
- [`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)
  : Adaptive weights of the variables
- [`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md)
  : Online training algorithm of a self-organising map
- [`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md)
  : Median training algorithm of a self-organising map
- [`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  [`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  [`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  [`som_init_layout()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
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
- [`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md)
  : Approximate dissimilarities or a kernel from landmarks (Nyström)
- [`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)
  : Reduce vector data to their principal coordinates
- [`disjunctive_table()`](https://fabrice-rossi.github.io/yasomi/reference/disjunctive_table.md)
  [`format(`*`<disjunctive_table>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/disjunctive_table.md)
  [`print(`*`<disjunctive_table>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/disjunctive_table.md)
  : Complete disjunctive table of a survey
- [`predict(`*`<som_numeric>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)
  [`predict(`*`<som_relational>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)
  [`predict(`*`<som_kernel>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)
  [`predict(`*`<gtm_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)
  : Assign new observations to the units of a self-organising map
- [`augment(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
  [`tidy(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
  [`glance(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
  [`augment(`*`<gtm_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
  [`glance(`*`<gtm_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
  : Tidy summaries of a fitted self-organising map
- [`format(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md)
  [`print(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md)
  [`summary(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md)
  [`format(`*`<summary_som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md)
  [`print(`*`<summary_som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md)
  : Describe a fitted self-organising map
- [`split_by_unit()`](https://fabrice-rossi.github.io/yasomi/reference/split_by_unit.md)
  : Map additional variables to the units of a self-organising map
- [`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md)
  : Impute missing values with a self-organising map

## Quality of a map

Functions for measuring the quality of a map and the distances between
its prototypes.

- [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)
  : Quantisation error of a self-organising map
- [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
  : Kaski and Lagus' error measure of a self-organising map
- [`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md)
  : Topographic error of a self-organising map
- [`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md)
  : Energy of a self-organising map
- [`distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md)
  [`format(`*`<som_distortion_decomposition>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md)
  [`print(`*`<som_distortion_decomposition>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md)
  [`glance(`*`<som_distortion_decomposition>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md)
  [`tidy(`*`<som_distortion_decomposition>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md)
  : Decomposition of the distortion of a self-organising map
- [`autoplot(`*`<som_distortion_decomposition>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_distortion_decomposition.md)
  [`fortify(`*`<som_distortion_decomposition>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_distortion_decomposition.md)
  : Plot the decomposition of the distortion of a self-organising map
- [`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)
  : Quality of a self-organising map along its training
- [`autoplot(`*`<som_training>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_training.md)
  [`fortify(`*`<som_training>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_training.md)
  : Plot the quality of a self-organising map along its training
- [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)
  [`as.matrix(`*`<som_prototype_dist>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)
  : Distances between the prototypes of a self-organising map

## Topology preservation

Functions that measure how a map preserves the topology of the data: the
connectivity of its units, the topographic function, the trustworthiness
and continuity of the map as a projection, the co-ranking of the
neighbourhoods of all sizes, the topographic product.

- [`connectivity()`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md)
  [`format(`*`<som_connectivity>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md)
  [`print(`*`<som_connectivity>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md)
  [`autoplot(`*`<som_connectivity>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md)
  [`fortify(`*`<som_connectivity>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md)
  : Connectivity of the units of a self-organising map
- [`topographic_function()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_function.md)
  [`autoplot(`*`<som_topographic_function>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/topographic_function.md)
  [`fortify(`*`<som_topographic_function>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/topographic_function.md)
  : Topographic function of a self-organising map
- [`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)
  : Trustworthiness and continuity of a self-organising map or a
  projection
- [`autoplot(`*`<som_trustworthiness>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_trustworthiness.md)
  [`fortify(`*`<som_trustworthiness>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_trustworthiness.md)
  : Plot the trustworthiness and the continuity of a map
- [`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)
  : Co-ranking of the data and of a self-organising map or a projection
- [`tidy(`*`<som_co_ranking>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/tidy.som_co_ranking.md)
  [`glance(`*`<som_co_ranking>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/tidy.som_co_ranking.md)
  : Tidy and glance at the co-ranking of a self-organising map
- [`autoplot(`*`<som_co_ranking>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_co_ranking.md)
  [`fortify(`*`<som_co_ranking>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_co_ranking.md)
  : Display the co-ranking of a self-organising map
- [`topographic_product()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_product.md)
  : Topographic product of a self-organising map

## Super-clusters

Functions that group the units of a map into super-clusters, describe
them and display them.

- [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
  [`format(`*`<som_super_cluster>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
  [`print(`*`<som_super_cluster>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
  : Super-clusters of the prototypes of a map
- [`summary(`*`<som_super_cluster>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/summary.som_super_cluster.md)
  [`format(`*`<summary_som_super_cluster>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/summary.som_super_cluster.md)
  [`print(`*`<summary_som_super_cluster>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/summary.som_super_cluster.md)
  : Summarise the super-clusters of a map
- [`predict(`*`<som_super_cluster>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_super_cluster.md)
  : Super-clusters of new observations
- [`autoplot(`*`<som_super_cluster>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_super_cluster.md)
  [`fortify(`*`<som_super_cluster>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_super_cluster.md)
  : Plot the super-clusters of a map
- [`som_plotly(`*`<som_super_cluster>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_super_cluster.md)
  : Interactive displays of super-clusters
- [`som_girafe(`*`<som_super_cluster>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.som_super_cluster.md)
  : Interactive displays of super-clusters with ggiraph

## Interpreting a map

Describe the units and the super-clusters by the variables, measure the
importance of the variables, test the association of other variables
with the map, check the positions of the levels of a survey and project
a graph of the observations onto it.

- [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
  : Describe the units or the super-clusters of a map
- [`autoplot(`*`<som_description>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_description.md)
  [`fortify(`*`<som_description>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_description.md)
  : Display the description of the units of a map
- [`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)
  : Importance of the variables in the assignments of a map
- [`autoplot(`*`<som_importance>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_importance.md)
  [`fortify(`*`<som_importance>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_importance.md)
  : Display the importance of the variables of a map
- [`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md)
  : Association of variables with the units of a map
- [`level_deviations()`](https://fabrice-rossi.github.io/yasomi/reference/level_deviations.md)
  : Deviations of the levels of a survey on its map
- [`project_graph()`](https://fabrice-rossi.github.io/yasomi/reference/project_graph.md)
  : Project a graph onto a self-organising map
- [`autoplot(`*`<som_graph>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_graph.md)
  [`fortify(`*`<som_graph>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_graph.md)
  : Display a graph projected onto a self-organising map

## Reliability of a map

Functions that assess the reliability of a map by fitting it to
bootstrap samples of the data.

- [`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
  [`format(`*`<som_reliability>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
  [`glance(`*`<som_reliability>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
  [`print(`*`<som_reliability>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
  : Reliability of a self-organising map
- [`autoplot(`*`<som_reliability>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_reliability.md)
  [`fortify(`*`<som_reliability>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_reliability.md)
  : Plot the reliability of a self-organising map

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
distances between its prototypes, their interactive versions with plotly
and ggiraph, with the u-matrix as a landscape, colour coding of the data
with a map, and the scales shared by several displays.

- [`autoplot(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
  [`fortify(`*`<som_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
  : Plot a fitted self-organising map
- [`autoplot(`*`<som_grid>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md)
  [`fortify(`*`<som_grid>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md)
  : Plot the prior structure of a self-organising map
- [`autoplot(`*`<som_prototype_dist>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md)
  [`fortify(`*`<som_prototype_dist>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md)
  : Plot the distances between the prototypes of a self-organising map
- [`autoplot(`*`<som_prototype_images>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_images.md)
  [`fortify(`*`<som_prototype_images>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_images.md)
  : Display the prototypes of a map of images
- [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  : Interactive displays of a self-organising map
- [`som_plotly(`*`<som_description>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_description.md)
  [`som_plotly(`*`<som_graph>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_description.md)
  [`som_plotly(`*`<som_importance>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_description.md)
  : Interactive displays of the interpretation of a map
- [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
  : Interactive displays of a self-organising map with ggiraph
- [`som_girafe(`*`<som_description>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.som_description.md)
  : Interactive displays of the descriptions with ggiraph
- [`som_girafe_options()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe_options.md)
  : Settings of the figures of ggiraph of yasomi
- [`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)
  : 3D displays of a self-organising map with rgl
- [`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md)
  : Colour coding of data with a self-organising map
- [`share_scales()`](https://fabrice-rossi.github.io/yasomi/reference/share_scales.md)
  : Share the scales of several plots

## Data of the displays

Functions that give the data of the displays as data frames, for custom
displays.

- [`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md)
  : Cells of the prior structure of a self-organising map
- [`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md)
  : Change the projection of a spherical map
- [`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)
  : Shift a ring, a cylinder or a torus on its displays
- [`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md)
  : Edges between neighbouring units of a self-organising map
- [`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md)
  : Borders between groups of units of a self-organising map
- [`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)
  : U-matrix of a self-organising map
- [`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)
  : Smooth surface of the distances between the prototypes of a map
- [`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md)
  : Smoothed data histogram of a self-organising map
- [`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md)
  [`u_star_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md)
  : P-matrix and U\*-matrix of a self-organising map
- [`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md)
  : Gradient field of a self-organising map
- [`prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_images.md)
  : Prototypes of a map of images, as images

## Generative topographic mapping

The probabilistic counterpart of the self-organising map: its
specification, its fit by the EM algorithm, its own outputs and its
displays. The measures of the maps apply to it.

- [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
  [`update(`*`<gtm_model>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
  : Specify a generative topographic mapping
- [`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md)
  : Robust noise of a generative topographic mapping
- [`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md)
  : Saliency of the variables of a generative topographic mapping
- [`fit(`*`<gtm_model>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)
  : Fit a generative topographic mapping to data
- [`format(`*`<gtm_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.gtm_fit.md)
  [`print(`*`<gtm_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.gtm_fit.md)
  [`summary(`*`<gtm_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.gtm_fit.md)
  [`format(`*`<summary_gtm_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.gtm_fit.md)
  [`print(`*`<summary_gtm_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.gtm_fit.md)
  : Describe a fitted GTM
- [`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
  [`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
  : Responsibilities and posterior means of a GTM
- [`logLik(`*`<gtm_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md)
  : Log-likelihood of a GTM
- [`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md)
  : Magnification factors of a GTM
- [`autoplot(`*`<gtm_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md)
  [`fortify(`*`<gtm_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md)
  : Plot a fitted generative topographic mapping
- [`som_plotly(`*`<gtm_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.gtm_fit.md)
  : Interactive displays of a generative topographic mapping with plotly
- [`som_girafe(`*`<gtm_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.gtm_fit.md)
  : Interactive displays of a generative topographic mapping with
  ggiraph

## k-means

The k-means, a map without neighbourhood, for the same data as a map.
The functions that describe a map by its units also describe a k-means
by its clusters.

- [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)
  [`update(`*`<kmeans_model>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)
  : Specify a batch k-means clustering
- [`fit(`*`<kmeans_model>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)
  : Fit a k-means clustering to data
- [`predict(`*`<kmeans_numeric>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/predict.kmeans_numeric.md)
  [`predict(`*`<kmeans_relational>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/predict.kmeans_numeric.md)
  [`predict(`*`<kmeans_kernel>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/predict.kmeans_numeric.md)
  : Assign new observations to the clusters of a k-means
- [`augment(`*`<kmeans_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md)
  [`tidy(`*`<kmeans_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md)
  [`glance(`*`<kmeans_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md)
  : Tidy summaries of a k-means clustering
- [`summary(`*`<kmeans_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/summary.kmeans_fit.md)
  [`format(`*`<summary_kmeans_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/summary.kmeans_fit.md)
  [`print(`*`<summary_kmeans_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/summary.kmeans_fit.md)
  : Summarise a k-means clustering
- [`autoplot(`*`<kmeans_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md)
  [`fortify(`*`<kmeans_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md)
  : Display a k-means clustering
- [`som_plotly(`*`<kmeans_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.kmeans_fit.md)
  [`som_girafe(`*`<kmeans_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.kmeans_fit.md)
  : Interactive displays of a k-means clustering
- [`format(`*`<kmeans_model>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md)
  [`print(`*`<kmeans_model>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md)
  [`format(`*`<kmeans_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md)
  [`print(`*`<kmeans_fit>`*`)`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md)
  : Describe a k-means specification or clustering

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
  [`wrap()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md)
  [`neighbourhood()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md)
  [`max_radius()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md)
  : Tuning parameters of a self-organising map

## Data

- [`countries`](https://fabrice-rossi.github.io/yasomi/reference/countries.md)
  : Development indicators of countries
- [`adelaide_demand`](https://fabrice-rossi.github.io/yasomi/reference/adelaide_demand.md)
  : Half-hourly electricity demand of Adelaide
- [`departements`](https://fabrice-rossi.github.io/yasomi/reference/departements.md)
  : The French départements at the presidential election of 2022
- [`departements_variables`](https://fabrice-rossi.github.io/yasomi/reference/departements_variables.md)
  : Description of the columns of the départements
- [`departements_adjacency`](https://fabrice-rossi.github.io/yasomi/reference/departements_adjacency.md)
  : Neighbouring French départements

## Re-exported functions

- [`reexports`](https://fabrice-rossi.github.io/yasomi/reference/reexports.md)
  [`fit`](https://fabrice-rossi.github.io/yasomi/reference/reexports.md)
  [`augment`](https://fabrice-rossi.github.io/yasomi/reference/reexports.md)
  [`tidy`](https://fabrice-rossi.github.io/yasomi/reference/reexports.md)
  [`glance`](https://fabrice-rossi.github.io/yasomi/reference/reexports.md)
  : Objects exported from other packages
