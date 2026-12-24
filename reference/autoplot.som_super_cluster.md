# Plot the super-clusters of a map

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws the super-clusters of a map: on the map, as a tree, or through the
variance they explain.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data drawn by
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).

## Usage

``` r
# S3 method for class 'som_super_cluster'
autoplot(
  object,
  type = c("hits", "dendrogram", "variance", "bars", "profiles", "u_matrix",
    "components", "prototypes", "data", "smoothed_hits", "p_matrix", "u_star_matrix",
    "gradient"),
  ...
)

# S3 method for class 'som_super_cluster'
fortify(
  model,
  data,
  type = c("hits", "dendrogram", "variance", "bars", "profiles", "u_matrix",
    "components", "prototypes", "data", "smoothed_hits", "p_matrix", "u_star_matrix",
    "gradient"),
  ...
)
```

## Arguments

- object, model:

  an object of class `"som_super_cluster"` (see
  [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)).

- type:

  the display (see Details; that of the usage for the super-clusters of
  a self-organising map).

- ...:

  for the displays of the map, arguments of
  [`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md),
  or of
  [`autoplot.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md)
  for a GTM; for `"bars"`, `data` and `threshold`; for `"profiles"`,
  `data`; nothing otherwise.

- data:

  for `"components"` with `planes` (in `...`): `NULL` (default) or the
  data in which the planes are evaluated (see
  [`fortify.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md));
  for `"bars"` and `"profiles"`: `NULL` or the variables that describe
  the super-clusters, with one row per training observation (for
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
  given in `...`).

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns a data frame: for the displays of the map, that of
[`fortify.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md);
for `"dendrogram"`, one row per segment of the tree, with columns `x`,
`y`, `xend`, `yend` and `super_cluster` (`NA` for the branches above the
cut); for `"variance"`, columns `k` and `r_squared`; for `"bars"`, that
of
[fortify()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_description.md);
for `"profiles"`, that of
[fortify()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md).

## Details

The display is chosen by `type`:

- `"hits"` (default): the hit map (see
  [`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)),
  the cells coloured by super-cluster (unless `fill` is given in `...`),
  with thick borders between the super-clusters;

- `"u_matrix"`, `"smoothed_hits"`, `"p_matrix"`, `"u_star_matrix"`,
  `"gradient"`, `"components"`, `"prototypes"` and `"data"`: the display
  of the map (see
  [`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)),
  with the borders between the super-clusters;

- `"dendrogram"`: the tree of the hierarchical clustering of the
  prototypes, its leaves (the units) and the branches of each
  super-cluster coloured by super-cluster, with the height of the cut as
  a dashed line;

- `"variance"`: the proportion of the variance of the training data
  explained by the super-clusters (see
  [`summary.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/summary.som_super_cluster.md)),
  against their number, from 1 to 20 (or to the number of units, or to
  `k` when it is larger); the dashed line is the proportion explained by
  the units of the map, the circle the chosen number;

- `"bars"`: one panel per super-cluster, with one bar per variable: the
  difference between the mean of the super-cluster and the overall mean,
  in standard deviations (the `"bars"` display of
  [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md),
  see
  [autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_description.md)).
  The training variables of a map of vector data are described, or the
  variables given in `data`; `threshold` is the test value below which a
  bar is pale;

- `"profiles"`: one panel per super-cluster, with one line per
  observation, through its values of the numerical variables in standard
  deviations from their overall means, and a thick line through the
  means of the super-cluster (as for a k-means, see
  [autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md)).

The super-clusters of a generative topographic mapping (GTM) are drawn
by its own displays (see
[`autoplot.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md)),
with the borders between the super-clusters: `"means"` (default), the
posterior means of the observations, coloured by super-cluster (unless
`colour` is given), over the magnification factors;
`"responsibilities"`, `"magnification"`, `"mass"`, `"components"` and
`"prototypes"`. A border that follows a stretched region of the map
(dark) separates distant groups, a border in a light region cuts a dense
group. `"dendrogram"` and `"variance"` are those of a map.

The displays of the map, `"bars"` and `"profiles"` need a cut of the
tree; `"dendrogram"` and `"variance"` need a tree (not a clustering
given by the user), and `"variance"` the training data of the map.

## See also

Other clustering:
[`predict.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_super_cluster.md),
[`summary.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/summary.som_super_cluster.md),
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)

Other graphical tools:
[`autoplot.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md),
[`autoplot.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md),
[`autoplot.som_co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_co_ranking.md),
[`autoplot.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_description.md),
[`autoplot.som_distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_distortion_decomposition.md),
[`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md),
[`autoplot.som_graph()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_graph.md),
[`autoplot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md),
[`autoplot.som_importance()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_importance.md),
[`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md),
[`autoplot.som_prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_images.md),
[`autoplot.som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_reliability.md),
[`autoplot.som_training()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_training.md),
[`autoplot.som_trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_trustworthiness.md),
[`autoplot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_tune.md),
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md),
[`prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_images.md),
[`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md),
[`som_girafe.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.gtm_fit.md),
[`som_girafe.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.som_description.md),
[`som_girafe.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.som_super_cluster.md),
[`som_girafe_options()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe_options.md),
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md),
[`som_plotly.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.gtm_fit.md),
[`som_plotly.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.kmeans_fit.md),
[`som_plotly.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_description.md),
[`som_plotly.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_super_cluster.md),
[`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)

## Examples

``` r
library(ggplot2)
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
clusters <- super_cluster(map, k = 3)
autoplot(clusters)

autoplot(clusters, type = "dendrogram")

autoplot(clusters, type = "variance")

autoplot(clusters, type = "bars")

autoplot(clusters, type = "profiles")

autoplot(clusters, type = "components")

autoplot(clusters, type = "data", values = iris$Species)


# the super-clusters of a GTM
gtm <- fit(gtm_model(som_grid(14, 10, topology = "hexagonal")), X)
autoplot(super_cluster(gtm, k = 3))
```
