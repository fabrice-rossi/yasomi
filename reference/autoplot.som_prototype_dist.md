# Plot the distances between the prototypes of a self-organising map

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws the u-matrix of a fitted self-organising map (Ultsch and Siemon,
1990), from the distances between its prototypes.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data drawn by
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).

## Usage

``` r
# S3 method for class 'som_prototype_dist'
autoplot(
  object,
  form = c("mean", "full", "smooth", "polygon"),
  sigma = NULL,
  ...
)

# S3 method for class 'som_prototype_dist'
fortify(
  model,
  data,
  form = c("mean", "full", "smooth", "polygon"),
  sigma = NULL,
  ...
)
```

## Arguments

- object, model:

  the distances between the prototypes of a fitted map, an object of
  class `"som_prototype_dist"` returned by
  [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md).
  Those of a GTM are refused: a GTM has no u-matrix (see
  [`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)).

- form:

  `"mean"`, `"full"`, `"smooth"` or `"polygon"` (see Details).

- sigma:

  for `"smooth"`: `NULL` (default, 0.3) or the standard deviation of the
  Gaussian kernel, in unit spacings (see
  [`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)).
  A larger value smooths the variations of the distances between
  neighbouring units, as on maps with many more units than observations.

- ...:

  not used.

- data:

  not used (an argument of the generic).

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns a data frame: for `"mean"`, `"full"` and `"polygon"`, one row
per vertex of each cell or polygon, with columns `cell` (the index of
the cell), `unit` (the index of the unit, `NA` for the cells between
units), `x`, `y` and `distance`; for `"smooth"`, the surface of
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md).

## Details

There are three forms:

- `"mean"` (default): the cells of the prior structure, coloured by the
  mean distance between the prototype of each unit and the prototypes of
  its neighbours (see
  [`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)).

- `"full"`: the cells of `"mean"` at half size, with cells of the same
  size between neighbouring units, coloured by the distance between
  their prototypes.

- `"smooth"`: the filled contours of the smooth surface of the distances
  between neighbouring prototypes (see
  [`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)):
  close to the mean distances at the units, with ridges between the
  units whose prototypes are far apart.

- `"polygon"`: a polygon for each unit, coloured as in `"mean"`, with a
  vertex in the direction of each of its neighbours (at distance 1 in
  the prior structure). The vertex is at the middle of the segment
  joining the two units for the smallest distance between neighbouring
  prototypes, and closer to the centre of the unit as the distance
  between their prototypes grows, at a tenth of this length for the
  largest one: the polygons of similar units touch, and gaps separate
  the groups of units. The vertices of the directions without a
  neighbour, on the sides of the grid, are placed by the mean distance
  to the neighbours of the unit. A similar display is offered by
  SOMbrero.

The cells are drawn with equal scales on both axes and without axes,
with the viridis scale
([`ggplot2::scale_fill_viridis_c()`](https://ggplot2.tidyverse.org/reference/scale_viridis.html));
adding a fill scale to the plot replaces it.

## References

Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing feature
maps for exploratory data analysis, in: *Proceedings of the
International Neural Network Conference (INNC'90)*.

## See also

[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)
and
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)
for the values, and
[`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md),
whose `"u_matrix"` display is this one.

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
[`autoplot.som_prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_images.md),
[`autoplot.som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_reliability.md),
[`autoplot.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_super_cluster.md),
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
map <- fit(som_model(som_grid(10, 7, topology = "hexagonal")), X)
pd <- prototype_distances(map)
autoplot(pd)

autoplot(pd, form = "full")

autoplot(pd, form = "smooth")

autoplot(pd, form = "polygon")
```
