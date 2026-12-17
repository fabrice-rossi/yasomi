# Plot a fitted self-organising map

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws one of the classical displays of a fitted self-organising map
(Vesanto, 2002), on the prior structure: the cells of the units (see
[`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md))
or glyphs inside them.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data drawn by
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
for custom plots.

## Usage

``` r
# S3 method for class 'som_fit'
autoplot(
  object,
  type = c("hits", "u_matrix", "components", "prototypes", "data", "labels",
    "projection", "mds", "training"),
  fill = NULL,
  form = c("mean", "full", "smooth", "polygon"),
  variables = NULL,
  common_scale = FALSE,
  values = NULL,
  glyph = c("lines", "stars", "bars"),
  global_scale = FALSE,
  clock = FALSE,
  borders = NULL,
  ...
)

# S3 method for class 'som_fit'
fortify(
  model,
  data,
  type = c("hits", "u_matrix", "components", "prototypes", "data", "labels",
    "projection", "mds", "training"),
  fill = NULL,
  form = c("mean", "full", "smooth", "polygon"),
  variables = NULL,
  common_scale = FALSE,
  values = NULL,
  glyph = c("lines", "stars", "bars"),
  global_scale = FALSE,
  clock = FALSE,
  borders = NULL,
  ...
)
```

## Arguments

- object, model:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- type:

  the display (see Details).

- fill:

  for `"hits"` and `"mds"`: `NULL` (default) or the values used to
  colour the cells or the points, one per unit (a numerical vector, a
  factor, or a character or logical vector turned into a factor).

- form:

  for `"u_matrix"`: `"mean"`, `"full"`, `"smooth"` or `"polygon"` (see
  [`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md)).

- variables:

  for `"components"`: `NULL` (default, all the variables) or the names
  or indices of the variables to display.

- common_scale:

  for `"components"`: whether the values are shown on a common scale
  rather than rescaled variable by variable (default).

- values:

  for `"prototypes"`: `NULL` (default, the prototypes) or a matrix or a
  data frame of numbers with one row per unit. For `"data"`: `NULL`
  (default, the observations kept in the map) or values with one element
  or row per training observation (see Details). For `"labels"`: `NULL`
  (default, the names of the observations) or the labels, one per
  training observation.

- glyph:

  for `"prototypes"` and `"data"`: `"lines"`, `"stars"` or `"bars"` (see
  Details).

- global_scale:

  for `"prototypes"` and `"data"`: whether all the values are rescaled
  together rather than variable by variable (the default, except for the
  numbers of observations of the levels of a factor).

- clock:

  for `"prototypes"` and `"data"` with the `"stars"` glyph: whether the
  stars start at the top and turn clockwise, as a clock, rather than on
  the right, turning anticlockwise (default).

- borders:

  for the displays on the grid: `NULL` (default) or a group for each
  unit, a vector with one value per unit (see Details).

- ...:

  not used.

- data:

  not used (an argument of the generic).

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns a data frame (which does not depend on `borders`):

- `"hits"`: the cells of
  [`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md)
  of the non-empty units, scaled, with a `size` column (the number of
  observations) and a `fill` column when `fill` is given;

- `"u_matrix"`: see
  [`fortify.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md);

- `"components"`: the cells of
  [`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md)
  for each variable, with columns `variable`, `value` and `relative`
  (the value rescaled to \[0, 1\] for the variable);

- `"prototypes"` and `"data"`: one row per point of each glyph, with
  columns `group` (the glyph), `unit`, `variable` and `x` and `y` for
  lines and stars, or `xmin`, `xmax`, `ymin` and `ymax` for bars;

- `"labels"`: one row per label drawn, with columns `label`,
  `observation` (the index of the training observation), `unit`, `x` and
  `y` (the position of the label), and `type` (`"row"` or `"column"`)
  for a contingency table;

- `"projection"`: one row per observation and per prototype, with
  columns `kind` (`"observation"` or `"prototype"`), `unit`, `x` and
  `y`;

- `"mds"`: one row per unit, with columns `unit`, `x` and `y` (its
  coordinates), `size` (its number of observations) and `fill` when
  `fill` is given;

- `"training"`: see
  [`fortify.som_training()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_training.md).

## Details

The display is chosen by `type`:

- `"hits"` (default): the hit map. Each unit is drawn as a cell whose
  area is proportional to its number of observations, inside the outline
  of the grid; empty units have no cell. `fill` colours the cells, e.g.
  by a clustering of the prototypes. Available for every map.

- `"u_matrix"`: the u-matrix, the mean distance between the prototype of
  each unit and those of its neighbours (see
  [`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)),
  in the form chosen by `form` (see
  [`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md)).
  Available for every map.

- `"components"`: the component planes, one facet per variable of the
  prototypes (or per variable of `variables`), each cell coloured by the
  value of the variable in its prototype. As the facets share the fill
  scale, the values are rescaled to \[0, 1\] variable by variable,
  unless `common_scale` is `TRUE` (e.g. for standardised data). Maps
  fitted to vector data only.

- `"prototypes"`: one glyph per unit, representing its prototype, or the
  row of `values` given for the unit. Maps fitted to vector data, or any
  map with `values`.

- `"data"`: glyphs inside each unit for the observations assigned to it,
  or for `values` given for each training observation. A numerical
  `values` (a vector, a matrix or a data frame of numbers) gives one
  glyph per observation; a factor (or a character or logical vector, or
  a data frame with one such column) gives one glyph per unit, from the
  numbers of observations of each level (bars by default, on a common
  scale). Maps fitted to vector data and kept (`keep_data = TRUE` in
  [`fit()`](https://generics.r-lib.org/reference/fit.html)), or any map
  with `values`.

- `"labels"`: the labels of the observations (by default their names,
  the row names of the data or the labels of the dissimilarities kept in
  the map, or `values`, one per training observation, the missing and
  empty ones being skipped) written in the cells of their units, the
  rows and the columns of a contingency table in two colours. Available
  for every map.

- `"projection"`: the map in the data space, with the observations, the
  prototypes, and segments joining the prototypes of neighbouring units
  (see
  [`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md)).
  Two-dimensional data are shown as they are; other data are projected
  on their first two principal components, oriented as in
  [`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md).
  Maps fitted to vector data, with at least two variables (the
  observations are shown when they were kept).

- `"mds"`: the prototypes placed by the classical multidimensional
  scaling of their distances (see
  [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)),
  with segments joining the prototypes of neighbouring units (see
  [`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md)):
  how the grid folds in the space of the prototypes, for every type of
  data. Each prototype is a point whose area is proportional to the
  number of observations of its unit (empty units are crosses), filled
  by `fill` when given. The axes give the share of each dimension in the
  sum of the absolute values of the eigenvalues of the scaling (negative
  eigenvalues come from non-Euclidean dissimilarities).

- `"training"`: the radius and the quantisation error at each assignment
  of the observations during the training, and the other quality
  measures of
  [`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)
  when the map was fitted with `keep_history = TRUE` (see
  [`autoplot.som_training()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_training.md)).
  Available for every map.

The glyphs are chosen by `glyph`: parallel coordinates (`"lines"`, the
default), star plots (`"stars"`) or bar plots (`"bars"`, not available
for numerical observations). Each variable is rescaled to the size of
the glyphs separately, unless `global_scale` is `TRUE`, which suits
variables in the same unit, such as the values of a curve. The rays of a
star start on the right and turn anticlockwise, as in
[`graphics::stars()`](https://rdrr.io/r/graphics/stars.html); with
`clock = TRUE`, they start at the top and turn clockwise, as the hands
of a clock, which suits cyclic variables, such as the hours of a day.
The bars of the variables have different colours, without a legend when
there are more than 12 variables, whose colours could not be told apart
(`ggplot2::guides(fill = "legend")` restores it).

`borders` draws thick lines between the cells of neighbouring units of
different groups (see
[`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md)),
e.g. different super-clusters (see
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
and
[`autoplot.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_super_cluster.md)),
over the displays drawn on the grid: `"hits"`, `"u_matrix"`,
`"components"`, `"prototypes"` and `"data"`.

The maps are drawn with equal scales on both axes and without axes.
Numerical fills use the viridis scale
([`ggplot2::scale_fill_viridis_c()`](https://ggplot2.tidyverse.org/reference/scale_viridis.html)),
other values the default scales of ggplot2: adding a scale to the plot
replaces them. An argument that does not apply to `type` is ignored with
a warning.

## References

Vesanto, J. (2002) *Data Exploration Process Based on the
Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
Computing Series No. 115.

## See also

[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
for interactive versions of these displays.

Other graphical tools:
[`autoplot.som_co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_co_ranking.md),
[`autoplot.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_description.md),
[`autoplot.som_distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_distortion_decomposition.md),
[`autoplot.som_graph()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_graph.md),
[`autoplot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md),
[`autoplot.som_importance()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_importance.md),
[`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md),
[`autoplot.som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_reliability.md),
[`autoplot.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_super_cluster.md),
[`autoplot.som_training()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_training.md),
[`autoplot.som_trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_trustworthiness.md),
[`autoplot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_tune.md),
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md),
[`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md),
[`som_girafe.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.som_description.md),
[`som_girafe.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.som_super_cluster.md),
[`som_girafe_options()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe_options.md),
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md),
[`som_plotly.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_description.md),
[`som_plotly.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_super_cluster.md),
[`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)

## Examples

``` r
library(ggplot2)
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(10, 7, topology = "hexagonal")), X)

autoplot(map)

autoplot(map, type = "u_matrix")

autoplot(map, type = "components")

autoplot(map, type = "prototypes", glyph = "stars")

autoplot(map, type = "data", values = iris$Species)


# daily curves of electricity demand, drawn as curves and as clocks
days <- matrix(adelaide_demand$demand, ncol = 48, byrow = TRUE)
daily <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), days)
autoplot(daily, type = "prototypes", global_scale = TRUE)

autoplot(daily,
  type = "prototypes", glyph = "stars", global_scale = TRUE,
  clock = TRUE
)

autoplot(map, type = "projection")


# the hit map coloured by a clustering of the prototypes
clusters <- cutree(hclust(prototype_distances(map), method = "ward.D2"), 3)
autoplot(map, fill = factor(clusters))


# a custom display of the u-matrix
ggplot(map, type = "u_matrix") +
  geom_polygon(aes(x, y, group = cell, fill = distance)) +
  scale_fill_distiller(palette = "Greys") +
  coord_equal()
```
