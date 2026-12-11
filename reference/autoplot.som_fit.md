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
  type = c("hits", "u_matrix", "components", "prototypes", "data", "projection"),
  fill = NULL,
  form = c("mean", "full", "smooth"),
  variables = NULL,
  common_scale = FALSE,
  values = NULL,
  glyph = c("lines", "stars", "bars"),
  global_scale = FALSE,
  ...
)

# S3 method for class 'som_fit'
fortify(
  model,
  data,
  type = c("hits", "u_matrix", "components", "prototypes", "data", "projection"),
  fill = NULL,
  form = c("mean", "full", "smooth"),
  variables = NULL,
  common_scale = FALSE,
  values = NULL,
  glyph = c("lines", "stars", "bars"),
  global_scale = FALSE,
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

  for `"hits"`: `NULL` (default) or the values used to colour the cells,
  one per unit (a numerical vector, a factor, or a character or logical
  vector turned into a factor).

- form:

  for `"u_matrix"`: `"mean"`, `"full"` or `"smooth"` (see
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
  or row per training observation (see Details).

- glyph:

  for `"prototypes"` and `"data"`: `"lines"`, `"stars"` or `"bars"` (see
  Details).

- global_scale:

  for `"prototypes"` and `"data"`: whether all the values are rescaled
  together rather than variable by variable (the default, except for the
  numbers of observations of the levels of a factor).

- ...:

  not used.

- data:

  not used (an argument of the generic).

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns a data frame:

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

- `"projection"`: one row per observation and per prototype, with
  columns `kind` (`"observation"` or `"prototype"`), `unit`, `x` and
  `y`.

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

- `"projection"`: the map in the data space, with the observations, the
  prototypes, and segments joining the prototypes of neighbouring units
  (see
  [`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md)).
  Two-dimensional data are shown as they are; other data are projected
  on their first two principal components. Maps fitted to vector data,
  with at least two variables (the observations are shown when they were
  kept).

The glyphs are chosen by `glyph`: parallel coordinates (`"lines"`, the
default), star plots (`"stars"`) or bar plots (`"bars"`, not available
for numerical observations). Each variable is rescaled to the size of
the glyphs separately, unless `global_scale` is `TRUE`.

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

Other graphical tools:
[`autoplot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md),
[`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md),
[`autoplot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_tune.md),
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md)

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
