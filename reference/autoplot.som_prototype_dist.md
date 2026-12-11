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
autoplot(object, form = c("mean", "full", "smooth"), ...)

# S3 method for class 'som_prototype_dist'
fortify(model, data, form = c("mean", "full", "smooth"), ...)
```

## Arguments

- object, model:

  the distances between the prototypes of a fitted map, an object of
  class `"som_prototype_dist"` returned by
  [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md).

- form:

  `"mean"`, `"full"` or `"smooth"` (see Details).

- ...:

  not used.

- data:

  not used (an argument of the generic).

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns a data frame: for `"mean"` and `"full"`, one row per vertex of
each cell, with columns `cell` (the index of the cell), `unit` (the
index of the unit, `NA` for the cells between units), `x`, `y` and
`distance`; for `"smooth"`, the surface of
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

- `"smooth"`: the filled contours of the smooth surface interpolating
  the mean distances (see
  [`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)).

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
[`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md),
[`autoplot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md),
[`autoplot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_tune.md),
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md)

## Examples

``` r
library(ggplot2)
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(10, 7, topology = "hexagonal")), X)
pd <- prototype_distances(map)
autoplot(pd)

autoplot(pd, form = "full")

autoplot(pd, form = "smooth")
```
