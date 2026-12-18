# Smooth surface of the distances between the prototypes of a map

`distance_surface()` turns the u-matrix of a fitted self-organising map
(see
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md))
into a surface sampled on a regular grid, for displays such as
[`ggplot2::geom_raster()`](https://ggplot2.tidyverse.org/reference/geom_tile.html)
or
[`ggplot2::geom_contour_filled()`](https://ggplot2.tidyverse.org/reference/geom_contour.html).

## Usage

``` r
distance_surface(
  x,
  form = c("mean", "full"),
  nx = NULL,
  ny = NULL,
  outer = FALSE
)
```

## Arguments

- x:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)), or the
  distances between its prototypes, an object of class
  `"som_prototype_dist"` returned by
  [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md).

- form:

  `"mean"` or `"full"` (see Details).

- nx, ny:

  `NULL` (default) or the number of vertical and horizontal lines of the
  regular grid of the interpolated surface (see Details).

- outer:

  whether the surface extends half a unit beyond the positions of the
  units on every side, by extrapolation (default `FALSE`).

## Value

A data frame with one row per node of the regular grid, ordered by `y`
then `x`, and columns `x`, `y` (in the coordinates of the prior
structure) and `distance`.

## Details

The values of the u-matrix are given at the positions of the units and,
in the `"full"` form, between neighbouring units. In a rectangular grid,
they lie on a regular grid, which is returned as is unless `nx`, `ny` or
`outer` asks for another one. Hexagonal grids are not regular grids:
their surface is always interpolated, by default on a grid with about
twice (`"mean"`) or four times (`"full"`) as many lines as the prior
structure. The interpolation of a cylinder or a torus (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md))
uses the copies of the values across the edges of the map, so that the
surface continues across them. A single row of units (a line or a ring,
see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md))
has no height: its values are interpolated along the row, and the
surface repeats them over the height of a unit, half a unit on each side
of the row (on `ny` horizontal lines, three by default). A map with a
single unit has no surface.

The interpolation uses radial basis functions on a decomposition of the
set of points into overlapping boxes, which avoids solving large linear
systems: this is a simplified version of the algorithm of Pouderoux et
al. (2004).

## References

Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing feature
maps for exploratory data analysis, in: *Proceedings of the
International Neural Network Conference (INNC'90)*.

Pouderoux, J., Tobor, I., Gonzato, J.-C. and Guitton, P. (2004) Adaptive
hierarchical RBF interpolation for creating smooth digital elevation
models, in: *Proceedings of the Twelfth ACM International Symposium on
Advances in Geographical Information Systems 2004*, pp. 232–240.

## See also

[`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md)
to display it.

Other plotting data:
[`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
[`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md),
[`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md),
[`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md),
[`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md),
[`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md),
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md),
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)

## Examples

``` r
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
surface <- distance_surface(map, nx = 30, ny = 30)
head(surface)
#>          x y distance
#> 1 1.000000 1 0.935715
#> 2 1.189655 1 1.081012
#> 3 1.379310 1 1.221836
#> 4 1.568966 1 1.371469
#> 5 1.758621 1 1.512637
#> 6 1.948276 1 1.603870
library(ggplot2)
ggplot(surface, aes(x, y, z = distance)) +
  geom_contour_filled() +
  coord_equal()
```
