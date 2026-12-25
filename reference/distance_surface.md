# Smooth surface of the distances between the prototypes of a map

`distance_surface()` turns the distances between neighbouring prototypes
of a fitted self-organising map into a smooth surface sampled on a
regular grid, the smooth form of its u-matrix (see
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)),
for displays such as
[`ggplot2::geom_raster()`](https://ggplot2.tidyverse.org/reference/geom_tile.html)
or
[`ggplot2::geom_contour_filled()`](https://ggplot2.tidyverse.org/reference/geom_contour.html).

## Usage

``` r
distance_surface(x, nx = NULL, ny = NULL, outer = FALSE, sigma = 0.3)
```

## Arguments

- x:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)), or the
  distances between its prototypes, an object of class
  `"som_prototype_dist"` returned by
  [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md).

- nx, ny:

  `NULL` (default) or the number of vertical and horizontal lines of the
  regular grid of the surface: by default, about four per distance
  between neighbouring units, over the range of the positions of the
  units (see Details for a single row).

- outer:

  whether the surface extends half a unit beyond the positions of the
  units on every side (default `FALSE`).

- sigma:

  the standard deviation of the Gaussian kernel, in unit spacings (0.3
  by default).

## Value

A data frame with one row per node of the regular grid, ordered by `y`
then `x`, and columns `x`, `y` (in the coordinates of the prior
structure) and `distance`.

## Details

Each distance between the prototypes of two neighbouring units is placed
at the middle of the segment joining them, as in the `"full"` form of
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)
(the diagonals of a square of a rectangular grid sharing their middle
and their mean distance). The surface smooths these distances by a
Gaussian kernel of standard deviation `sigma`, in unit spacings
(Nadaraya, 1964; Watson, 1964): its value at a point is the mean of the
distances weighted by the Gaussian of their distance to the point. The
surface thus stays within the range of the distances around each point.
With the default `sigma`, its value at a unit is close to the mean
distance to its neighbours, the `"mean"` form of the u-matrix, and its
ridges lie between the units whose prototypes are far apart; a smaller
`sigma` sharpens the ridges, a larger one smooths the variations of the
distances between neighbours.

The surface of a cylinder or a torus (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md))
uses the copies of the distances across the edges of the map, so that it
continues across them, and that of a sphere (see
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md))
is smoothed on the sphere, with the chords of the sphere on which
neighbouring units are one apart on average; its nodes outside the
outline of the map are `NA`. A single row of units (a line or a ring,
see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md))
has no height: the surface repeats its values along the row over the
height of a unit, half a unit on each side of the row (on `ny`
horizontal lines, three by default). A map with a single unit has no
surface, nor has a GTM, as it has no u-matrix (see
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)).

## References

Nadaraya, E. A. (1964) On estimating regression. *Theory of Probability
and Its Applications*, 9(1), 141–142.

Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing feature
maps for exploratory data analysis, in: *Proceedings of the
International Neural Network Conference (INNC'90)*.

Watson, G. S. (1964) Smooth regression analysis. *Sankhya, Series A*,
26(4), 359–372.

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
#> 1 1.000000 1 0.958790
#> 2 1.189655 1 1.105873
#> 3 1.379310 1 1.242952
#> 4 1.568966 1 1.363301
#> 5 1.758621 1 1.472724
#> 6 1.948276 1 1.571348
library(ggplot2)
ggplot(surface, aes(x, y, z = distance)) +
  geom_contour_filled() +
  coord_equal()
```
