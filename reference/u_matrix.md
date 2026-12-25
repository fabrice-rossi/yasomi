# U-matrix of a self-organising map

`u_matrix()` computes the u-matrix of a fitted self-organising map
(Ultsch and Siemon, 1990), in one of its simplest forms: the mean
distance between the prototype of each unit and the prototypes of its
neighbours. Low values are found inside groups of similar units, high
values on the borders between groups.

## Usage

``` r
u_matrix(x, form = c("mean", "full"))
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

## Value

A data frame with one row per value and columns `unit` (the index of the
unit, `NA` for the values between units), `x` and `y` (the position of
the value in the coordinates of the prior structure) and `distance`.

## Details

A GTM has no u-matrix: its magnification factors take its place (see
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md)),
and `u_matrix()` stops with an error of class
`"yasomi_error_unsupported"` for a GTM, or for the distances between its
prototypes.

The neighbours are the direct neighbours of the prior structure: the six
neighbours of a unit in a hexagonal grid, the eight neighbours
(diagonals included) in a rectangular grid. The distances between the
prototypes are those of
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md),
in the space of the prototypes: the scaled (and weighted, for adaptive
weights) data, the dissimilarity (the weighted combination of several
dissimilarities), the feature space of a kernel, or the space of the row
and column profiles of a contingency table (see
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)).

There are two forms:

- `"mean"` (default): one value per unit, the mean distance at the
  position of the unit.

- `"full"`: the values of `"mean"`, plus the distance between the
  prototypes of each pair of neighbouring units, at the middle of the
  segment joining them. In a rectangular grid, the two diagonals of a
  square cross at the same point, which gets the mean of their two
  distances. The values lie on a grid twice as fine as the prior
  structure: they are displayed by cells of half size (see
  [`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md)).
  The middles between neighbours across the edges of a cylinder or a
  torus (see
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md))
  are on the edges of the map: their values are given on both edges (and
  at the four corners of a torus).

## References

Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing feature
maps for exploratory data analysis, in: *Proceedings of the
International Neural Network Conference (INNC'90)*.

## See also

[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)
for a smooth version, and
[`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md)
to display them.

Other plotting data:
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md),
[`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
[`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md),
[`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md),
[`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md),
[`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md),
[`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md),
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md),
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)

## Examples

``` r
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
head(u_matrix(map))
#>   unit x        y distance
#> 1    1 1 4.464102 1.211514
#> 2    2 2 4.464102 1.335569
#> 3    3 3 4.464102 1.462901
#> 4    4 4 4.464102 0.749631
#> 5    5 5 4.464102 1.119263
#> 6    6 6 4.464102 1.721610
um <- u_matrix(map, form = "full")
table(is.na(um$unit))
#> 
#> FALSE  TRUE 
#>    30    69 
```
