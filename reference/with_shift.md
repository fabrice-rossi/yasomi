# Shift a ring, a cylinder or a torus on its displays

`with_shift()` moves the units of a prior structure that wraps (a ring,
a cylinder or a torus, see the argument `wrap` of
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)),
or of the map fitted on it, around the directions in which it wraps: the
displays draw the units at their new positions, so that the edges of the
drawing go elsewhere. The structure is cut open along these edges to be
laid flat. The map itself is unchanged: its units keep their numbers,
their prototypes and the distances between them, which the translations
of a torus preserve.

## Usage

``` r
with_shift(x, by = NULL)
```

## Arguments

- x:

  a prior structure that wraps, or a map fitted on one (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- by:

  `NULL` (the default), to choose the shift from the prototypes of a
  fitted map (see Details), or the numbers of columns and rows by which
  the units move, to the right and upwards, from the layout of
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md):
  two whole numbers, the second one 0 for a grid that does not wrap
  vertically, the first one 0 for a grid that does not wrap
  horizontally. On a hexagonal grid, whose rows alternate, an odd number
  of rows moves the units half a column further to the right: a
  hexagonal cylinder that wraps vertically, but not horizontally, moves
  by an even number of rows.

## Value

`x`, drawn with its units shifted: the component `pts` of the prior
structure holds the shifted positions of the units, and its component
`shift` the numbers of columns and rows, from 0 to the number of columns
or rows minus 1 (`NULL` when the units are not shifted).

## Details

Without `by`, the edges of the drawing of a fitted map go along the
highest ridges of its u-matrix: the cut between two columns, and the cut
between two rows, whose neighbouring units have the most distant
prototypes on average (the units on either side of a cut being direct
neighbours, as in
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md)).
The clusters of units are thus drawn whole, where a map laid out from
the cut of
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
may split a cluster between its edges. A hexagonal cylinder that wraps
vertically is cut between two rows among those that shift it by an even
number of rows (see `by`).

## See also

[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md),
which turns a spherical map.

Other plotting data:
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md),
[`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
[`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md),
[`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md),
[`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md),
[`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md),
[`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md),
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md)

## Examples

``` r
torus <- som_grid(6, 4, wrap = "both")
shifted <- with_shift(torus, c(2, 1))
shifted
#> Prior structure for a self-organising map: rectangular grid of 6 x 4 units,
#> wrapped into a torus, shifted by 2 columns and 1 row, diameter 3.606.
# unit 1 moved two columns to the right and one row up, to the bottom row
shifted$pts[1, ]
#> x y 
#> 3 1 
X <- as.matrix(iris[1:4])
map <- fit(som_model(som_grid(12, 8, wrap = "both")), X)
# the edges of the drawing along the highest ridges of the u-matrix
with_shift(map)$model$grid$shift
#> [1] 9 4
ggplot2::autoplot(with_shift(map), type = "u_matrix")
```
