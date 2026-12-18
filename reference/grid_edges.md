# Edges between neighbouring units of a self-organising map

`grid_edges()` gives the segments joining the direct neighbours of a
prior structure: horizontal and vertical neighbours in a rectangular
grid, the six neighbours of each unit in a hexagonal grid, i.e. the
units at distance 1 (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)).

## Usage

``` r
grid_edges(x, positions = NULL)
```

## Arguments

- x:

  a prior structure, an object of class `"som_grid"` (see
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)),
  or a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- positions:

  `NULL` (default) or the coordinates of the units, a matrix or a data
  frame with one row per unit and two numerical columns.

## Value

A data frame with one row per pair of neighbouring units and columns
`from` and `to` (the indices of the two units, `from < to`), `x` and `y`
(the coordinates of `from`), `xend` and `yend` (those of `to`), as
expected by
[`ggplot2::geom_segment()`](https://ggplot2.tidyverse.org/reference/geom_segment.html),
and `wrap`, whether the units are neighbours across the edges of a
cylinder or a torus.

## Details

By default, the segments join the positions of the units in the grid.
`positions` gives other coordinates of the units, e.g. their prototypes
for a map fitted to two-dimensional data, or a projection of the
prototypes (see the examples): the segments then show how the grid folds
in that space.

The neighbours of a cylinder or a torus include the units across the
edges of the map that are glued (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)):
their segments, marked by `wrap`, cross the whole map in the positions
of the grid, but join neighbouring prototypes in the space of the data,
where they show how the grid closes.

## See also

Other plotting data:
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md),
[`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
[`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md),
[`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md),
[`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md),
[`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md),
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md),
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)

## Examples

``` r
grid_edges(som_grid(3, 2))
#>   from to x y xend yend  wrap
#> 1    1  2 1 2    2    2 FALSE
#> 2    1  4 1 2    1    1 FALSE
#> 3    2  3 2 2    3    2 FALSE
#> 4    2  5 2 2    2    1 FALSE
#> 5    3  6 3 2    3    1 FALSE
#> 6    4  5 1 1    2    1 FALSE
#> 7    5  6 2 1    3    1 FALSE

# a map fitted to two-dimensional data, in the data space
X <- cbind(rnorm(500), rnorm(500))
map <- fit(som_model(som_grid(7, 7)), X)
edges <- grid_edges(map, positions = map$prototypes)
library(ggplot2)
ggplot(edges, aes(x, y, xend = xend, yend = yend)) +
  geom_point(
    data = as.data.frame(X), aes(V1, V2), inherit.aes = FALSE,
    colour = "grey70"
  ) +
  geom_segment() +
  coord_equal()
```
