# Cells of the prior structure of a self-organising map

`grid_cells()` gives the polygons of the cells of a prior structure:
squares for rectangular grids and regular hexagons for hexagonal grids,
centred on the positions of the units (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)).
Neighbouring cells share an edge. Joined with the description of the
units given by
[tidy()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
(by `unit`), they display any quantity attached to the units, e.g. with
[`ggplot2::geom_polygon()`](https://ggplot2.tidyverse.org/reference/geom_polygon.html).

## Usage

``` r
grid_cells(x, scale = 1)
```

## Arguments

- x:

  a prior structure, an object of class `"som_grid"` (see
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)),
  or a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- scale:

  the scale of the cells (see Details), one value or one per unit,
  non-negative.

## Value

A data frame with one row per vertex of each cell (four for a square,
six for a hexagon, in anticlockwise order) and columns `unit` (the index
of the unit), `x` and `y` (the coordinates of the vertex).

## Details

`scale` shrinks the cells around their centres: a cell of scale `s` has
sides `s` times as long as a full cell, hence an area `s^2` times as
large. A scale of `NA` omits the cell.

## See also

Other plotting data:
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md),
[`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
[`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md),
[`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md),
[`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md),
[`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md),
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md),
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)

## Examples

``` r
grid <- som_grid(3, 2, topology = "hexagonal")
head(grid_cells(grid))
#>   unit   x        y
#> 1    1 1.5 2.154701
#> 2    1 1.0 2.443376
#> 3    1 0.5 2.154701
#> 4    1 0.5 1.577350
#> 5    1 1.0 1.288675
#> 6    1 1.5 1.577350

# cells whose areas are proportional to the numbers of observations
map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), iris[1:4])
sizes <- tidy(map)$size
cells <- grid_cells(map, scale = sqrt(sizes / max(sizes)))
library(ggplot2)
ggplot(cells, aes(x, y, group = unit)) +
  geom_polygon() +
  coord_equal()
```
