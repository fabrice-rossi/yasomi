# Borders between groups of units of a self-organising map

`grid_borders()` gives the sides shared by the cells of neighbouring
units that belong to different groups, e.g. different super-clusters
(see
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)):
drawn over a display of the map, they delimit the regions of the groups.
The side shared by neighbours across the edges of a cylinder or a torus
(see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md))
is drawn twice, on the edge of the map next to each of the two cells.

## Usage

``` r
grid_borders(x, groups)
```

## Arguments

- x:

  a prior structure, an object of class `"som_grid"` (see
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)),
  or a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- groups:

  the group of each unit, a vector with one value per unit, `NA` for a
  unit of no group: the sides between a group and a unit of no group are
  borders, not those between two units of no group.

## Value

A data frame with one row per side between cells of different groups
(two for the neighbours across the edges of a cylinder or a torus) and
columns `from` and `to` (the indices of the two units, `from < to`),
`x`, `y`, `xend` and `yend` (the ends of the side), as expected by
[`ggplot2::geom_segment()`](https://ggplot2.tidyverse.org/reference/geom_segment.html).

## See also

Other plotting data:
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md),
[`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
[`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md),
[`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md),
[`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md),
[`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md),
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md),
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)

## Examples

``` r
grid <- som_grid(4, 3)
grid_borders(grid, groups = rep(1:2, each = 6))
#>   from to   x   y xend yend
#> 1    3  7 2.5 2.5  3.5  2.5
#> 2    4  8 3.5 2.5  4.5  2.5
#> 3    5  9 0.5 1.5  1.5  1.5
#> 4    6  7 2.5 1.5  2.5  2.5
#> 5    6 10 1.5 1.5  2.5  1.5
library(ggplot2)
groups <- c(1, 1, 2, 2, 1, 1, 2, 2, 3, 3, 3, 2)
ggplot(grid_cells(grid), aes(x, y)) +
  geom_polygon(aes(group = unit, fill = factor(groups[unit]))) +
  geom_segment(aes(xend = xend, yend = yend),
    data = grid_borders(grid, groups), linewidth = 1
  ) +
  coord_equal()
```
