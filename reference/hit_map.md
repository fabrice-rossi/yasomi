# Hit map of a self-organising map

`hit_map()` draws the hit map of a fitted self-organising map (Vesanto,
2002): the prior structure is drawn as a grid of hexagons or squares
whose areas are proportional to the numbers of observations assigned to
the units.

## Usage

``` r
hit_map(som, border = NA, with_grid = TRUE, ...)
```

## Arguments

- som:

  a fitted map, an object of class `"som_fit"`.

- border:

  the colour of the borders of the cells. The default, `NA`, omits the
  borders; `NULL` uses `par("fg")` (see
  [`graphics::polygon()`](https://rdrr.io/r/graphics/polygon.html) and
  [`graphics::rect()`](https://rdrr.io/r/graphics/rect.html)).

- with_grid:

  whether each unit is drawn as two cells, an enclosing cell of standard
  size (see
  [`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md))
  and an inner cell whose area gives the number of observations; when
  `FALSE`, only the inner cells are drawn.

- ...:

  additional arguments passed to
  [`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md).

## Value

`NULL`; the function is called for the plot it draws.

## References

Vesanto, J. (2002) *Data Exploration Process Based on the
Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
Computing Series No. 115.

## See also

Other graphical tools:
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md),
[`component_plane()`](https://fabrice-rossi.github.io/yasomi/reference/component_plane.md),
[`distance.grid()`](https://fabrice-rossi.github.io/yasomi/reference/distance.grid.md),
[`grid2lines()`](https://fabrice-rossi.github.io/yasomi/reference/grid2lines.md),
[`identify.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/identify.som_grid.md),
[`plot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_fit.md),
[`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md),
[`plot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_prototype_dist.md),
[`plot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_tune.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)

## Examples

``` r
X <- scale(iris[1:4])
som <- fit(som_model(som_grid(xdim = 7, ydim = 7, topology = "hex")), X)
hit_map(som)


# with another colour and borders of the default colour
hit_map(som, col = "blue", border = NULL)
```
