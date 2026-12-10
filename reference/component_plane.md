# Component plane of a self-organising map

`component_plane()` draws a component plane of a self-organising map
fitted to vector data (Vesanto, 2002): the prior structure is drawn as a
grid of hexagons or squares, coloured according to the value of one
coordinate (one variable) of the prototypes of the units.

## Usage

``` r
component_plane(som, dim = 1, ...)
```

## Arguments

- som:

  a fitted map, an object of class `"som_numeric"`.

- dim:

  the index of the coordinate to display.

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
[`distance.grid()`](https://fabrice-rossi.github.io/yasomi/reference/distance.grid.md),
[`grid2lines()`](https://fabrice-rossi.github.io/yasomi/reference/grid2lines.md),
[`hit_map()`](https://fabrice-rossi.github.io/yasomi/reference/hit_map.md),
[`identify.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/identify.som_grid.md),
[`plot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_fit.md),
[`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md),
[`plot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_prototype_dist.md),
[`plot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_tune.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)

## Examples

``` r
X <- scale(iris[1:4])
som <- fit(som_model(som_grid(xdim = 10, ydim = 10, topology = "hex")), X)

# display the component planes
spar <- par(mfrow = c(2, 2))
for (i in 1:ncol(X)) {
  component_plane(som, i, main = colnames(X)[i])
}

par(spar)
```
