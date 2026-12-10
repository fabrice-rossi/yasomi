# Identify cells in a plot of the prior structure

Reads the position of the pointer when the (first) mouse button is
pressed, on a plot of the prior structure (see
[`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md)):
the closest cell is identified and highlighted, if it was not already
selected. This is repeated until `n` cells are identified or the user
stops (see
[`graphics::identify()`](https://rdrr.io/r/graphics/identify.html)).

## Usage

``` r
# S3 method for class 'som_grid'
identify(x, n = x$size, ...)
```

## Arguments

- x:

  the prior structure, an object of class `"som_grid"`.

- n:

  the maximum number of cells to identify.

- ...:

  not used.

## Value

An integer vector of the indices of the identified cells.

## See also

Other graphical tools:
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md),
[`component_plane()`](https://fabrice-rossi.github.io/yasomi/reference/component_plane.md),
[`distance.grid()`](https://fabrice-rossi.github.io/yasomi/reference/distance.grid.md),
[`grid2lines()`](https://fabrice-rossi.github.io/yasomi/reference/grid2lines.md),
[`hit_map()`](https://fabrice-rossi.github.io/yasomi/reference/hit_map.md),
[`plot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_fit.md),
[`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md),
[`plot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_prototype_dist.md),
[`plot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_tune.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)

## Examples

``` r
if (FALSE) { # interactive()
sg <- som_grid(xdim = 5, ydim = 5, topology = "hex")
plot(sg)
identify(sg, n = 3)
}
```
