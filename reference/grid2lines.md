# Lines of the prior structure of a self-organising map

`grid2lines()` builds a matrix of coordinates that draws the edges
between the prototypes of direct neighbours in the prior structure, e.g.
with [`graphics::lines()`](https://rdrr.io/r/graphics/lines.html): it
repeats the rows of `prototypes` along the lines of the grid, with rows
of `NA` between unconnected prototypes.

## Usage

``` r
grid2lines(som, prototypes)
```

## Arguments

- som:

  a fitted map, an object of class `"som_fit"`.

- prototypes:

  a matrix of coordinates of the units, one row per unit (the prototypes
  of `som` by default).

## Value

A matrix with the same number of columns as `prototypes`.

## Details

Any coordinates of the units can be used instead of the prototypes, e.g.
their positions in a nonlinear projection of the prototypes (see the
examples of
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)).
For relational and kernel maps, whose prototypes are not coordinates,
`prototypes` must be given.

## See also

Other graphical tools:
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md),
[`component_plane()`](https://fabrice-rossi.github.io/yasomi/reference/component_plane.md),
[`distance.grid()`](https://fabrice-rossi.github.io/yasomi/reference/distance.grid.md),
[`hit_map()`](https://fabrice-rossi.github.io/yasomi/reference/hit_map.md),
[`identify.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/identify.som_grid.md),
[`plot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_fit.md),
[`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md),
[`plot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_prototype_dist.md),
[`plot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_tune.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)

## Examples

``` r
X <- cbind(rnorm(500), rnorm(500))
sg <- som_grid(xdim = 7, ydim = 7, topology = "rect")
som <- fit(som_model(sg), X)

# display the data, the prototypes and the prior structure
plot(X, pch = "+", col = "red")
lines(grid2lines(som), type = "b", pch = 20)
```
