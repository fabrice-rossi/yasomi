# Colour coding of data with a self-organising map

`colour_code()` maps observations to integers in an organised way: close
observations should be assigned close integers, and conversely. The
coding is obtained by fitting a one-dimensional self-organising map (a
chain of `n_colours` units) to the data: the code of an observation is
the index of its best matching unit. Its main use is a colour-based
linking between views of the data (Vesanto, 2002).

## Usage

``` r
colour_code(data, n_colours)
```

## Arguments

- data:

  a matrix or a data frame of observations.

- n_colours:

  the number of colours, i.e. of units of the map.

## Value

An integer vector with the code, between 1 and `n_colours`, of each
observation.

## References

Vesanto, J. (2002) *Data Exploration Process Based on the
Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
Computing Series No. 115.

## See also

Other graphical tools:
[`component_plane()`](https://fabrice-rossi.github.io/yasomi/reference/component_plane.md),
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
code <- colour_code(X, 50)
pairs(X, bg = rainbow(50)[code], pch = 21)
```
