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
[`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md),
[`autoplot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md),
[`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md),
[`autoplot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_tune.md)

## Examples

``` r
X <- scale(iris[1:4])
code <- colour_code(X, 50)
pairs(X, bg = rainbow(50)[code], pch = 21)
```
