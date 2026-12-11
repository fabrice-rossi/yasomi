# Prior structure of a self-organising map

`som_grid()` creates the prior structure (the grid) of a self-organising
map: a set of units at positions in the plane, on a rectangular or
hexagonal lattice. The distances between these positions define the
neighbourhood relations between the units (see
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)).

## Usage

``` r
som_grid(xdim, ydim, topology = c("rectangular", "hexagonal"))

# S3 method for class 'som_grid'
summary(object, ...)

# S3 method for class 'som_grid'
format(x, ...)

# S3 method for class 'som_grid'
print(x, ...)
```

## Arguments

- xdim:

  the horizontal dimension of the grid (number of units per row), a
  positive integer.

- ydim:

  the vertical dimension of the grid (number of rows), a positive
  integer.

- topology:

  the topology of the grid, `"rectangular"` (default) or `"hexagonal"`.

- ...:

  not used.

- x, object:

  an object of class `"som_grid"`.

## Value

`som_grid()` returns an object of class `"som_grid"`, a list with
components

- `pts`: a two-column matrix of the positions of the units;

- `xdim`, `ydim`, `topology`: as in the arguments;

- `size`: the number of units, `xdim * ydim`;

- `diam`: the size of the grid (see Details);

- `dist`: the matrix of the distances between the units.

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly,
[`format()`](https://rdrr.io/r/base/format.html) a character vector and
[`summary()`](https://rdrr.io/r/base/summary.html) the grid itself,
which [`print()`](https://rdrr.io/r/base/print.html) then describes.

## Details

The units are laid out row by row, from the top left corner. In a
hexagonal grid, the rows are \\\sqrt{3}/2\\ apart and every other row is
shifted by one half, so that each unit is at distance 1 from its six
direct neighbours. A grid with `xdim = 1` is transposed into a single
row.

The size of the grid, `diam`, sets the default radii of the training. It
is \\\sqrt{xdim^2 + ydim^2}\\ for a rectangular grid and the distance
between the first and the last unit for a hexagonal one.

The print and summary methods describe the grid;
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md)
draws it with ggplot2.

## See also

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`update.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)

## Examples

``` r
# a rectangular grid
sg <- som_grid(10, 7)
sg
#> Prior structure for a self-organising map: rectangular grid of 10 x 7 units,
#> diameter 12.21.

# a hexagonal one
som_grid(9, 11, topology = "hexagonal")
#> Prior structure for a self-organising map: hexagonal grid of 9 x 11 units,
#> diameter 11.79.
ggplot2::autoplot(som_grid(9, 11, topology = "hexagonal"))
```
