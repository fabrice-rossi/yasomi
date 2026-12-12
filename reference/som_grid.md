# Prior structure of a self-organising map

`som_grid()` creates the prior structure (the grid) of a self-organising
map: a set of units at positions in the plane, on a rectangular or
hexagonal lattice. The distances between these positions define the
neighbourhood relations between the units (see
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)).

## Usage

``` r
som_grid(
  xdim,
  ydim,
  topology = c("rectangular", "hexagonal"),
  distance = c("euclidean", "manhattan", "maximum")
)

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

- distance:

  the distance between the units, `"euclidean"` (default), `"manhattan"`
  or `"maximum"` (rectangular grids only); see Details.

- ...:

  not used.

- x, object:

  an object of class `"som_grid"`.

## Value

`som_grid()` returns an object of class `"som_grid"`, a list with
components

- `pts`: a two-column matrix of the positions of the units;

- `xdim`, `ydim`, `topology`, `distance`: as in the arguments;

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

The distances between the units are, by default, the Euclidean distances
between their positions. With `distance = "manhattan"`, the distance
between two units is the number of steps between direct neighbours that
lead from one to the other: the sum of the absolute differences of their
coordinates in a rectangular grid, where each unit has four direct
neighbours, the length of the shortest path on the lattice in a
hexagonal grid, where each unit has six. With `distance = "maximum"`
(rectangular grids only), it is the largest absolute difference of their
coordinates: the units at distance 1 from a unit are its eight
neighbours, diagonals included, and the units within a distance \\r\\
form a square. The neighbourhood kernels of the training (see
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)),
the topographic error and the other measures based on the distances of
the grid use these distances; the displays and the measures based on the
direct neighbours of the units (u-matrix, connectivity, topographic
function, contiguous super-clusters) use the positions of the units.

The size of the grid, `diam`, sets the default radii of the training.
For a rectangular grid, it is the distance between the corners of the
rectangle covered by the cells of the units: \\\sqrt{xdim^2 + ydim^2}\\
with the Euclidean distance, \\xdim + ydim\\ with the Manhattan distance
and \\\max(xdim, ydim)\\ with the maximum distance. For a hexagonal
grid, it is the distance between the first and the last unit.

The print and summary methods describe the grid;
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md)
draws it with ggplot2.

## See also

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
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

# square neighbourhoods
som_grid(10, 7, distance = "maximum")$dist[1:4, 1:4]
#>   1 2 3 4
#> 1 0 1 2 3
#> 2 1 0 1 2
#> 3 2 1 0 1
#> 4 3 2 1 0
ggplot2::autoplot(som_grid(9, 11, topology = "hexagonal"))
```
