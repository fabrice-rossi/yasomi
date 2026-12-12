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
  distance = c("euclidean", "manhattan", "maximum", "letremy"),
  toroidal = FALSE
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

  the distance between the units, `"euclidean"` (default),
  `"manhattan"`, `"maximum"` or `"letremy"` (the last two on rectangular
  grids only); see Details.

- toroidal:

  whether the grid is a torus, whose opposite edges are glued (default
  `FALSE`); see Details.

- ...:

  not used.

- x, object:

  an object of class `"som_grid"`.

## Value

`som_grid()` returns an object of class `"som_grid"`, a list with
components

- `pts`: a two-column matrix of the positions of the units;

- `xdim`, `ydim`, `topology`, `distance`, `toroidal`: as in the
  arguments;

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
form a square. Letrémy's distance (`distance = "letremy"`, rectangular
grids only), from his SAS programs (Letrémy, 2005) and SOMbrero, is the
maximum distance, except between direct neighbours (in the same row or
column), at distance 1/2: with the zero-one kernel, the radius 1/2
selects a unit and its four direct neighbours, between the unit alone
(radius 0) and the square of its eight neighbours (radius 1). Meant for
the zero-one kernel and Letrémy's annealing (`decrease = "letremy"` in
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)),
it is not a metric: two steps along a row are at distance 2, not 1. The
neighbourhood kernels of the training (see
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)),
the topographic error and the other measures based on the distances of
the grid use these distances; the displays and the measures based on the
direct neighbours of the units (u-matrix, connectivity, topographic
function, contiguous super-clusters) use the positions of the units.

With `toroidal = TRUE`, the grid is a torus: its opposite edges are
glued, so that the last unit of each row is a direct neighbour of the
first one, and the last row a neighbour of the first row; a grid with a
single row is a ring. Every unit then has the same neighbourhood: the
units on the edges of the map are not pulled towards its inside, as the
units on the edges of a sheet are. The distance between two units is the
shortest distance between the first one and the copies of the second one
translated by the periods of the torus, `xdim` horizontally and the
height of the `ydim` rows vertically, with any of the distances above.
Each side of a rectangular torus has a single unit or at least three
units (so that the neighbours across the edges of the map are not direct
neighbours too); a hexagonal torus has a single row or an even number of
rows, at least four (its rows are shifted alternately). A torus is drawn
as the sheet obtained by cutting it along the edges of the map: what
lies between neighbours across these edges (borders between
super-clusters, connections, values of the full u-matrix) is drawn on
the edges, next to each of the two units (see
[`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md)
and
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)).
The PCA initialisation lays a torus on a flat torus in the space of the
data (see
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)).

The size of the grid, `diam`, sets the default radii of the training.
For a rectangular grid, it is the distance between the corners of the
rectangle covered by the cells of the units: \\\sqrt{xdim^2 + ydim^2}\\
with the Euclidean distance, \\xdim + ydim\\ with the Manhattan distance
and \\\max(xdim, ydim)\\ with the maximum distance and Letrémy's. For a
hexagonal grid, it is the distance between the first and the last unit.
The size of a rectangular torus is half the size of the sheet, the
largest distance between two points of the continuous torus; that of a
hexagonal torus is the largest distance between two of its units.

The print and summary methods describe the grid;
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md)
draws it with ggplot2.

## References

Letrémy, P. (2005) Programmes basés sur l'algorithme de Kohonen et
dédiés à l'analyse des données, SAS/IML programs.

Villa-Vialaneix, N. et al. SOMbrero: SOM bound to realize Euclidean and
relational outputs, R package,
<https://CRAN.R-project.org/package=SOMbrero>.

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
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md),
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

# Letrémy's distance: the direct neighbours at distance 1/2
som_grid(10, 7, distance = "letremy")$dist[1:4, c(1:4, 11:14)]
#>     1   2   3   4  11  12  13  14
#> 1 0.0 0.5 2.0 3.0 0.5 1.0 2.0 3.0
#> 2 0.5 0.0 0.5 2.0 1.0 0.5 1.0 2.0
#> 3 2.0 0.5 0.0 0.5 2.0 1.0 0.5 1.0
#> 4 3.0 2.0 0.5 0.0 3.0 2.0 1.0 0.5

# a torus: the first unit is a neighbour of the last unit of its row
# (10) and of the first unit of the last row (61)
torus <- som_grid(10, 7, toroidal = TRUE)
torus
#> Prior structure for a self-organising map: toroidal rectangular grid of 10 x 7
#> units, diameter 6.103.
torus$dist[1, c(2, 10, 11, 61)]
#>  2 10 11 61 
#>  1  1  1  1 
ggplot2::autoplot(som_grid(9, 11, topology = "hexagonal"))
```
