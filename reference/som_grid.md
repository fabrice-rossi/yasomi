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
  wrap = c("none", "horizontal", "vertical", "both")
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

- wrap:

  the edges of the map that are glued: `"none"` (default, a sheet),
  `"horizontal"` (the left and right edges, a cylinder), `"vertical"`
  (the top and bottom edges, a cylinder) or `"both"` (a torus); see
  Details.

- ...:

  not used.

- x, object:

  an object of class `"som_grid"`.

## Value

`som_grid()` returns an object of class `"som_grid"`, a list with
components

- `pts`: a two-column matrix of the positions of the units, with columns
  `x` and `y`: the first unit at the top left corner, at `x = 1`, the
  bottom row at `y = 1`, neighbouring units at a distance of 1 (on a
  hexagonal grid, every other row, from the second one from the top,
  shifted by half a unit to the right);

- `xdim`, `ydim`, `topology`, `distance`: as in the arguments (with
  `xdim` and `ydim` exchanged for a single column);

- `wrap`: the directions in which the grid wraps, as in the arguments
  but without the sides of a single unit (`"horizontal"` for a ring);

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
grids only) comes from his SAS programs (Letrémy, 2005) and SOMbrero. It
is the maximum distance, except between direct neighbours (in the same
row or column), at distance 1/2: with the zero-one kernel, the radius
1/2 selects a unit and its four direct neighbours, between the unit
alone (radius 0) and the square of its eight neighbours (radius 1).
Meant for the zero-one kernel and Letrémy's annealing
(`decrease = "letremy"` in
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)),
it is not a metric: two steps along a row are at distance 2, not 1. The
neighbourhood kernels of the training (see
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md))
use these distances, as do the measures based on the distances of the
grid
([`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md),
[`topographic_product()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_product.md),
the neighbourhood frequencies of
[`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)).
The displays and the measures based on the neighbours of the units use
the direct neighbours of the lattice, whatever the distance (and the
diagonal units with `diagonals = TRUE`, see
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md)).
These displays and measures are the topographic error, the error of
Kaski and Lagus, the connectivity, the topographic function, the
u-matrix and the contiguous super-clusters.

By default, the grid is a sheet, with edges. `wrap` glues opposite edges
of the map. With `wrap = "horizontal"`, the left and right edges are
glued: the last unit of each row is a direct neighbour of the first one,
each row is a ring and the grid is a cylinder. With `wrap = "vertical"`,
the top and bottom edges are glued: the last row is a neighbour of the
first row, each column is a ring and the grid is a cylinder too. With
`wrap = "both"`, the grid is a torus. A side of a single unit does not
wrap: a single row that wraps horizontally (or in both directions) is a
ring, and a single column is laid out as a row, with its wrap. Along a
direction in which the grid wraps, every unit has the same
neighbourhood: the units on the edges of the map are not pulled towards
its inside, as the units on the edges of a sheet are. The distance
between two units is the shortest distance between the first one and the
copies of the second one translated by the periods of the grid, `xdim`
horizontally and the height of the `ydim` rows vertically, with any of
the distances above. A grid that wraps horizontally has at least three
units per row; a rectangular grid that wraps vertically has at least
three rows, a hexagonal one an even number of rows, at least four (its
rows are shifted alternately): the neighbours across the edges of the
map are then not direct neighbours too. A cylinder or a torus is drawn
as the sheet obtained by cutting it along the edges that are glued. What
lies between neighbours across these edges is drawn on the edges, next
to each of the two units: borders between super-clusters, connections,
values of the full u-matrix (see
[`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md)
and
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)).
The PCA initialisation lays a torus on a flat torus and a cylinder on an
elliptic cylinder in the space of the data (see
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)).
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md)
creates a closed prior structure without edges, a sphere.

The size of the grid, `diam`, sets the default radii of the training.
For a rectangular grid, it is the distance between the corners of the
rectangle covered by the cells of the units: \\\sqrt{xdim^2 + ydim^2}\\
with the Euclidean distance, \\xdim + ydim\\ with the Manhattan distance
and \\\max(xdim, ydim)\\ with the maximum distance and Letrémy's. For a
hexagonal grid, it is the distance between the first and the last unit.
The size of a rectangular grid that wraps is computed with its sides
halved in the directions in which it wraps: the largest distance between
two points of the continuous cylinder or torus. That of a hexagonal grid
that wraps is the largest distance between two of its units.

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
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md),
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md),
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md),
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
[`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md),
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md),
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
torus <- som_grid(10, 7, wrap = "both")
torus
#> Prior structure for a self-organising map: rectangular grid of 10 x 7 units,
#> wrapped into a torus, diameter 6.103.
torus$dist[1, c(2, 10, 11, 61)]
#>  2 10 11 61 
#>  1  1  1  1 

# a cylinder: each row is a ring, but the first and last rows are apart
cylinder <- som_grid(10, 7, wrap = "horizontal")
cylinder
#> Prior structure for a self-organising map: rectangular grid of 10 x 7 units,
#> wrapped horizontally into a cylinder, diameter 8.602.
cylinder$dist[1, c(2, 10, 11, 61)]
#>  2 10 11 61 
#>  1  1  1  6 
ggplot2::autoplot(som_grid(9, 11, topology = "hexagonal"))
```
