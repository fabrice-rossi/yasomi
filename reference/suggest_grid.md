# Suggest a prior structure for data

`suggest_grid()` suggests the dimensions of a grid for data, with the
heuristics of the SOM Toolbox for Matlab (Vesanto et al., 2000): by
default \\5\sqrt{n}\\ units for \\n\\ observations, and sides in the
ratio of the standard deviations of the data along their first two
principal axes. The PCA initialisation
([`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md))
lays the grid along these axes, within two standard deviations of the
centre of the data: a grid in the same proportions as the data keeps
this layout regular.

## Usage

``` r
suggest_grid(
  data,
  units = NULL,
  topology = c("rectangular", "hexagonal"),
  distance = c("euclidean", "manhattan", "maximum", "letremy"),
  wrap = c("none", "horizontal", "vertical", "both"),
  scaling = c("none", "centre", "unit_variance"),
  factors = c("balanced", "raw", "standardised", "famd"),
  ordered = c("indicators", "integer"),
  weights = NULL
)
```

## Arguments

- data:

  the data: a numeric matrix, a data frame (with factors, as for
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)),
  a `"dist"` object, a kernel matrix, a Nyström approximation (see
  [`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md))
  or principal coordinates (see
  [`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)).

- units:

  the approximate number of units of the grid, by default \\5\sqrt{n}\\
  rounded up for \\n\\ observations.

- topology, distance, wrap:

  the topology of the grid, the distance between its units and the edges
  glued together (see
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)).

- scaling:

  the scaling of vector data, as in
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md):
  `"none"` (default), `"centre"` or `"unit_variance"`.

- factors, ordered:

  the coding of the factors of a data frame, as in
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).

- weights:

  optional weights of the observations.

## Value

A prior structure, an object of class `"som_grid"` (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)).

## Details

The principal axes are those of the PCA initialisation: a principal
component analysis for vector data, scaled as `scaling` asks (see the
section "Scaling" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)),
its factors coded as `factors` and `ordered` ask (see the section
"Factors" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)),
with their missing values replaced by the means of their variables; a
classical multidimensional scaling for dissimilarities; a kernel
principal component analysis for a kernel matrix. All are weighted by
`weights`. With a ratio \\\rho\\ between the first two standard
deviations, the grid has \\y\_{dim} = \sqrt{u / (\rho h)}\\ rows,
rounded, for \\u\\ = `units`, where \\h\\ is the distance between two
rows (1 for a rectangular grid, \\\sqrt{3}/2\\ for a hexagonal one), and
\\x\_{dim} = u / y\_{dim}\\ units per row, rounded, so that the width of
the grid is about \\\rho\\ times its height. Data with a single
principal axis get a chain of units. The number of units of the grid is
close to `units`, not always equal to it.

A grid that wraps (see `wrap` in
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md))
is laid out by the PCA initialisation on ellipses that span two standard
deviations along principal axes (see
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)),
and its proportions follow their perimeters instead. Around a cylinder,
the ellipse lies along the pair of the first three axes whose standard
deviations are the closest, and the cylinder runs along the remaining
axis, over four standard deviations: \\\rho\\ is the ratio of the
perimeter of the ellipse and of this length, that of the side that wraps
(the width of the grid for `"horizontal"`, its height for `"vertical"`)
and of the other side. A torus lies on two ellipses, those of the first
two axes and of the next two: \\\rho\\ is the ratio of their perimeters,
the longer side of the grid going around the first. A side that wraps
has at least three units, and a hexagonal grid that wraps vertically an
even number of rows, at least four. Data in a plane (two principal axes)
give a cylinder of zero length, a ring of a single row, and so do data
in fewer than three dimensions on a torus.

The size of the grid remains a choice:
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
and [`glance()`](https://generics.r-lib.org/reference/glance.html)
compare the quality of maps of different sizes (see
[`vignette("quality", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md)).

## References

Vesanto, J., Himberg, J., Alhoniemi, E. and Parhankangas, J. (2000) *SOM
Toolbox for Matlab 5*, Report A57, Helsinki University of Technology.

## See also

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md),
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md),
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md),
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
[`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md),
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`update.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)

## Examples

``` r
X <- scale(iris[1:4])
grid <- suggest_grid(X, topology = "hexagonal")
grid
#> Prior structure for a self-organising map: hexagonal grid of 10 x 6 units,
#> diameter 10.44.
# the standard deviations along the first two principal axes
prcomp(X)$sdev[1:2]
#> [1] 1.7083611 0.9560494
# a smaller grid in the same proportions
suggest_grid(X, units = 30)
#> Prior structure for a self-organising map: rectangular grid of 8 x 4 units,
#> diameter 8.944.
# a cylinder around the first two axes, short along the third one
suggest_grid(X, wrap = "horizontal")
#> Prior structure for a self-organising map: rectangular grid of 31 x 2 units,
#> wrapped horizontally into a cylinder, diameter 15.63.
# a torus around the first two axes and the next two
suggest_grid(X, topology = "hexagonal", wrap = "both")
#> Prior structure for a self-organising map: hexagonal grid of 16 x 4 units,
#> wrapped into a torus, diameter 8.185.
```
