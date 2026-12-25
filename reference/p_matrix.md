# P-matrix and U\*-matrix of a self-organising map

`p_matrix()` computes the P-matrix of a fitted self-organising map
(Ultsch, 2003a): the density of the data at each prototype, the
(weighted) number of observations whose distance to the prototype is at
most `radius`. `u_star_matrix()` computes the U\*-matrix (Ultsch,
2003b), the u-matrix (see
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md))
corrected by the density: inside a cluster, where the density is high,
the distances between neighbouring prototypes are reduced, so that the
borders between clusters stand out. With \\U\\ the u-matrix and \\P\\
the P-matrix of the units, the U\*-matrix is \$\$U^\* = U
\left(\frac{P - \bar{P}}{\bar{P} - \max P} + 1\right),\$\$ equal to
\\U\\ at the mean density, to 0 at the largest one and larger than \\U\\
in the sparse regions (the u-matrix itself when the density is
constant).

## Usage

``` r
p_matrix(x, radius = NULL)

u_star_matrix(x, radius = NULL)
```

## Arguments

- x:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)), whose
  training data were kept (`keep_data = TRUE` in
  [`fit()`](https://generics.r-lib.org/reference/fit.html), not needed
  for dissimilarities when `radius` is given).

- radius:

  `NULL` (default, the Pareto radius, see Details) or the radius of the
  spheres around the prototypes, in the space of the data (the scaled
  data for maps fitted with `scaling`, see
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)).

## Value

A data frame with one row per unit and columns `unit`, `x` and `y` (the
position of the unit in the coordinates of the prior structure) and
`density` (`p_matrix()`) or `distance` (`u_star_matrix()`), with the
radius as attribute `"radius"`.

## Details

The distances between the observations and the prototypes are those of
the training (see
[`predict.som_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)):
Euclidean distances for vector data, the relational formula for
dissimilarities, distances in the feature space for kernels. Maps fitted
to contingency tables are not supported: their rows and columns are in
two different spaces. Nor is a GTM, whose model is a density: its
magnification factors (see
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md))
and its posterior mass (the `"mass"` display of
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md))
tell where the data are. Both functions stop with an error of class
`"yasomi_error_unsupported"` for these maps.

The default radius is the Pareto radius of Ultsch (2005): the 18th
percentile of the distances between pairs of distinct observations (each
pair weighted by the product of the weights of its observations), or the
smallest positive distance when this percentile is 0. It is computed on
the training data, which must have been kept in the map
(`keep_data = TRUE` in
[`fit()`](https://generics.r-lib.org/reference/fit.html)), on 2000
observations evenly spaced in the data when there are more.

## References

Ultsch, A. (2003a) Maps for the visualization of high-dimensional data
spaces, in: *Proceedings of the Workshop on Self-Organizing Maps (WSOM
2003)*, Kitakyushu, Japan, pp. 225–230.

Ultsch, A. (2003b) U\*-matrix: a tool to visualize clusters in high
dimensional data, Technical Report 36, Department of Mathematics and
Computer Science, University of Marburg, Germany.

Ultsch, A. (2005) Pareto density estimation: a density estimation for
knowledge discovery, in: *Innovations in Classification, Data Science,
and Information Systems*, Springer, pp. 91–100.

## See also

[`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
to display them (`type = "p_matrix"` and `type = "u_star_matrix"`).

Other plotting data:
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md),
[`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
[`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md),
[`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md),
[`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md),
[`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md),
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md),
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)

## Examples

``` r
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
density <- p_matrix(map)
attr(density, "radius")
#> [1] 1.093493
head(density)
#>   unit x        y density
#> 1    1 1 4.464102      12
#> 2    2 2 4.464102      28
#> 3    3 3 4.464102      11
#> 4    4 4 4.464102      43
#> 5    5 5 4.464102      19
#> 6    6 6 4.464102       3
head(u_star_matrix(map))
#>   unit x        y  distance
#> 1    1 1 4.464102 2.1103797
#> 2    2 2 4.464102 1.2924861
#> 3    3 3 4.464102 2.6190649
#> 4    4 4 4.464102 0.1813623
#> 5    5 5 4.464102 1.5705781
#> 6    6 6 4.464102 3.7486677
```
