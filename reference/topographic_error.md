# Topographic error of a self-organising map

`topographic_error()` computes the topographic error of a fitted
self-organising map (Kiviluoto, 1996): the proportion of the
observations whose best and second best matching units are not
neighbours in the prior structure. It measures the continuity of the
mapping from the data to the grid: a well organised map, whose
neighbouring units have close prototypes, has a low topographic error; a
folded or twisted map a high one.

## Usage

``` r
topographic_error(
  object,
  new_data = NULL,
  weights = NULL,
  diagonals = FALSE,
  ...
)
```

## Arguments

- object:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- new_data:

  optional new observations, represented as for
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md).

- weights:

  optional weights of the observations, which act as replication counts,
  as in [`fit()`](https://generics.r-lib.org/reference/fit.html):
  weights of the observations of `new_data` or, without `new_data`, of
  the training observations, replacing those used to fit the map (by
  default, the weights of the training data are used).

- diagonals:

  whether the diagonal units of a rectangular grid are neighbours: eight
  neighbours per unit instead of the four direct ones (`FALSE`,
  default). No effect on a hexagonal grid, whose units have six
  neighbours.

- ...:

  additional arguments passed to
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)
  with `new_data`: `new_data_norms` for a kernel map.

## Value

The topographic error, a proportion between 0 and 1, of the map on the
data used to fit it if `new_data` is `NULL` (those data must have been
kept in the fitted map, with `keep_data = TRUE` in
[`fit()`](https://generics.r-lib.org/reference/fit.html), except for a
relational map), on `new_data` otherwise.

## Details

Two units are neighbours when they are adjacent in the lattice of the
prior structure (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)),
across the edges of a cylinder or a torus too: a unit has six neighbours
in a hexagonal grid and four in a rectangular one (the diagonal units
are not neighbours), as in the SOM Toolbox (Vesanto et al., 2000), eight
with `diagonals = TRUE`; fewer on the edges of a grid that do not wrap.
The neighbours do not depend on the distance of the grid, so that maps
trained with different distances are compared on the same neighbours.
With the maximum distance or Letrémy's, the diagonal units are at
distance 1: `diagonals = TRUE` then counts as neighbours all the units
at distance at most 1.
[`connectivity()`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md),
[`topographic_function()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_function.md)
and
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
use the same neighbours.

The best and second best matching units are those of the distances
between the observations and all the prototypes, as for
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md).
The proportion is weighted by the weights of the observations
(`weights`, or those of the training data by default). A map with a
single unit has no topographic error.

## References

Kiviluoto, K. (1996) Topology preservation in self-organizing maps, in:
*Proceedings of the International Conference on Neural Networks
(ICNN'96)*, IEEE, vol. 1, pp. 294–299.

Pölzlbauer, G. (2004) Survey and comparison of quality measures for
self-organizing maps, in: J. Paralič, G. Pölzlbauer and A. Rauber
(eds.), *Proceedings of the Fifth Workshop on Data Analysis (WDA'04)*,
Elfa Academic Press, pp. 67–82.

Vesanto, J., Himberg, J., Alhoniemi, E. and Parhankangas, J. (2000) *SOM
Toolbox for Matlab 5*, Report A57, Helsinki University of Technology.

## See also

Other quality measures:
[`distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md),
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md),
[`quantisation_error.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md),
[`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md),
[`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md),
[`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)

## Examples

``` r
X <- scale(na.omit(countries[, 8:26]))
grid <- som_grid(8, 6, topology = "hexagonal")

# with a final radius of 0, the last steps of the training ignore the
# neighbourhoods: the quantisation error is low, the topographic error high
map <- fit(som_model(grid), X)
c(quantisation_error(map), topographic_error(map))
#> [1] 2.7020003 0.2479339

# a larger final radius keeps the map organised
map <- fit(som_model(grid, min_radius = 1), X)
c(quantisation_error(map), topographic_error(map))
#> [1] 4.05904305 0.05785124

# on a rectangular grid, the diagonal units can count as neighbours
map <- fit(som_model(som_grid(8, 6, distance = "maximum")), X)
c(topographic_error(map), topographic_error(map, diagonals = TRUE))
#> [1] 0.44628099 0.09090909
```
