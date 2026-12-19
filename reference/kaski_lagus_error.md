# Kaski and Lagus' error measure of a self-organising map

`kaski_lagus_error()` computes the error measure of a fitted
self-organising map defined by Kaski and Lagus (1996). It combines the
quantisation error with a measure of continuity: close observations in
the original space should be mapped to close units in the prior
structure.

## Usage

``` r
kaski_lagus_error(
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

The error measure (a single number) of the map on the data used to fit
it if `new_data` is `NULL` (those data must have been kept in the fitted
map, with `keep_data = TRUE` in
[`fit()`](https://generics.r-lib.org/reference/fit.html), except for a
relational map), on `new_data` otherwise.

## Details

For each observation, the error is the distance between the observation
and the prototype of its best matching unit, plus the length of the
shortest path from this unit to the second best matching unit of the
observation, in the graph whose nodes are the units, whose edges link
neighbouring units in the prior structure, and whose edge lengths are
the distances between the corresponding prototypes (see
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)).
The neighbours are those of
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md):
the four direct neighbours of a unit in a rectangular grid, eight with
`diagonals = TRUE`, and six in a hexagonal grid, whatever the distance
of the grid (the diagonal edges shorten the paths). The measure is the
mean of these errors over the observations, weighted by the weights of
the observations (`weights`, or those of the training data by default).
A map with a single unit has no second best matching unit: its paths
have no length, and the measure is the mean distance between the
observations and the prototype.

The distances are computed as for
[`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md).
For a relational map, negative squared dissimilarities given by the
relational formula are replaced by zero, with a warning. For a map of a
contingency table (KORRESP), the rows are compared with the prototypes
on the part of the row profiles, and the lengths of the paths between
their units are measured on that part too; likewise for the columns.

## References

Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps, in: C.
von der Malsburg, W. von Seelen, J. Vorbrüggen and B. Sendhoff (eds.),
*Proceedings of the International Conference on Artificial Neural
Networks (ICANN'96, Bochum, Germany)*, vol. 1112 of Lecture Notes in
Computer Science, Springer, pp. 809–814.

## See also

[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
to use it as a tuning criterion.

Other quality measures:
[`distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md),
[`quantisation_error.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md),
[`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md),
[`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md),
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md),
[`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)

## Examples

``` r
X <- scale(iris[1:4])
grid <- som_grid(8, 8, topology = "hexagonal")

# random initialisation (generally of medium quality)
map <- fit(som_model(grid, init = som_init_random()), X)
quantisation_error(map)
#> [1] 0.06187269
kaski_lagus_error(map)
#> [1] 0.8276255

# PCA initialisation (generally better)
map <- fit(som_model(grid), X)
quantisation_error(map)
#> [1] 0.07234037
kaski_lagus_error(map)
#> [1] 0.846079

# the same map on the Euclidean distances
kaski_lagus_error(fit(som_model(grid), dist(X)))
#> [1] 0.846079
```
