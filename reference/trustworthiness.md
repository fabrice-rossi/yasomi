# Trustworthiness and continuity of a self-organising map or a projection

`trustworthiness()` measures how a fitted self-organising map preserves
the neighbourhoods of the observations, seen as a projection of the data
onto the prior structure (Venna and Kaski, 2001): each observation is
placed at its unit. It measures any other projection of the observations
the same way, from their coordinates.

## Usage

``` r
trustworthiness(object, ...)

# S3 method for class 'som_fit'
trustworthiness(
  object,
  k = NULL,
  level = c("observations", "prototypes"),
  new_data = NULL,
  ...
)

# Default S3 method
trustworthiness(object, data, k = NULL, ...)
```

## Arguments

- object:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)), which must
  have kept its training data (`keep_data = TRUE`, the default) with
  `level = "observations"`; or a projection of the observations of
  `data`, in the same order: their coordinates, a numeric matrix or data
  frame with one row per observation (or a numeric vector), or a
  `"dist"` object of their distances in the projection.

- ...:

  for a fitted map, `new_data_norms` for a kernel map with `new_data`
  (see
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)),
  nothing otherwise; nothing for a projection.

- k:

  the sizes of the neighbourhoods, whole numbers between 1 and half the
  number of candidate neighbours of a point (by default, the sizes up to
  20 or the largest possible size).

- level:

  for a fitted map, the points whose neighbourhoods are compared,
  `"observations"` (default), the training observations placed at their
  units, or `"prototypes"`, the prototypes placed at their units.

- new_data:

  for a fitted map, optional new observations, represented as for
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md),
  whose neighbourhoods among the training observations are compared,
  with `level = "observations"`.

- data:

  for a projection, the observations: a numeric matrix or data frame, a
  `"dist"` object of their dissimilarities or a kernel matrix (see
  [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)),
  without missing values.

## Value

A data frame of class `c("som_trustworthiness", "data.frame")`, with
columns `k`, `trustworthiness` and `continuity`.
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
([`autoplot.som_trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_trustworthiness.md))
displays them. Its attribute `level` is the level, `"new observations"`
with `new_data`, `"observations"` for a projection.

## Details

- The trustworthiness of the map, for neighbourhoods of `k`
  observations, is high when the observations close to an observation on
  the map are also close to it in the data space: a low trustworthiness
  reveals points brought together by the map although they are far apart
  in the data.

- The continuity is high when the observations close to an observation
  in the data space are also close to it on the map: a low continuity
  reveals neighbourhoods of the data torn apart by the map.

Both are between 0 and 1 (more precisely, about 0.5 for a random
projection, 1 for a perfect one). For each observation `i`, the
trustworthiness penalises the observations among the `k` closest to `i`
on the map that are not among its `k` closest in the data space, by
their rank in the data space minus `k`; the continuity conversely, with
their ranks on the map.

The distances on the map are the distances between the units in the
prior structure; the distances in the data space are the Euclidean
distances for vector data, the dissimilarities for a relational map and
the distances in the feature space for a kernel map. As the observations
of a unit are at the same place on the map, the distances on the map
have ties: the neighbourhoods on the map are then completed with tied
observations taken at random, and the measures are the expected values
over these random choices (computed exactly). The ties of the distances
in the data space are broken by the order of the observations. The
weights of the observations are not used.

With `level = "prototypes"`, the points are the units instead of the
observations: the prototypes, ranked by the distances between them
([`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)),
against the units, ranked by their distances in the prior structure. The
measures then assess the organisation of the prototypes alone, whatever
the quantisation of the data, and need no data. All the units count,
those without observations included. With the observations, the
neighbours of an observation in its own unit tie on the map: the
smallest neighbourhoods mostly measure whether the neighbours of an
observation in the data share its unit, that is the quantisation of the
data.

With `new_data`, the points are new observations, placed at their best
matching units (see
[predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)),
and their neighbours are the training observations, as for
[`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md):
the measures assess the placement of new data among the training data.
The penalties are normalised by their largest values with \\N\\
candidate neighbours instead of \\N - 1\\.

Any projection of the observations is measured as a map, from the
coordinates of the observations or their distances in the projection,
against the observations of `data`, as for
[`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md).
It can be a principal component analysis, t-SNE, UMAP, another map...
The ties of the distances in the projection, rare, are handled as those
of a map, and a projection has no level and no new data.

## References

Venna, J. and Kaski, S. (2001) Neighborhood preservation in nonlinear
projection methods: an experimental study, in: G. Dorffner, H. Bischof
and K. Hornik (eds.), *Artificial Neural Networks — ICANN 2001*, vol.
2130 of Lecture Notes in Computer Science, Springer, pp. 485–491.

## See also

Other topology preservation measures:
[`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md),
[`connectivity()`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md),
[`topographic_function()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_function.md),
[`topographic_product()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_product.md)

## Examples

``` r
X <- scale(na.omit(countries[, 8:26]))
grid <- som_grid(8, 6, topology = "hexagonal")
map <- fit(som_model(grid, min_radius = 1), X)
trustworthiness(map, k = c(1, 5, 10, 20))
#>    k trustworthiness continuity
#> 1  1       0.9072128  0.9236405
#> 2  5       0.9067993  0.9233302
#> 3 10       0.9090685  0.9234290
#> 4 20       0.9119883  0.9147423

# a map trained with a final radius of 0 is folded: less trustworthy
trustworthiness(fit(som_model(grid), X), k = c(1, 5, 10, 20))
#>    k trustworthiness continuity
#> 1  1       0.9259586  0.9255504
#> 2  5       0.9146574  0.9225740
#> 3 10       0.9122704  0.9227072
#> 4 20       0.9118707  0.9152356

# the organisation of the prototypes alone
trustworthiness(map, k = c(1, 5, 10, 20), level = "prototypes")
#>    k trustworthiness continuity
#> 1  1       0.9455012  0.9578804
#> 2  5       0.9791146  0.9823524
#> 3 10       0.9556934  0.9607179
#> 4 20       0.9173413  0.9304921

# the first two principal components
trustworthiness(prcomp(X)$x[, 1:2], X, k = c(1, 5, 10, 20))
#>    k trustworthiness continuity
#> 1  1       0.8934648  0.9479130
#> 2  5       0.9086960  0.9508667
#> 3 10       0.9204810  0.9570875
#> 4 20       0.9424182  0.9652619
```
