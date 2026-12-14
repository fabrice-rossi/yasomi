# Topographic function of a self-organising map

`topographic_function()` computes the topographic function of a fitted
self-organising map (Villmann et al., 1997), a profile of the topology
violations by their lengths. It compares two graphs on the units: the
prior structure, in which the distance between two units is their number
of steps (see
[`connectivity()`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md):
with `diagonals = TRUE`, a step can join diagonal units of a rectangular
grid), and the graph induced by the data, in which two units are
connected when they are the best and second best matching units of an
observation (the connectivity matrix of
[`connectivity()`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md)).

## Usage

``` r
topographic_function(
  object,
  new_data = NULL,
  weights = NULL,
  diagonals = FALSE,
  ...
)

# S3 method for class 'som_topographic_function'
autoplot(object, ...)

# S3 method for class 'som_topographic_function'
fortify(model, data, ...)
```

## Arguments

- object, model:

  for `topographic_function()`, a fitted map, an object of class
  `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)); for the
  methods, an object of class `"som_topographic_function"` returned by
  `topographic_function()`.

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

- data:

  not used (an argument of the generic).

## Value

`topographic_function()` returns an object of class
`c("som_topographic_function", "data.frame")`, with columns `k`, from
minus the largest number of connections between units of the graph of
the data to the largest number of steps between units of the prior
structure, and `value`, \\\Phi(k)\\.
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object and
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html) the
data frame.

## Details

For a positive `k`, \\\Phi(k)\\ is the mean number per unit of the units
connected to it in the data but more than `k` steps away in the prior
structure: the folds of the map, the prior structure being too small for
the data (\\\Phi(k) \> 0\\ for large `k` reveals long range violations).
For a negative `k`, \\\Phi(k)\\ is the mean number per unit of its
neighbours in the prior structure that are more than `|k|` connections
away in the graph of the data (or not connected to it): the prior
structure has too many dimensions for the data. \\\Phi(0) = \Phi(1) +
\Phi(-1)\\ summarises both. A perfectly organised map has \\\Phi(k) =
0\\ for all `k`.

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws \\\Phi(k)\\ as bars.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data drawn by
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).

## References

Villmann, T., Der, R., Herrmann, M. and Martinetz, T. M. (1997) Topology
preservation in self-organizing feature maps: exact definition and
measurement, *IEEE Transactions on Neural Networks*, 8(2), 256–266.

## See also

Other topology preservation measures:
[`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md),
[`connectivity()`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md),
[`topographic_product()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_product.md),
[`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)

## Examples

``` r
X <- scale(na.omit(countries[, 8:26]))
grid <- som_grid(8, 6, topology = "hexagonal")
tf <- topographic_function(fit(som_model(grid, min_radius = 1), X))
tf[abs(tf$k) <= 3, ]
#>     k      value
#> 18 -3 0.95833333
#> 19 -2 1.37500000
#> 20 -1 2.45833333
#> 21  0 2.75000000
#> 22  1 0.29166667
#> 23  2 0.08333333
#> 24  3 0.00000000

# long range violations in a folded map
folded <- topographic_function(fit(som_model(grid), X))
folded[folded$k > 0, ]
#>     k     value
#> 15  1 0.7916667
#> 16  2 0.3333333
#> 17  3 0.1250000
#> 18  4 0.0000000
#> 19  5 0.0000000
#> 20  6 0.0000000
#> 21  7 0.0000000
#> 22  8 0.0000000
#> 23  9 0.0000000
#> 24 10 0.0000000
ggplot2::autoplot(folded)
```
