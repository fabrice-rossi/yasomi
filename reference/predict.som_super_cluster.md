# Super-clusters of new observations

[`predict()`](https://rdrr.io/r/stats/predict.html) assigns new
observations to the units of the map of the super-clusters, then to
their super-clusters.

## Usage

``` r
# S3 method for class 'som_super_cluster'
predict(object, new_data, ...)
```

## Arguments

- object:

  an object of class `"som_super_cluster"`, with a cut (see
  [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)).

- new_data:

  the new observations, as for the
  [`predict()`](https://rdrr.io/r/stats/predict.html) method of the map
  (e.g.
  [`predict.som_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)).

- ...:

  further arguments of the
  [`predict()`](https://rdrr.io/r/stats/predict.html) method of the map.

## Value

The data frame returned by the
[`predict()`](https://rdrr.io/r/stats/predict.html) method of the map,
with a `.super_cluster` column (an integer) and, for a GTM,
`.probability`, the probability of this super-cluster.

## Details

An observation of a generative topographic mapping belongs to each
super-cluster with a probability, the sum of the responsibilities of its
units (see
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)):
its super-cluster is the most probable one, which is not always that of
its most probable unit, and `.probability` gives its probability. The
same rule gives the super-clusters of the training observations in
[`summary()`](https://rdrr.io/r/base/summary.html), in the displays and
in
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md).

## See also

Other clustering:
[`autoplot.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_super_cluster.md),
[`summary.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/summary.som_super_cluster.md),
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)

## Examples

``` r
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
predict(super_cluster(map, k = 3), X[c(1, 51, 101), ])
#>   .unit .distance .super_cluster
#> 1    18 0.1605135              1
#> 2     5 0.3624525              2
#> 3     7 0.3308327              3
```
