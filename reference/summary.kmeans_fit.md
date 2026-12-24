# Summarise a k-means clustering

[`summary()`](https://rdrr.io/r/base/summary.html) measures how well the
clusters of a k-means separate the observations: the dispersion of each
cluster, the proportion of the variance that the clusters explain and,
for vector data, an analysis of variance of each variable.

## Usage

``` r
# S3 method for class 'kmeans_fit'
summary(object, ...)

# S3 method for class 'summary_kmeans_fit'
format(x, ...)

# S3 method for class 'summary_kmeans_fit'
print(x, ...)
```

## Arguments

- object:

  a k-means clustering, an object of class `"kmeans_fit"` (see
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)),
  fitted with `keep_data = TRUE`.

- ...:

  not used.

- x:

  an object of class `"summary_kmeans_fit"`.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `"summary_kmeans_fit"`, a list with components

- `clusters`: a data frame with one row per cluster, its number
  (`cluster`), its number of `observations` of positive weight, its
  `weight` (the total weight of its observations) and its `dispersion`,
  the weighted mean of the squared distances between its observations
  and its prototype (`NA` for an empty cluster);

- `quantisation_error`: the quantisation error (see
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md));

- `r_squared`: the proportion of variance explained by the clusters;

- `pseudo_f`: the pseudo-\\F\\ statistic (`NA` for a single cluster);

- `anova`: for vector data, a data frame with one row per variable, its
  `f` statistic, `p_value` and `r_squared`; `NULL` otherwise;

- `iterations`, `stable` and `starts`: the number of iterations of the
  start that is kept, whether its partition is stable, and the number of
  starts.

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly and
[`format()`](https://rdrr.io/r/base/format.html) a character vector.

## Details

The sums of squares are those of the super-clusters of a map (see
[summary()](https://fabrice-rossi.github.io/yasomi/reference/summary.som_super_cluster.md)),
computed in the space of the scaled and coded data: the proportion of
variance explained is one minus the ratio of the sum of squares within
the clusters to the total one, and the pseudo-\\F\\ statistic of
Caliński and Harabasz (1974) compares clusterings with different numbers
of clusters (the larger, the better). As for the super-clusters, these
statistics are descriptive: the clusters are built from the data, so
that the p-values of the analyses of variance are too small. The weights
of the observations are those used to fit the k-means.

## References

Caliński, T. and Harabasz, J. (1974) A dendrite method for cluster
analysis, *Communications in Statistics*, 3(1), 1–27.

## See also

Other k-means:
[`autoplot.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md),
[`fit.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md),
[`format.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md),
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md),
[`kmeans_tidiers`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md),
[`predict.kmeans_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.kmeans_numeric.md),
[`som_plotly.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.kmeans_fit.md)

## Examples

``` r
km <- fit(kmeans_model(3, scaling = "unit_variance"), iris[1:4])
summary(km)
#> 
#> ── Batch k-means clustering ──
#> 
#> • 3 clusters, with 47, 53, and 50 observations.
#> • Quantisation error: 0.925922, after 3 iterations (stable), best of 10 starts.
#> • Explained variance: 76.7%.
#> • Pseudo-F: 241.9.
#> 
#> Analysis of variance of the variables:
#>                  F p.value    R2
#> Sepal.Length 218.6  <2e-16 0.748
#> Sepal.Width   79.9  <2e-16 0.521
#> Petal.Length 860.6  <2e-16 0.921
#> Petal.Width  525.7  <2e-16 0.877
```
