# Tidy summaries of a k-means clustering

These methods of the generics of the broom package describe a k-means
clustering with data frames:

## Usage

``` r
# S3 method for class 'kmeans_fit'
augment(x, data = NULL, ...)

# S3 method for class 'kmeans_fit'
tidy(x, ...)

# S3 method for class 'kmeans_fit'
glance(x, ...)
```

## Arguments

- x:

  a k-means clustering, an object of class `"kmeans_fit"` (see
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)).

- data:

  the training observations, a data frame or a matrix with one row per
  observation, by default those kept in a standard k-means.

- ...:

  not used.

## Value

A data frame:

- [`augment()`](https://generics.r-lib.org/reference/augment.html):
  `data` with the columns `.cluster`, the cluster of each observation,
  and `.distance`, the distance between the observation and the
  prototype of its cluster, computed on the scaled and coded data;

- [`tidy()`](https://generics.r-lib.org/reference/tidy.html): one row
  per cluster, with columns `cluster`, `size` (its number of
  observations) and, for the standard k-means, one column per variable,
  or per level of a factor, with its prototype (the names are made
  unique if they clash with the other names);

- [`glance()`](https://generics.r-lib.org/reference/glance.html): one
  row with columns `clusters` (the number of clusters), `observations`
  (the number of training observations), `quantisation_error` (see
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)),
  `iterations` and `stable` (whether the partition is stable), for the
  start that is kept.

## Details

- [`augment()`](https://generics.r-lib.org/reference/augment.html) adds
  to the training observations their cluster and their distance to its
  prototype;

- [`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives one
  row per cluster, with its size and, for the standard k-means, its
  prototype;

- [`glance()`](https://generics.r-lib.org/reference/glance.html) gives
  one row of measures.

The observations and the prototypes are given in the units of the data
given to
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md),
as for a map (see
[tidy()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)):
the scaling is undone,
[`augment()`](https://generics.r-lib.org/reference/augment.html) gives
back the factors, and
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives the
prototype of a factor coded by indicators as one column per level, named
`<variable>_<level>`, the proportion of the level in the cluster. An
ordered factor coded by integers has its mean code. The k-means of
principal coordinates
([`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md))
has its prototypes in the original variables, but
[`augment()`](https://generics.r-lib.org/reference/augment.html) gives
the coordinates.
[`augment()`](https://generics.r-lib.org/reference/augment.html) needs
the data kept in the clustering (`keep_data = TRUE`, the default) for
the distances, except for the relational k-means; for the relational and
kernel k-means, `data` gives the observations in any tabular form.

## See also

Other k-means:
[`autoplot.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md),
[`fit.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md),
[`format.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md),
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md),
[`predict.kmeans_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.kmeans_numeric.md),
[`som_plotly.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.kmeans_fit.md),
[`summary.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/summary.kmeans_fit.md)

## Examples

``` r
km <- fit(
  kmeans_model(3, scaling = "unit_variance"),
  ~ Sepal.Length + Petal.Width + Species,
  data = iris
)
head(augment(km))
#>   Sepal.Length Petal.Width Species .cluster  .distance
#> 1          5.1         0.2  setosa        2 0.12856197
#> 2          4.9         0.2  setosa        2 0.14152133
#> 3          4.7         0.2  setosa        2 0.37443103
#> 4          4.6         0.2  setosa        2 0.49399906
#> 5          5.0         0.2  setosa        2 0.06078206
#> 6          5.4         0.4  setosa        2 0.51692507
tidy(km)
#>   cluster size Sepal.Length Petal.Width Species_setosa Species_versicolor
#> 1       1   50        6.588       2.026              0                  0
#> 2       2   50        5.006       0.246              1                  0
#> 3       3   50        5.936       1.326              0                  1
#>   Species_virginica
#> 1                 1
#> 2                 0
#> 3                 0
glance(km)
#>   clusters observations quantisation_error iterations stable
#> 1        3          150          0.4493953          2   TRUE
```
