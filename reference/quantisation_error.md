# Quantisation error of a self-organising map

`quantisation_error()` computes the quantisation error of a fitted
self-organising map on a data set: the mean of the squared distances
between each observation and the prototype of its best matching unit.
The distances are Euclidean distances for vector data, are given by the
relational formula for dissimilarities and are computed in the feature
space for kernels, so that the three definitions agree when the
dissimilarities are Euclidean distances and the kernel is the linear
one.

## Usage

``` r
# S3 method for class 'kmeans_fit'
quantisation_error(object, new_data = NULL, ...)

quantisation_error(object, new_data = NULL, ...)
```

## Arguments

- object:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)), or a
  k-means clustering, an object of class `"kmeans_fit"` (see
  [`fit.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)).

- new_data:

  optional new observations, represented as for
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md).

- ...:

  additional arguments passed to
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)
  with `new_data`: `new_data_norms` for a kernel map.

## Value

The quantisation error (a single number) of the map on the data used to
fit it if `new_data` is `NULL`, on `new_data` otherwise.

## Details

Without `new_data`, the result is the quantisation error at the end of
the training, weighted by the weights of the observations: the last
error of the `trace` component of a fitted map, or of the `errors`
component of a k-means clustering (which does not handle new data). With
`new_data`, the best matching units are given by
[predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md),
whose documentation describes the representation of new data for each
type of map.

## See also

[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
to use it as a tuning criterion.

Other quality measures:
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)

## Examples

``` r
X <- scale(iris[1:4])
train <- sample(nrow(X), 100)
model <- som_model(som_grid(6, 6, topology = "hexagonal"))
map <- fit(model, X[train, ])
quantisation_error(map)
#> [1] 0.09827174
quantisation_error(map, X[-train, ])
#> [1] 0.2163614

# a larger grid gives in general a lower quantisation error
map <- fit(update(model, grid = som_grid(12, 12, topology = "hexagonal")), X)
quantisation_error(map)
#> [1] 0.02002015

# the relational SOM, on new data
rmap <- fit(model, dist(X[train, ]))
quantisation_error(rmap, as.matrix(dist(X))[train, -train])
#> [1] 0.2209468
```
