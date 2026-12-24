# Assign new observations to the clusters of a k-means

[`predict()`](https://rdrr.io/r/stats/predict.html) assigns new
observations to the clusters of a k-means clustering: each observation
goes to the cluster of its closest prototype.

## Usage

``` r
# S3 method for class 'kmeans_numeric'
predict(object, new_data, ...)

# S3 method for class 'kmeans_relational'
predict(object, new_data, ...)

# S3 method for class 'kmeans_kernel'
predict(object, new_data, new_data_norms, ...)
```

## Arguments

- object:

  a k-means clustering, an object of class `"kmeans_fit"` (see
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)).

- new_data:

  the new observations (see Details).

- ...:

  not used.

- new_data_norms:

  the squared norms of the new observations in the feature space of the
  kernel (kernel k-means only, see Details).

## Value

A data frame with one row per new observation and columns `.cluster`,
the cluster of its closest prototype, and `.distance`, the distance
between the observation and this prototype, in the space of the scaled
and coded data.

## Details

The new observations are represented as the training data:

- the standard k-means takes a matrix or a data frame with the variables
  of the training data, selected by name when they can be, as for a map
  (see
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)).
  They are scaled, and their factors coded, as the training data: a
  level unknown to the clustering is coded as a missing value, with a
  warning of class `"yasomi_warning_novel_level"`, and the observation
  is assigned by its other variables. The k-means of a Nyström
  approximation or of principal coordinates takes the new data of the
  corresponding map;

- the relational k-means takes the dissimilarities between the training
  observations (in rows) and the new observations (in columns), a list
  of such matrices for several dissimilarities;

- the kernel k-means takes the values of the kernel between the training
  observations (in rows) and the new observations (in columns), and the
  squared norms of the new observations in the feature space of the
  kernel, in `new_data_norms`. Negative squared distances, which a
  kernel that is not positive semi-definite can give, are replaced by
  zero, with a warning.

## See also

Other k-means:
[`autoplot.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md),
[`fit.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md),
[`format.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md),
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md),
[`kmeans_tidiers`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md),
[`som_plotly.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.kmeans_fit.md),
[`summary.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/summary.kmeans_fit.md)

## Examples

``` r
X <- scale(iris[1:4])
train <- sample(nrow(X), 100)
km <- fit(kmeans_model(3), X[train, ])
head(predict(km, X[-train, ]))
#>   .cluster .distance
#> 1        2 0.7301822
#> 2        2 0.9823709
#> 3        2 0.3478777
#> 4        2 1.1308379
#> 5        2 0.1600202
#> 6        2 1.4978416

# a factor, coded as the training data
fkm <- fit(kmeans_model(3, scaling = "unit_variance"), iris[train, ])
head(predict(fkm, iris[-train, ]))
#>   .cluster .distance
#> 1        2 0.7322007
#> 2        2 0.9844739
#> 3        2 0.3462567
#> 4        2 1.1285533
#> 5        2 0.1593258
#> 6        2 1.5000306

# the kernel k-means, with the linear kernel
kkm <- fit(kmeans_model(3), as_kernel_matrix(tcrossprod(X[train, ])))
head(predict(kkm, tcrossprod(X[train, ], X[-train, ]),
  new_data_norms = rowSums(X[-train, ]^2)
))
#>   .cluster .distance
#> 1        1 0.7301822
#> 2        1 0.9823709
#> 3        1 0.3478777
#> 4        1 1.1308379
#> 5        1 0.1600202
#> 6        1 1.4978416

# the relational k-means
distances <- as.matrix(dist(X))
rkm <- fit(kmeans_model(3), as.dist(distances[train, train]))
head(predict(rkm, distances[train, -train]))
#>   .cluster .distance
#> 1        1 0.7301822
#> 2        1 0.9823709
#> 3        1 0.3478777
#> 4        1 1.1308379
#> 5        1 0.1600202
#> 6        1 1.4978416
```
