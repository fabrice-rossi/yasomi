# Describe a batch k-means specification or clustering

Print methods for the specifications created by
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)
and the clusterings returned by
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md):
the number of clusters and, for a clustering, of observations, the
number of iterations and the final quantisation error.

## Usage

``` r
# S3 method for class 'kmeans_model'
format(x, ...)

# S3 method for class 'kmeans_model'
print(x, ...)

# S3 method for class 'kmeans_fit'
format(x, ...)

# S3 method for class 'kmeans_fit'
print(x, ...)
```

## Arguments

- x:

  a k-means specification (class `"kmeans_model"`) or clustering (class
  `"kmeans_fit"`).

- ...:

  not used.

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly and
[`format()`](https://rdrr.io/r/base/format.html) a character vector.

## See also

Other k-means:
[`fit.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md),
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)

## Examples

``` r
model <- kmeans_model(3)
model
#> 
#> ── Batch k-means specification ──
#> 
#> • 3 clusters, at most 75 iterations.
#> • Initialisation: random (observations).
fit(model, scale(iris[1:4]))
#> 
#> ── Batch k-means clustering ──
#> 
#> • 3 clusters of 150 observations.
#> • Quantisation error: 0.927654, after 3 iterations.
```
