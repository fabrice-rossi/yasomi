# Fit a batch k-means clustering to data

The [`fit()`](https://generics.r-lib.org/reference/fit.html) method for
the specifications created by
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md):
clusters `data` with the batch k-means or, for a kernel matrix, with the
kernel k-means.

## Usage

``` r
# S3 method for class 'kmeans_model'
fit(object, data, ..., weights = NULL, keep_data = TRUE, verbose = FALSE)
```

## Arguments

- object:

  a k-means specification, created by
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md).

- data:

  the data to cluster: a numeric matrix or data frame of observations,
  or a kernel matrix (see
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)).

- ...:

  not used.

- weights:

  optional weights of the observations, which act as replication counts.

- keep_data:

  whether the data (and their weights) are kept in the result.

- verbose:

  whether to report the quantisation error of each iteration at the end
  of the clustering, in a message of class `"yasomi_message_training"`.

## Value

An object of class `"kmeans_fit"` and `"kmeans_numeric"` or
`"kmeans_kernel"`: a list with components

- `model`: the specification;

- `prototypes`: the prototypes, one per row (coefficients over the
  observations for the kernel k-means);

- `cluster`: the cluster of each observation, an integer vector;

- `trace`: the training trace, a data frame with one row per assignment
  of the observations, whose `error` column holds the quantisation error
  (see
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md));

- `data`, `weights`: the data and the weights (`NULL` without weights),
  when `keep_data` is `TRUE`;

- `cache`: for the kernel k-means, intermediate results (`Kp`, the
  kernel products between the observations and the prototypes, and
  `pnorms`, the squared norms of the prototypes).

## Details

A warning of class `"yasomi_warning_not_stable"` is given when the
partition is not stable after `max_iter` iterations: the final partition
is then the assignment of the observations to the last prototypes.

## See also

Other k-means:
[`format.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md),
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)

## Examples

``` r
km <- fit(kmeans_model(3), scale(iris[1:4]))
km
#> 
#> ── Batch k-means clustering ──
#> 
#> • 3 clusters of 150 observations.
#> • Quantisation error: 0.927328, after 7 iterations.
table(km$cluster, iris$Species)
#>    
#>     setosa versicolor virginica
#>   1     50          0         0
#>   2      0         39        17
#>   3      0         11        33
```
