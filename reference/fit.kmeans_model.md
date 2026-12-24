# Fit a batch k-means clustering to data

The [`fit()`](https://generics.r-lib.org/reference/fit.html) method for
the specifications created by
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md):
clusters `data` with the batch k-means or, for a kernel matrix, with the
kernel k-means.

## Usage

``` r
# S3 method for class 'kmeans_model'
fit(
  object,
  data,
  formula = NULL,
  ...,
  weights = NULL,
  keep_data = TRUE,
  verbose = FALSE
)
```

## Arguments

- object:

  a k-means specification, created by
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md).

- data:

  the data to cluster: a numeric matrix or data frame of observations, a
  data frame with factors, or a kernel matrix (see
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)).

- formula:

  `NULL` (default) or a one-sided formula of the variables of `data`
  (see Details).

- ...:

  not used.

- weights:

  optional weights of the observations, which act as replication counts.

- keep_data:

  whether the data are kept in the result.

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

- `data`: the data, when `keep_data` is `TRUE`, scaled and coded as the
  prototypes (see
  [augment()](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md)
  for the data in their units);

- `weights`: the weights of the observations (`NULL` without weights);

- `scaling`: the centres and the scales of the variables of vector data,
  `NULL` without scaling (see
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md));

- `cache`: for the kernel k-means, intermediate results (`Kp`, the
  kernel products between the observations and the prototypes, and
  `pnorms`, the squared norms of the prototypes).

## Details

A warning of class `"yasomi_warning_not_stable"` is given when the
partition is not stable after `max_iter` iterations: the final partition
is then the assignment of the observations to the last prototypes.

The factors of a data frame, and its character and logical columns, are
coded by the indicators of their levels, or by integer codes, as by a
map: the `factors` and `ordered` arguments of
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)
choose the coding, described in the section "Factors" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).
A one-sided formula selects and transforms the variables, without
interactions, as for a map (see
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md));
the formula can also come first, `fit(model, ~ x + y, data)`. The
k-means does not accept missing values, nor contingency tables
(`"table"` objects), which
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
maps by KORRESP.

## See also

[predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.kmeans_numeric.md)
to assign new observations to the clusters, and
[tidy()](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md)
for the prototypes in the units of the data.

Other k-means:
[`format.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md),
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md),
[`kmeans_tidiers`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md),
[`predict.kmeans_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.kmeans_numeric.md)

## Examples

``` r
km <- fit(kmeans_model(3), scale(iris[1:4]))
km
#> 
#> ── Batch k-means clustering ──
#> 
#> • 3 clusters of 150 observations.
#> • Quantisation error: 0.927654, after 7 iterations.
table(km$cluster, iris$Species)
#>    
#>     setosa versicolor virginica
#>   1     50          0         0
#>   2      0         12        39
#>   3      0         38        11

# the species as a factor, coded by the indicators of its levels
km <- fit(kmeans_model(3, scaling = "unit_variance"), iris)
table(km$cluster, iris$Species)
#>    
#>     setosa versicolor virginica
#>   1      0         50         1
#>   2      0          0        49
#>   3     50          0         0
```
