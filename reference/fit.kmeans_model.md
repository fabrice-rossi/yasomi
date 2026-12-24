# Fit a k-means clustering to data

The [`fit()`](https://generics.r-lib.org/reference/fit.html) method for
the specifications created by
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md).
The type of the data selects the variant of the k-means, as for a map:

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
  keep_history = FALSE,
  verbose = FALSE
)
```

## Arguments

- object:

  a k-means specification, created by
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md).

- data:

  the data to cluster: a numeric matrix or data frame of observations, a
  data frame with factors, dissimilarities, a kernel matrix, or an
  approximation of them (see Details).

- formula:

  `NULL` (default) or a one-sided formula of the variables of `data`
  (see Details).

- ...:

  not used.

- weights:

  optional weights of the observations, which act as replication counts.

- keep_data:

  whether the data are kept in the result.

- keep_history:

  whether the prototypes used by each assignment of the observations are
  kept in the result.

- verbose:

  whether to report the quantisation error of each iteration at the end
  of the clustering, in a message of class `"yasomi_message_training"`.

## Value

An object of class `"kmeans_fit"`, and of a class specific to the data:
`"kmeans_numeric"`, `"kmeans_relational"` or `"kmeans_kernel"` (and
`"kmeans_nystrom"` or `"kmeans_reduced"` before `"kmeans_numeric"` for
the approximations). It is a list with components

- `model`: the specification;

- `prototypes`: the prototypes, one per row (coefficients over the
  observations for dissimilarities and kernels);

- `cluster`: the cluster of each observation, an integer vector;

- `trace`: the training trace of the start that is kept, a data frame
  with one row per assignment of the observations and columns
  `iteration` (`NA` for the final assignment when the maximum number of
  iterations is reached), `error` (the quantisation error, see
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md))
  and `stable` (whether the assignment left the partition, and the
  robust weights, unchanged);

- `starts`: a data frame with one row per start and columns `error`, its
  final quantisation error, `loss`, which chooses the best start (the
  same error; with robust updates, the robust error described in
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md);
  with sparse weights, the error at the end of the selection of the
  variables), `iterations`, `stable`, and `best`, `TRUE` for the start
  that is kept;

- `data`: the data, when `keep_data` is `TRUE`, scaled and coded as the
  prototypes (see
  [augment()](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md)
  for the data in their units);

- `weights`: the weights of the observations (`NULL` without weights);

- `scaling`: the centres and the scales of the variables of vector data,
  `NULL` without scaling (see
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md));

- `history`: when `keep_history` is `TRUE`, the prototypes used by each
  assignment, an array with one slice per row of `trace`;

- `cache`: for dissimilarities and kernels, intermediate results of the
  computations of distances to the prototypes;

- `robust_weights`: with the robust weights of
  [`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md),
  those of the observations, small for the outliers;

- `variable_weights`, `dissimilarity_weights` and `weight_history`: with
  adaptive weights, the weights of the variables, or of several
  dissimilarities, and their successive values (see the value of
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md));

- `sparse`: with sparse weights, the selection of the variables by the
  start that is kept, as for a map (see the value of
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)):
  the `weights` at its end, the `views` kept, the `margin` and its
  `trace`, and with a refit `starts`, the starts of the selection.

## Details

- a numeric matrix or a data frame (vector data): the standard k-means,
  whose prototypes are vectors;

- a `"dist"` object (dissimilarities between the observations): the
  *relational* k-means (Hathaway, Davenport and Bezdek, 1989), whose
  prototypes are linear combinations of the observations;

- a list of `"dist"` objects: the relational k-means of their
  combination, whose weights can be adapted by
  [`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)
  (see the section "Several dissimilarities" of
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md));

- a kernel matrix (a `"kernel_matrix"` object, see
  [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)):
  the *kernel* k-means, which (implicitly) clusters the data in the
  feature space of the kernel;

- a Nyström approximation of dissimilarities or of a kernel
  ([`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md)),
  or the principal coordinates of vector data
  ([`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)):
  the k-means of their coordinates.

For dissimilarities and kernels, the prototypes are given by their
coefficients over the observations, one row per cluster and one column
per observation: the weights of the observations in the centre of mass
of the cluster.

The factors of a data frame, and its character and logical columns, are
coded by the indicators of their levels, or by integer codes, as by a
map: the `factors` and `ordered` arguments of
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)
choose the coding, described in the section "Factors" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).
A one-sided formula selects and transforms the variables, without
interactions, as for a map (see
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md));
the formula can also come first, `fit(model, ~ x + y, data)`.

Vector data may contain missing values, as long as each observation and
each variable has an observed value: the distances and the centres of
mass are computed on the observed values, as by a map.

The k-means accepts neither contingency tables (`"table"` objects) nor
surveys
([`disjunctive_table()`](https://fabrice-rossi.github.io/yasomi/reference/disjunctive_table.md)),
which
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
maps by KORRESP and KDISJ.

A cluster that loses all its observations keeps its prototype. A warning
of class `"yasomi_warning_not_stable"` is given when the partition is
not stable after the maximum number of iterations: the final partition
is then the assignment of the observations to the last prototypes. With
several starts, only the one that is kept can give this warning.

## References

Hathaway, R. J., Davenport, J. W. and Bezdek, J. C. (1989) Relational
duals of the c-means clustering algorithms, *Pattern Recognition*,
22(2), 205–212.

## See also

[predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.kmeans_numeric.md)
to assign new observations to the clusters, and
[tidy()](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md)
for the prototypes in the units of the data.

Other k-means:
[`autoplot.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md),
[`format.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md),
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md),
[`kmeans_tidiers`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md),
[`predict.kmeans_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.kmeans_numeric.md),
[`som_plotly.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.kmeans_fit.md),
[`summary.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/summary.kmeans_fit.md)

## Examples

``` r
X <- scale(iris[1:4])
km <- fit(kmeans_model(3), X)
km
#> 
#> ── Batch k-means clustering ──
#> 
#> • 3 clusters of 150 observations.
#> • Quantisation error: 0.925922, after 6 iterations (best of 10 starts).
table(km$cluster, iris$Species)
#>    
#>     setosa versicolor virginica
#>   1      0         11        36
#>   2     50          0         0
#>   3      0         39        14
# the ten starts
km$starts
#>        error      loss iterations stable  best
#> 1  0.9276543 0.9276543          7   TRUE FALSE
#> 2  0.9276543 0.9276543          5   TRUE FALSE
#> 3  0.9259551 0.9259551          4   TRUE FALSE
#> 4  0.9273280 0.9273280          8   TRUE FALSE
#> 5  0.9330813 0.9330813          5   TRUE FALSE
#> 6  0.9273280 0.9273280          6   TRUE FALSE
#> 7  0.9330813 0.9330813          7   TRUE FALSE
#> 8  0.9259224 0.9259224          6   TRUE  TRUE
#> 9  0.9273280 0.9273280          7   TRUE FALSE
#> 10 0.9273280 0.9273280         10   TRUE FALSE

# the species as a factor, coded by the indicators of its levels
fkm <- fit(kmeans_model(3, scaling = "unit_variance"), iris)
table(fkm$cluster, iris$Species)
#>    
#>     setosa versicolor virginica
#>   1      0         50         1
#>   2     50          0         0
#>   3      0          0        49

# dissimilarities, and a kernel
rkm <- fit(kmeans_model(3), dist(X, method = "manhattan"))
#> Warning: Negative squared dissimilarities replaced by zero during the training
#> ℹ The smallest value is -0.0969: the dissimilarities may not be Euclidean.
kkm <- fit(kmeans_model(3), as_kernel_matrix(tcrossprod(X)))
# the prototypes in the original space
kkm$prototypes %*% X
#>      Sepal.Length Sepal.Width Petal.Length Petal.Width
#> [1,]  -0.05005221 -0.88042696    0.3465767   0.2805873
#> [2,]  -1.01119138  0.85041372   -1.3006301  -1.2507035
#> [3,]   1.13217737  0.08812645    0.9928284   1.0141287
```
