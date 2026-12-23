# Reduce vector data to their principal coordinates

`reduced_data()` reduces vector data, dense or sparse, to their leading
principal coordinates (the scores of a principal component analysis).
[`fit()`](https://generics.r-lib.org/reference/fit.html) fits a map of
vector data to these coordinates: its cost then grows with their number,
not with the number of variables. Sparse matrices of the Matrix package,
such as documents described by their terms, are mapped this way, without
ever being made dense. The map still shows its prototypes in the
original variables (see below).

## Usage

``` r
reduced_data(
  data,
  rank = 100,
  share = NULL,
  method = c("auto", "exact", "randomised")
)
```

## Arguments

- data:

  the data: a numeric matrix or data frame, or a matrix of the Matrix
  package, sparse (such as a `"dgCMatrix"`) or dense, with one row per
  observation and one column per variable. Missing values are not
  allowed.

- rank:

  the number of coordinates, 100 by default; at most the number of
  variables and the number of observations minus one.

- share:

  `NULL` (default), or the share of the variance to keep, between 0 and
  1: the smallest number of leading coordinates whose variances add up
  to it, at most `rank`.

- method:

  the computation of the principal axes: `"auto"` (default), `"exact"`
  or `"randomised"` (see Details).

## Value

An object of class `"reduced_data"`, a list with components

- `coordinates`: a matrix with one row per observation and one column
  per principal axis, named `axis_1`, `axis_2`, ...;

- `sdev`: the standard deviations of the coordinates;

- `rotation`: the principal axes, a matrix with one row per variable and
  one column per axis, whose columns are orthonormal;

- `centre`: the means of the variables;

- `variance`: the total variance of the data, the sum of the variances
  of the variables.

The variances have the denominator \\n - 1\\, as
[`stats::prcomp()`](https://rdrr.io/r/stats/prcomp.html).

## Details

The principal axes are the leading eigenvectors of the covariance matrix
of the data. `method` chooses how they are computed:

- `"exact"`: by [`eigen()`](https://rdrr.io/r/base/eigen.html), on the
  covariance matrix when there are no more variables than observations,
  otherwise on the matrix of the scalar products of the centred
  observations, whose eigenvectors give the axes (the dual form of the
  analysis). The matrix is dense: its size is the square of the smaller
  dimension of the data.

- `"randomised"`: by the randomised subspace iteration of Halko,
  Martinsson and Tropp (2011), as in
  [`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md):
  `rank` plus ten random directions, four power iterations, then a
  Rayleigh-Ritz step. The covariance matrix is never formed: each
  iteration multiplies the data twice by a matrix of `rank + 10`
  columns, and the data are centred implicitly, through their column
  means, so that a sparse matrix stays sparse. The cost grows linearly
  with the number of non-zero values. The axes are exact with at most
  `rank + 10` variables. The random directions are drawn from a fixed
  seed: the result does not depend on the random numbers of the session,
  and leaves them unchanged.

- `"auto"` (default): exact when the data have at most 2000 variables or
  at most 2000 observations, randomised otherwise.

`share` keeps the smallest number of leading axes whose variances add up
to at least this share of the total variance, at most `rank` of them: a
warning says when `rank` axes hold less.

The coordinates are the projections of the centred observations on the
axes. The distances between the coordinates are those between the
projections of the observations on the subspace of the axes: they are
smaller than the distances between the observations, by the variance
that the axes leave out. `sdev^2 / variance` gives the share of the
variance of each axis. Axes whose variance is below \\10^{-10}\\ times
the largest one are dropped, and each axis is oriented so that the
largest absolute coordinate along it is positive.

The data are not scaled: scale them beforehand when their variables have
different units. Documents described by their terms are usually weighted
(tf-idf) and their rows normalised to unit length, so that the distance
between two documents depends only on the cosine of their angle; both
keep the matrix sparse.

A map fitted to the result has class `"som_reduced"`, before those of a
map of vector data. It is fitted to the coordinates, but its prototypes
are shown in the original variables: a prototype \\p\\ is expressed in
the original variables by \\c + R p\\, with \\c\\ the `centre` and \\R\\
the `rotation` of the reduction. The component planes and the glyphs of
the prototypes of
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
and
[`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md),
their `variables`, the training variables of `planes`, the variables of
[`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
[`prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_images.md)
and [`tidy()`](https://generics.r-lib.org/reference/tidy.html) use these
original variables, as for a map fitted to the data themselves: give
`variables` when there are many of them. The observations are known by
their coordinates only, which the other displays,
[`augment()`](https://generics.r-lib.org/reference/augment.html) and the
descriptions of the units use.
[`predict()`](https://rdrr.io/r/stats/predict.html) and the quality
measures take new data in the original variables, dense or sparse, and
reduce them on the same axes. A generative topographic mapping is fitted
to principal coordinates in the same way (see the section "Principal
coordinates" of
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).

## References

Halko, N., Martinsson, P. G. and Tropp, J. A. (2011) Finding structure
with randomness: probabilistic algorithms for constructing approximate
matrix decompositions, *SIAM Review* 53(2), 217–288,
[doi:10.1137/090771806](https://doi.org/10.1137/090771806) .

## See also

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md),
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md),
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
[`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md),
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md),
[`update.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)

## Examples

``` r
X <- scale(iris[1:4])
reduction <- reduced_data(X, share = 0.95)
reduction
#> 
#> ── Principal coordinates of vector data ──
#> 
#> • 150 observations, 4 variables.
#> • 2 coordinates, holding 95.8% of the variance.
map <- fit(som_model(som_grid(5, 4)), reduction)
map
#> 
#> ── Self-organising map ──
#> 
#> • Principal coordinates of 4 variables: 2 coordinates, holding 95.8% of the
#> variance.
#> • Grid: rectangular grid of 5 x 4 units, diameter 6.403.
#> • Training: batch algorithm, continuous annealing with 27 radii from 4.269 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.

# new data are given in the original variables
predict(map, X[1:5, ])
#>   .unit  .distance
#> 1     6 0.14520629
#> 2    16 0.19502773
#> 3    16 0.28957088
#> 4    16 0.03652337
#> 5     6 0.18040516

# the prototypes in the original variables
prototypes <- sweep(
  map$prototypes %*% t(reduction$rotation), 2, reduction$centre, "+"
)
head(prototypes)
#>      Sepal.Length Sepal.Width Petal.Length Petal.Width
#> [1,]  -0.56541570   2.0889810   -1.2658530  -1.1626732
#> [2,]  -0.08239555   1.3469122   -0.5535126  -0.4884037
#> [3,]   0.61293997   0.2926816    0.4669796   0.4779565
#> [4,]   1.15194533   0.3665308    0.9426003   0.9544148
#> [5,]   2.03579059   1.4361820    1.3867183   1.4454672
#> [6,]  -0.91691862   1.1602316   -1.2642899  -1.2039526
head(tidy(map))
#>   unit grid_x grid_y size Sepal.Length Sepal.Width Petal.Length Petal.Width
#> 1    1      1      4   10  -0.56541570   2.0889810   -1.2658530  -1.1626732
#> 2    2      2      4    0  -0.08239555   1.3469122   -0.5535126  -0.4884037
#> 3    3      3      4    8   0.61293997   0.2926816    0.4669796   0.4779565
#> 4    4      4      4   12   1.15194533   0.3665308    0.9426003   0.9544148
#> 5    5      5      4    3   2.03579059   1.4361820    1.3867183   1.4454672
#> 6    6      1      3   14  -0.91691862   1.1602316   -1.2642899  -1.2039526

# a sparse matrix is never made dense
if (requireNamespace("Matrix", quietly = TRUE)) {
  set.seed(1)
  sparse <- Matrix::rsparsematrix(500, 2000, density = 0.01)
  reduced_data(sparse, rank = 20)
}
#> 
#> ── Principal coordinates of vector data ──
#> 
#> • 500 observations, 2000 variables.
#> • 20 coordinates, holding 10.2% of the variance.
```
