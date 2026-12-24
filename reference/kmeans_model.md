# Specify a batch k-means clustering

`kmeans_model()` specifies a k-means clustering, which
[`fit()`](https://generics.r-lib.org/reference/fit.html) then applies to
data. The batch k-means (Lloyd's algorithm) alternates the assignment of
the observations to their closest prototype and the replacement of each
prototype by the centre of mass of its cluster, until the partition is
stable.

## Usage

``` r
kmeans_model(
  k,
  init = NULL,
  n_init = 10,
  algorithm = som_batch(),
  scaling = c("none", "centre", "unit_variance"),
  factors = c("balanced", "raw", "standardised", "famd"),
  ordered = c("indicators", "integer")
)

# S3 method for class 'kmeans_model'
update(object, ...)
```

## Arguments

- k:

  the number of clusters.

- init:

  the initialisation of the prototypes: an object created by
  [`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  or
  [`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
  a matrix of initial prototypes, in the space of the scaled data, or a
  fitted k-means or map. By default (`NULL`), k-means++, with capped
  distances for robust updates (see the section "Initialisation").

- n_init:

  the number of random starts (10 by default), among which the best
  clustering is kept. Given prototypes are used once.

- algorithm:

  the algorithm, given by
  [`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md)
  (see the section "Algorithm").

- scaling:

  the scaling of vector data before the clustering: `"none"` (default),
  `"centre"` or `"unit_variance"` (see the section "Scaling" of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)).

- factors:

  the coding of the factors of the data: their indicators `"balanced"`
  (default), `"raw"`, `"standardised"` or `"famd"` (see the section
  "Factors" of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)).

- ordered:

  the coding of the ordered factors: the indicators of their levels
  (`"indicators"`, default) or their integer codes (`"integer"`).

- object:

  a k-means specification, created by `kmeans_model()`.

- ...:

  for [`update()`](https://rdrr.io/r/stats/update.html), the arguments
  of `kmeans_model()` to change, by name; `NULL` restores the default
  value of an argument.

## Value

An object of class `"kmeans_model"`, a list with components `k`, `init`
(the initialisation, chosen when it is not given), `n_init`,
`algorithm`, `scaling`, `factors`, `ordered` and `args`, the arguments
as they were given, for
[`update()`](https://rdrr.io/r/stats/update.html), which returns the
specification with some of them changed.

## Details

A k-means is a self-organising map without neighbourhood: each unit is a
cluster, and its prototype depends on its own observations only. The
specification follows that of a map
([`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)),
and [`fit()`](https://generics.r-lib.org/reference/fit.html) accepts the
same data: vectors, with missing values and factors, dissimilarities,
kernels, and their approximations (see
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)).

## Initialisation

The initial prototypes are drawn at random by default, with the seeding
of k-means++ (`som_init_random("kmeans++")`, see
[`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)):
observations spread over the data, each drawn with a probability
proportional to its squared distance to the closest one already drawn.
The result of a k-means depends on its initial prototypes.
[`fit()`](https://generics.r-lib.org/reference/fit.html) therefore draws
them `n_init` times and keeps the clustering of lowest quantisation
error, the first one when several starts reach it. Set the seed of the
random number generator of R with
[`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce a
clustering.

With robust updates, the default is
`som_init_random("kmeans++", cap = 0.2)`. The outliers are far from the
other observations, so that k-means++ starts from them, and the robust
updates cannot move a prototype away from an outlier that is alone in
its cluster. The cap makes the farthest fifth of the observations no
more likely than the others (see
[`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)):
raise it for data with more than 20% of outliers.

The initial prototypes can also be given, as a matrix (one row per
cluster), with
[`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
or as a k-means or a map fitted to the same type of data: there is then
a single start. The other random methods of
[`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
are available. The PCA and layout initialisations, which need a prior
structure, are not.

## Algorithm

`algorithm` is the algorithm of a map,
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
whose options apply to the k-means:

- `max_iter`: the maximum number of iterations, 75 by default;

- `robust`: the robust updates of
  [`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md),
  which limit the influence of the outliers on the prototypes. The
  iterations go on until the robust weights are stable too: the sum of
  their changes must be at most a ten-thousandth of their sum. The
  quantisation error, which the outliers dominate, does not choose the
  best start: it is replaced by a robust error (see below);

- `adaptive`: the adaptive weights of the variables, of groups of
  variables or of several dissimilarities
  ([`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)).
  The k-means minimises the quantisation error weighted by them, their
  product being 1. The sparse weights (`som_adaptive(sparse = TRUE)`)
  leave out the variables that the clusters do not separate more than
  chance (see the section "Sparse weights").

`annealing` and `cut` concern the neighbourhood of a map: the first is
not used, and the second cannot be changed. The online algorithm
([`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md))
and the median one
([`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md))
are not available for a k-means.

The robust error of a start is \\s^2 \sum_i w_i \rho(d_i / s) / \sum_i
w_i\\, where \\d_i\\ is the distance between the observation \\i\\ and
its prototype, \\w_i\\ its weight, and \\s\\ the weighted median of the
distances (Yohai and Zamar, 1988). The loss \\\rho\\ is that of the
robust weights: \\\rho(u) = u^2\\ for the small values of \\u\\, then
with \\c\\ the tuning constant, \\2 c u - c^2\\ beyond \\c\\ for
`"huber"`, and \\c^2 (1 - (1 - (u / c)^2)^3) / 3\\, constant beyond
\\c\\, for `"bisquare"`. Without outliers, the robust error is thus
close to the quantisation error. For `"absolute"` and `"median"`, it is
the square of the mean distance.

## Sparse weights

With `som_batch(adaptive = som_adaptive(sparse = TRUE))`, each start
selects its variables, or its dissimilarities, as a map does (see
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)),
and the start of lowest error is kept. The sparse weights also re-weight
the variables they keep, which changes the clusters. With
`refit = TRUE`, the default, the selection is therefore followed by a
k-means of the variables kept, with equal weights on the standardised
variables. It is fitted as any k-means, from `n_init` new starts, or
from the sparse prototypes when the initial prototypes are given;
`refit_radius` is not used. The `starts` of the result are then those of
the refit, and its `sparse` component describes the selection, with its
own `starts`.

A k-means starts at random, and each start may select other variables.
The starts are compared by their error at the end of the selection, and
the best of several starts keeps fewer noise variables: with as many
noise variables as real ones added to four data sets, 0.8 on average for
a single start, 0.4 for the best of five and 0.3 for the best of ten.
The clusters improved up to five starts.
[`fit()`](https://generics.r-lib.org/reference/fit.html) therefore warns
when the sparse weights have fewer than five random starts (class
`"yasomi_warning_random_sparse"`). More than ten starts did not improve
the clusters: the error is lower when fewer variables are kept, so that
more starts also leave out more often the variables that the clusters
separate least. The sparse weights of a map
([`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
with the same algorithm) need no random start, and kept as many noise
variables as the best of ten starts.

## Scaling and factors

Vector data are scaled and their factors coded as by a map: `scaling`,
`factors` and `ordered` are those of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
(see its sections "Scaling" and "Factors"), and
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)
takes a formula. The prototype of a factor coded by indicators holds the
(weighted, coded) frequencies of its levels in the cluster, which
[tidy()](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md)
gives as proportions.

## References

Arthur, D. and Vassilvitskii, S. (2007) k-means++: the advantages of
careful seeding, in: *Proceedings of the 18th Annual ACM-SIAM Symposium
on Discrete Algorithms (SODA 2007)*, pp. 1027–1035.

Yohai, V. J. and Zamar, R. H. (1988) High breakdown-point estimates of
regression by means of the minimization of an efficient scale, *Journal
of the American Statistical Association*, 83, 406–413.

## See also

[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
for self-organising maps, which provide both a clustering and a
visualisation; [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html)
for the implementations of the stats package.

Other k-means:
[`autoplot.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md),
[`fit.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md),
[`format.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md),
[`kmeans_tidiers`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md),
[`predict.kmeans_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.kmeans_numeric.md),
[`som_plotly.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.kmeans_fit.md),
[`summary.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/summary.kmeans_fit.md)

## Examples

``` r
# inspired by the examples of kmeans() in the stats package
X <- cbind(rnorm(200, mean = 2, sd = 0.35), rnorm(200, mean = -1, sd = 0.35))
Y <- cbind(
  runif(200, min = -1.5, max = -0.75), runif(200, min = 0, max = 0.5)
)
Z <- cbind(rnorm(200, sd = 0.15), rnorm(200, sd = 0.5))
M <- matrix(c(sin(pi / 4), cos(pi / 4), -cos(pi / 4), sin(pi / 4)), ncol = 2)
U <- scale(rbind(X, Y, Z %*% M + c(rep(0.25, 200), rep(-0.5, 200))))

model <- kmeans_model(3)
model
#> 
#> ── Batch k-means specification ──
#> 
#> • 3 clusters, at most 75 iterations.
#> • Initialisation: random (kmeans++), best of 10 starts.
update(model, k = 4)
#> 
#> ── Batch k-means specification ──
#> 
#> • 4 clusters, at most 75 iterations.
#> • Initialisation: random (kmeans++), best of 10 starts.
km <- fit(model, U)
km
#> 
#> ── Batch k-means clustering ──
#> 
#> • 3 clusters of 600 observations.
#> • Quantisation error: 0.335109, after 4 iterations (best of 10 starts).
plot(U, col = km$cluster, cex = 0.5)
points(km$prototypes, col = 1:3, pch = 20, cex = 2)


# robust updates, and adaptive weights of the variables
kmeans_model(3, algorithm = som_batch(robust = TRUE))
#> 
#> ── Batch k-means specification ──
#> 
#> • 3 clusters, at most 75 iterations.
#> • Initialisation: random (kmeans++, capped at 20%), best of 10 starts.
#> • Robust updates: Huber's robust weights (tuning 2).
adaptive <- fit(kmeans_model(3, algorithm = som_batch(adaptive = TRUE)), U)
adaptive$variable_weights
#> [1] 2.2236829 0.4497044

# numerical variables and a factor, scaled and coded as by a map
fkm <- fit(
  kmeans_model(3, scaling = "unit_variance"),
  ~ log(Sepal.Length) + Petal.Width + Species,
  data = iris
)
fkm
#> 
#> ── Batch k-means clustering ──
#> 
#> • 3 clusters of 150 observations.
#> • Quantisation error: 0.43131, after 4 iterations (best of 10 starts).
#> • Scaling: centred variables of unit variance.
#> • Formula: `~log(Sepal.Length) + Petal.Width + Species`.
#> • Factors coded by balanced indicators: Species.
tidy(fkm)
#>   cluster size log(Sepal.Length) Petal.Width Species_setosa Species_versicolor
#> 1       1   50          1.777319       1.326              0                  1
#> 2       2   50          1.608205       0.246              1                  0
#> 3       3   50          1.880654       2.026              0                  0
#>   Species_virginica
#> 1                 0
#> 2                 0
#> 3                 1
```
