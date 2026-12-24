# Specify a batch k-means clustering

`kmeans_model()` specifies a batch k-means clustering, which
[`fit()`](https://generics.r-lib.org/reference/fit.html) then applies to
data. The batch k-means (Lloyd's algorithm) alternates the assignment of
the observations to their closest prototype and the replacement of each
prototype by the centre of mass of its cluster, until the partition is
stable.

## Usage

``` r
kmeans_model(
  k,
  init = som_init_random("kmeans++"),
  max_iter = 75,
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
  or a matrix of initial prototypes (see Details), in the space of the
  scaled data.

- max_iter:

  the maximum number of iterations.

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

An object of class `"kmeans_model"`, a list with components `k`, `init`,
`max_iter`, `scaling`, `factors` and `ordered`.
[`update()`](https://rdrr.io/r/stats/update.html) returns the
specification with some of its arguments changed.

## Details

[`fit()`](https://generics.r-lib.org/reference/fit.html) implements the
batch k-means for two data representations:

- a matrix or a data frame of observations, for the standard k-means;

- a kernel matrix (a `"kernel_matrix"` object, see
  [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)),
  for the kernel k-means, which (implicitly) clusters the data in the
  feature space induced by the kernel. The prototypes are then
  represented by their coefficients over the observations.

The initial prototypes are drawn at random by default, by the seeding of
k-means++ (`som_init_random("kmeans++")`, see
[`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)):
observations spread over the data, each drawn with a probability
proportional to its squared distance to the closest one already drawn.
They can also be given as a matrix (one row per cluster) or with
[`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md).
The other random methods of
[`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
are available; the PCA initialisation, which needs a prior structure, is
not.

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

## See also

[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
for self-organising maps, which provide both a clustering and a
visualisation; [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html)
for the implementations of the stats package.

Other k-means:
[`fit.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md),
[`format.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md),
[`kmeans_tidiers`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_tidiers.md),
[`predict.kmeans_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.kmeans_numeric.md)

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
#> • Initialisation: random (kmeans++).
update(model, k = 4)
#> 
#> ── Batch k-means specification ──
#> 
#> • 4 clusters, at most 75 iterations.
#> • Initialisation: random (kmeans++).
km <- fit(model, U)
km
#> 
#> ── Batch k-means clustering ──
#> 
#> • 3 clusters of 600 observations.
#> • Quantisation error: 0.31042, after 5 iterations.
plot(U, col = km$cluster, cex = 0.5)
points(km$prototypes, col = 1:3, pch = 20, cex = 2)


# the kernel k-means, with the linear kernel
kkm <- fit(model, as_kernel_matrix(tcrossprod(U)))
plot(U, col = kkm$cluster, cex = 0.5)
# the prototypes in the original space
points(kkm$prototypes %*% U, col = 1:3, pch = 20, cex = 2)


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
#> • Quantisation error: 0.43131, after 4 iterations.
#> • Scaling: centred variables of unit variance.
#> • Formula: `~log(Sepal.Length) + Petal.Width + Species`.
#> • Factors coded by balanced indicators: Species.
tidy(fkm)
#>   cluster size log(Sepal.Length) Petal.Width Species_setosa Species_versicolor
#> 1       1   50          1.880654       2.026              0                  0
#> 2       2   50          1.608205       0.246              1                  0
#> 3       3   50          1.777319       1.326              0                  1
#>   Species_virginica
#> 1                 1
#> 2                 0
#> 3                 0
```
