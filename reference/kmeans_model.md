# Specify a batch k-means clustering

`kmeans_model()` specifies a batch k-means clustering, which
[`fit()`](https://generics.r-lib.org/reference/fit.html) then applies to
data. The batch k-means (Lloyd's algorithm) alternates the assignment of
the observations to their closest prototype and the replacement of each
prototype by the centre of mass of its cluster, until the partition is
stable.

## Usage

``` r
kmeans_model(k, init = som_init_random(), max_iter = 75)
```

## Arguments

- k:

  the number of clusters.

- init:

  the initialisation of the prototypes: an object created by
  [`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  or
  [`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
  or a matrix of initial prototypes (see Details).

- max_iter:

  the maximum number of iterations.

## Value

An object of class `"kmeans_model"`, a list with components `k`, `init`
and `max_iter`.

## Details

[`fit()`](https://generics.r-lib.org/reference/fit.html) implements the
batch k-means for two data representations:

- a matrix or a data frame of observations, for the standard k-means;

- a kernel matrix (a `"kernel_matrix"` object, see
  [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)),
  for the kernel k-means, which (implicitly) clusters the data in the
  feature space induced by the kernel. The prototypes are then
  represented by their coefficients over the observations.

The initial prototypes are chosen at random by default
([`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
random observations), or given as a matrix (one row per cluster) or with
[`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md).
The `"partition"` and `"uniform"` random methods of
[`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
are also available; the PCA initialisation, which needs a prior
structure, is not.

## See also

[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
for self-organising maps, which provide both a clustering and a
visualisation; [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html)
for the implementations of the stats package.

Other k-means:
[`fit.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md),
[`format.kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/format.kmeans_model.md)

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
#> • Initialisation: random (observations).
km <- fit(model, U)
km
#> 
#> ── Batch k-means clustering ──
#> 
#> • 3 clusters of 600 observations.
#> • Quantisation error: 0.283522, after 13 iterations.
plot(U, col = km$cluster, cex = 0.5)
points(km$prototypes, col = 1:3, pch = 20, cex = 2)


# the kernel k-means, with the linear kernel
kkm <- fit(model, as_kernel_matrix(tcrossprod(U)))
plot(U, col = kkm$cluster, cex = 0.5)
# the prototypes in the original space
points(kkm$prototypes %*% U, col = 1:3, pch = 20, cex = 2)
```
