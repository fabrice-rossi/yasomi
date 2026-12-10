# Turn a matrix or a dissimilarity matrix into a kernel matrix

`as_kernel_matrix()` turns a Gram matrix (the evaluations of a kernel
function on all the pairs of observations) or a dissimilarity matrix
into a `"kernel_matrix"` object, for the kernel SOM
([`fit()`](https://generics.r-lib.org/reference/fit.html)) and the
kernel k-means
([`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)).

## Usage

``` r
as_kernel_matrix(data, ...)

# S3 method for class 'matrix'
as_kernel_matrix(data, ...)

# S3 method for class 'dist'
as_kernel_matrix(data, ...)

# S3 method for class 'kernel_matrix'
as.dist(m, diag = FALSE, upper = FALSE)
```

## Arguments

- data:

  a symmetric matrix or a `"dist"` object.

- ...:

  not used.

- m:

  a `"kernel_matrix"` object.

- diag, upper:

  whether the diagonal and the upper triangle of the distance matrix are
  printed (see [`stats::as.dist()`](https://rdrr.io/r/stats/dist.html)).

## Value

`as_kernel_matrix()` returns an object of class `"kernel_matrix"`, a
matrix with this additional class;
[`as.dist()`](https://rdrr.io/r/stats/dist.html) an object of class
`"dist"`.

## Details

The matrix method only adds the `"kernel_matrix"` class to the matrix,
after checking that it is symmetric (positive semi-definiteness is not
checked).

The `"dist"` method double-centres the squared dissimilarities: with
\\D^2\\ the matrix of the squared dissimilarities and \\J\\ the centring
matrix, the kernel matrix is \\-\frac{1}{2} J D^2 J\\, as in classical
multidimensional scaling. For Euclidean distances, this is the Gram
matrix of the centred observations. It is positive semi-definite only
when the dissimilarities are Euclidean.

Conversely, the [`as.dist()`](https://rdrr.io/r/stats/dist.html) method
for kernel matrices computes the distances induced by the kernel in its
feature space, \\\sqrt{K\_{ii} + K\_{jj} - 2K\_{ij}}\\.

## See also

Other SOM fitting:
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`update.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)

## Examples

``` r
# the linear kernel on the iris data set
K <- as_kernel_matrix(tcrossprod(scale(iris[1:4])))

# the kernel associated with Euclidean distances
K2 <- as_kernel_matrix(dist(scale(iris[1:4])))

# the distances induced by the kernel are the Euclidean distances
all.equal(c(as.dist(K2)), c(dist(scale(iris[1:4]))))
#> [1] TRUE
```
