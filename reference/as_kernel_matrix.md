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
as_kernel_matrix(
  data,
  cosine = FALSE,
  spectrum = c("none", "clip", "flip", "shift"),
  ...
)

# S3 method for class 'dist'
as_kernel_matrix(
  data,
  cosine = FALSE,
  spectrum = c("none", "clip", "flip", "shift"),
  ...
)

# S3 method for class 'kernel_matrix'
as.dist(m, diag = FALSE, upper = FALSE)
```

## Arguments

- data:

  a symmetric matrix or a `"dist"` object.

- ...:

  not used.

- cosine:

  whether to normalise the kernel into cosines (see Details).

- spectrum:

  the correction of the eigenvalues of the kernel matrix, `"none"`
  (default), `"clip"`, `"flip"` or `"shift"` (see Details).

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

Dissimilarities that are not Euclidean give a kernel matrix with
negative eigenvalues, which the kernel SOM cannot use as such (it gives
negative squared distances), and with which the relational SOM gives
negative squared distances too. `spectrum` corrects the eigenvalues
\\\lambda_k\\ of the kernel matrix (Schleif and Tino, 2015):

- `"clip"` sets the negative eigenvalues to zero (the closest positive
  semi-definite matrix);

- `"flip"` replaces them by their absolute values, which keeps the
  information carried by the negative part of the spectrum;

- `"shift"` subtracts the smallest eigenvalue, when it is negative, from
  all the eigenvalues: it adds a constant to the diagonal of the kernel
  matrix, and twice this constant to the squared dissimilarities between
  different observations (a classical additive constant), which keeps
  the order of the dissimilarities.

The corrected kernel induces Euclidean distances, given by
[`as.dist()`](https://rdrr.io/r/stats/dist.html), for the relational
SOM. The correction is applied before the cosine normalisation.

With `cosine = TRUE`, the kernel is normalised into the cosine of the
angles between the observations in its feature space, \\K\_{ij} /
\sqrt{K\_{ii} K\_{jj}}\\, so that all the observations have a unit norm:
only their directions count, as in the cosine preprocessing of
dissimilarities (Ben-Hur and Weston, 2010; Olteanu and Villa-Vialaneix,
2015). The diagonal of the kernel matrix must then be positive.

Conversely, the [`as.dist()`](https://rdrr.io/r/stats/dist.html) method
for kernel matrices computes the distances induced by the kernel in its
feature space, \\\sqrt{K\_{ii} + K\_{jj} - 2K\_{ij}}\\.

## References

Ben-Hur, A. and Weston, J. (2010) A user's guide to support vector
machines, in: O. Carugo and F. Eisenhaber (eds.), *Data Mining
Techniques for the Life Sciences*, vol. 609 of Methods in Molecular
Biology, Humana Press, pp. 223–239.

Olteanu, M. and Villa-Vialaneix, N. (2015) On-line relational and
multiple relational SOM, *Neurocomputing*, 147, 15–30.

Schleif, F.-M. and Tino, P. (2015) Indefinite proximity learning: a
review, *Neural Computation*, 27(10), 2039–2096.

## See also

Other SOM fitting:
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md),
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md),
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
# the linear kernel on the iris data set
K <- as_kernel_matrix(tcrossprod(scale(iris[1:4])))

# the kernel associated with Euclidean distances
K2 <- as_kernel_matrix(dist(scale(iris[1:4])))

# the distances induced by the kernel are the Euclidean distances
all.equal(c(as.dist(K2)), c(dist(scale(iris[1:4]))))
#> [1] TRUE

# the cosine kernel: the observations have a unit norm
K3 <- as_kernel_matrix(dist(scale(iris[1:4])), cosine = TRUE)
range(diag(K3))
#> [1] 1 1

# road distances are not Euclidean: corrected kernels
range(eigen(as_kernel_matrix(eurodist))$values)
#> [1] -2251844 19538377
range(eigen(as_kernel_matrix(eurodist, spectrum = "clip"))$values)
#> [1] -7.781995e-10  1.953838e+07
# Euclidean distances that keep the order of the road distances
shifted <- as.dist(as_kernel_matrix(eurodist, spectrum = "shift"))
cor(c(eurodist), c(shifted), method = "spearman")
#> [1] 0.9999997
```
