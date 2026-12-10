
## in som.R (slow-versions.R), relational.R (slow-relational.R) and kernel.R



## in kernel.R



#' Turn a matrix or a dissimilarity matrix into a kernel matrix
#'
#' `as.kernelmatrix()` turns a Gram matrix (the evaluations of a kernel
#' function on all the pairs of observations) or a dissimilarity matrix into
#' a `"kernelmatrix"` object, for the kernel SOM ([fit()])
#' and the kernel k-means ([kmeans_model()]).
#'
#' The matrix method only adds the `"kernelmatrix"` class to the matrix,
#' after checking that it is symmetric (positive semi-definiteness is not
#' checked).
#'
#' The `"dist"` method double-centres the squared dissimilarities: with
#' \eqn{D^2} the matrix of the squared dissimilarities and \eqn{J} the
#' centring matrix, the kernel matrix is \eqn{-\frac{1}{2} J D^2 J}{-1/2 J
#' D^2 J}, as in classical multidimensional scaling. For Euclidean distances,
#' this is the Gram matrix of the centred observations. It is positive
#' semi-definite only when the dissimilarities are Euclidean.
#'
#' Conversely, the `as.dist()` method for kernel matrices computes the
#' distances induced by the kernel in its feature space,
#' \eqn{\sqrt{K_{ii} + K_{jj} - 2K_{ij}}}{sqrt(K[i, i] + K[j, j] - 2 K[i, j])}
#' (for now, call it directly as `yasomi:::as.dist.kernelmatrix()`, see
#' <https://github.com/fabrice-rossi/yasomi/issues/31>).
#'
#' @param data a symmetric matrix or a `"dist"` object.
#' @param x a `"kernelmatrix"` object.
#' @param FUN not used.
#' @param ... not used.
#' @returns `as.kernelmatrix()` returns an object of class `"kernelmatrix"`,
#'   a matrix with this additional class; `as.dist()` an object of class
#'   `"dist"`.
#' @family SOM fitting
#' @examples
#' # the linear kernel on the iris data set
#' K <- as.kernelmatrix(tcrossprod(scale(iris[1:4])))
#'
#' # the kernel associated with Euclidean distances
#' K2 <- as.kernelmatrix(dist(scale(iris[1:4])))
#' @export
as.kernelmatrix <- function(data,...) {
    UseMethod("as.kernelmatrix")
}


## in kmeans.R



