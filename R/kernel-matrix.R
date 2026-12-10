#' Turn a matrix or a dissimilarity matrix into a kernel matrix
#'
#' `as_kernel_matrix()` turns a Gram matrix (the evaluations of a kernel
#' function on all the pairs of observations) or a dissimilarity matrix into
#' a `"kernel_matrix"` object, for the kernel SOM ([fit()])
#' and the kernel k-means ([kmeans_model()]).
#'
#' The matrix method only adds the `"kernel_matrix"` class to the matrix,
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
#' \eqn{\sqrt{K_{ii} + K_{jj} - 2K_{ij}}}{sqrt(K[i, i] + K[j, j] - 2 K[i, j])}.
#'
#' @param data a symmetric matrix or a `"dist"` object.
#' @param m a `"kernel_matrix"` object.
#' @param diag,upper whether the diagonal and the upper triangle of the
#'   distance matrix are printed (see [stats::as.dist()]).
#' @param ... not used.
#' @returns `as_kernel_matrix()` returns an object of class `"kernel_matrix"`,
#'   a matrix with this additional class; `as.dist()` an object of class
#'   `"dist"`.
#' @family SOM fitting
#' @examples
#' # the linear kernel on the iris data set
#' K <- as_kernel_matrix(tcrossprod(scale(iris[1:4])))
#'
#' # the kernel associated with Euclidean distances
#' K2 <- as_kernel_matrix(dist(scale(iris[1:4])))
#'
#' # the distances induced by the kernel are the Euclidean distances
#' all.equal(c(as.dist(K2)), c(dist(scale(iris[1:4]))))
#' @export
as_kernel_matrix <- function(data,...) {
    UseMethod("as_kernel_matrix")
}

#' @rdname as_kernel_matrix
#' @export
as_kernel_matrix.matrix <- function(data,...) {
### FIXME: check for positivity
    if(!is.matrix(data) || !is.numeric(data)) {
        cli::cli_abort(c("{.arg data} must be a numeric matrix",
                         "x" = "{.arg data} is {.obj_type_friendly {data}}."))
    }
    if(!isSymmetric(unclass(data))) {
        cli::cli_abort("{.arg data} must be a symmetric matrix")
    }
    class(data) <- c("kernel_matrix",class(data))
    data
}

#' @rdname as_kernel_matrix
#' @export
as_kernel_matrix.dist <- function(data,...) {
### FIXME: check for positivity
    result <- -0.5*double.centering(as.matrix(data^2,diag=0))
    class(result) <- c("kernel_matrix",class(result))
    result
}

#' @rdname as_kernel_matrix
#' @export
as.dist.kernel_matrix <- function(m,diag=FALSE,upper=FALSE) {
    predist <- sweep(-2*m,1,base::diag(m),"+")
    predist <- sweep(predist,2,base::diag(m),"+")
    class(predist) <- c("matrix")
    as.dist(sqrt(predist),diag=diag,upper=upper)
}
