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
#' Dissimilarities that are not Euclidean give a kernel matrix with negative
#' eigenvalues, which the kernel SOM cannot use as such (it gives negative
#' squared distances), and with which the relational SOM gives negative
#' squared distances too. `spectrum` corrects the eigenvalues
#' \eqn{\lambda_k}{lambda[k]} of the kernel matrix (Schleif and Tino,
#' 2015):
#'
#' - `"clip"` sets the negative eigenvalues to zero (the closest positive
#'   semi-definite matrix);
#' - `"flip"` replaces them by their absolute values, which keeps the
#'   information carried by the negative part of the spectrum;
#' - `"shift"` subtracts the smallest eigenvalue, when it is negative, from
#'   all the eigenvalues: it adds a constant to the diagonal of the kernel
#'   matrix, and twice this constant to the squared dissimilarities between
#'   different observations (a classical additive constant), which keeps the
#'   order of the dissimilarities.
#'
#' The corrected kernel induces Euclidean distances, given by `as.dist()`,
#' for the relational SOM. The correction is applied before the cosine
#' normalisation.
#'
#' With `cosine = TRUE`, the kernel is normalised into the cosine of the
#' angles between the observations in its feature space,
#' \eqn{K_{ij} / \sqrt{K_{ii} K_{jj}}}{K[i, j] / sqrt(K[i, i] K[j, j])}, so
#' that all the observations have a unit norm: only their directions
#' count, as in the cosine preprocessing of dissimilarities (Ben-Hur and
#' Weston, 2010; Olteanu and Villa-Vialaneix, 2015). The diagonal of the
#' kernel matrix must then be positive.
#'
#' Conversely, the `as.dist()` method for kernel matrices computes the
#' distances induced by the kernel in its feature space,
#' \eqn{\sqrt{K_{ii} + K_{jj} - 2K_{ij}}}{sqrt(K[i, i] + K[j, j] - 2 K[i, j])}.
#'
#' @param data a symmetric matrix or a `"dist"` object.
#' @param cosine whether to normalise the kernel into cosines (see
#'   Details).
#' @param spectrum the correction of the eigenvalues of the kernel matrix,
#'   `"none"` (default), `"clip"`, `"flip"` or `"shift"` (see Details).
#' @param m a `"kernel_matrix"` object.
#' @param diag,upper whether the diagonal and the upper triangle of the
#'   distance matrix are printed (see [stats::as.dist()]).
#' @param ... not used.
#' @returns `as_kernel_matrix()` returns an object of class `"kernel_matrix"`,
#'   a matrix with this additional class; `as.dist()` an object of class
#'   `"dist"`.
#' @references Ben-Hur, A. and Weston, J. (2010) A user's guide to support
#'   vector machines, in: O. Carugo and F. Eisenhaber (eds.), *Data Mining
#'   Techniques for the Life Sciences*, vol. 609 of Methods in Molecular
#'   Biology, Humana Press, pp. 223–239.
#'
#'   Olteanu, M. and Villa-Vialaneix, N. (2015) On-line relational and
#'   multiple relational SOM, *Neurocomputing*, 147, 15–30.
#'
#'   Schleif, F.-M. and Tino, P. (2015) Indefinite proximity learning: a
#'   review, *Neural Computation*, 27(10), 2039–2096.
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
#'
#' # the cosine kernel: the observations have a unit norm
#' K3 <- as_kernel_matrix(dist(scale(iris[1:4])), cosine = TRUE)
#' range(diag(K3))
#'
#' # road distances are not Euclidean: corrected kernels
#' range(eigen(as_kernel_matrix(eurodist))$values)
#' range(eigen(as_kernel_matrix(eurodist, spectrum = "clip"))$values)
#' # Euclidean distances that keep the order of the road distances
#' shifted <- as.dist(as_kernel_matrix(eurodist, spectrum = "shift"))
#' cor(c(eurodist), c(shifted), method = "spearman")
#' @export
as_kernel_matrix <- function(data, ...) {
  UseMethod("as_kernel_matrix")
}

#' @rdname as_kernel_matrix
#' @export
as_kernel_matrix.matrix <- function(data, cosine = FALSE,
                                    spectrum = c(
                                      "none", "clip", "flip",
                                      "shift"
                                    ), ...) {
  ### FIXME: check for positivity
  if (!is.matrix(data) || !is.numeric(data)) {
    cli::cli_abort(c("{.arg data} must be a numeric matrix",
      "x" = "{.arg data} is {.obj_type_friendly {data}}."
    ))
  }
  if (!isSymmetric(unclass(data))) {
    cli::cli_abort("{.arg data} must be a symmetric matrix")
  }
  check_flag(cosine)
  spectrum <- rlang::arg_match(spectrum)
  data <- correct_spectrum(data, spectrum)
  if (cosine) {
    data <- cosine_kernel(unclass(data))
  }
  class(data) <- c("kernel_matrix", setdiff(class(data), "kernel_matrix"))
  data
}

#' @rdname as_kernel_matrix
#' @export
as_kernel_matrix.dist <- function(data, cosine = FALSE,
                                  spectrum = c(
                                    "none", "clip", "flip",
                                    "shift"
                                  ), ...) {
  check_flag(cosine)
  spectrum <- rlang::arg_match(spectrum)
  result <- -0.5 * double_centering(as.matrix(data^2, diag = 0))
  result <- correct_spectrum(result, spectrum)
  if (cosine) {
    result <- cosine_kernel(result)
  }
  class(result) <- c("kernel_matrix", class(result))
  result
}

#' Correct the spectrum of an indefinite kernel matrix
#'
#' @param kernel a symmetric matrix.
#' @param spectrum `"none"`, `"clip"`, `"flip"` or `"shift"` (see
#'   `as_kernel_matrix()`).
#' @returns The corrected matrix, with the attributes of `kernel`.
#' @noRd
correct_spectrum <- function(kernel, spectrum) {
  if (spectrum == "none") {
    return(kernel)
  }
  if (spectrum == "shift") {
    values <- eigen(unclass(kernel), symmetric = TRUE, only.values = TRUE)
    shift <- max(-min(values$values), 0)
    diag(kernel) <- diag(kernel) + shift
    return(kernel)
  }
  decomposition <- eigen(unclass(kernel), symmetric = TRUE)
  values <- decomposition$values
  values <- if (spectrum == "clip") pmax(values, 0) else abs(values)
  vectors <- decomposition$vectors
  corrected <- vectors %*% (values * t(vectors))
  # exactly symmetric
  kernel[] <- (corrected + t(corrected)) / 2
  kernel
}

#' Cosine normalisation of a kernel matrix
#'
#' @param kernel a kernel matrix (a plain matrix).
#' @param call the environment of the call, for the error message.
#' @returns The matrix of the cosines `kernel[i, j] / sqrt(kernel[i, i] *
#'   kernel[j, j])`.
#' @noRd
cosine_kernel <- function(kernel, call = rlang::caller_env()) {
  norms <- diag(kernel)
  if (any(norms <= 0)) {
    # nolint next: object_usage_linter. Used in a cli message.
    null <- which(norms <= 0)
    cli::cli_abort(
      c("The cosine normalisation needs a positive diagonal",
        "x" = "{cli::qty(length(null))}Observation{?s} {null}
               {cli::qty(length(null))}{?has/have} a null or negative norm in
               the feature space."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  scale <- 1 / sqrt(norms)
  kernel * outer(scale, scale)
}

#' @rdname as_kernel_matrix
#' @export
as.dist.kernel_matrix <- function(m, diag = FALSE, upper = FALSE) {
  predist <- sweep(-2 * m, 1, base::diag(m), "+")
  predist <- sweep(predist, 2, base::diag(m), "+")
  class(predist) <- "matrix"
  as.dist(sqrt(predist), diag = diag, upper = upper)
}
