## in quality.R


#' Quantisation error of a self-organising map
#'
#' `error.quantisation()` computes the quantisation error of a fitted
#' self-organising map on a data set: the mean of the squared distances
#' between each observation and the prototype of its best matching unit. The
#' distances are Euclidean distances for vector data, are given by the
#' relational formula for dissimilarity data and are computed in the feature
#' space for kernel data, so that the three definitions agree when the
#' dissimilarities are Euclidean distances and the kernel is the linear one.
#'
#' Without `newdata`, every method returns the quantisation error at the
#' end of the training, weighted by the weights of the observations: the
#' last error of the `trace` component of a fitted map, or of the `errors`
#' component of a k-means clustering (this is what the methods for objects
#' of class `"som_fit"` and `"batchkmeans"` do; they cannot handle new
#' data).
#'
#' @param som a fitted map, an object of a class derived from `"som_fit"`.
#' @param newdata optional new observations, represented as required by the
#'   method (see the methods).
#' @param ... additional arguments passed to the methods.
#' @returns The quantisation error (a single number) of the map on the data
#'   used to fit it if `newdata` is missing, on `newdata` otherwise.
#' @examples
#' X <- scale(iris[1:4])
#' som <- fit(som_model(som_grid(xdim = 7, ydim = 7, topology = "hex")), X)
#' error.quantisation(som)
#'
#' # a larger grid gives in general a lower quantisation error
#' som <- fit(som_model(som_grid(xdim = 12, ydim = 12, topology = "hex")), X)
#' error.quantisation(som)
#' @seealso The methods [error.quantisation.som_numeric()] (numerical SOM),
#'   [error.quantisation.som_relational()] (relational SOM) and
#'   [error.quantisation.som_kernel()] (kernel SOM); [som.tunecontrol()] to
#'   use it as a tuning criterion.
#' @family quality measures
#' @export
error.quantisation <- function(som,newdata,...) {
    UseMethod("error.quantisation")
}



#' Kaski and Lagus' error measure of a self-organising map
#'
#' `error.kaskilagus()` computes the error measure of a fitted
#' self-organising map defined by Kaski and Lagus (1996). It combines the
#' quantisation error with a measure of continuity: close observations in the
#' original space should be mapped to close units in the prior structure.
#'
#' For each observation, the error is the distance between the observation
#' and the prototype of its best matching unit, plus the length of the
#' shortest path from this unit to the second best matching unit of the
#' observation, in the graph whose nodes are the units, whose edges link
#' direct neighbours in the prior structure, and whose edge lengths are the
#' distances between the corresponding prototypes (see
#' [prototype.distances()]). The measure is the mean of these errors over
#' the observations, weighted by the weights of the observations on the
#' training data.
#'
#' @inheritParams error.quantisation
#' @returns The error measure (a single number) of the map on the data used
#'   to fit it if `newdata` is missing (those data must have been saved in the
#'   fitted object, which is the default of [som_model()]), on `newdata`
#'   otherwise.
#' @seealso The methods [error.kaskilagus.som_numeric()] (numerical SOM),
#'   [error.kaskilagus.som_relational()] (relational SOM) and
#'   [error.kaskilagus.som_kernel()] (kernel SOM); [som.tunecontrol()] to use
#'   it as a tuning criterion.
#' @references Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps,
#'   in: C. von der Malsburg, W. von Seelen, J. Vorbrüggen and B. Sendhoff
#'   (eds.), *Proceedings of the International Conference on Artificial Neural
#'   Networks (ICANN'96, Bochum, Germany)*, vol. 1112 of Lecture Notes in
#'   Computer Science, Springer, pp. 809--814.
#' @family quality measures
#' @export
error.kaskilagus <- function(som,newdata,...) {
    UseMethod("error.kaskilagus")
}

## in umatrix.R
#' Distance between the prototypes of two units
#'
#' The generic function used by `prototype.distances()`, with one method per
#' kind of map.
#'
#' @param som a fitted map.
#' @param i,j the column and row of the first unit in the grid.
#' @param k,l the column and row of the second unit in the grid.
#' @param check whether to stop on a non-negligible negative squared
#'   distance (relational and kernel maps); such values are replaced by zero
#'   otherwise.
#' @returns The distance between the prototypes of the two units.
#' @noRd
protoDist <- function(som,i,j,k,l,check) {
    UseMethod("protoDist")
}

## in som.R (slow-versions.R), relational.R (slow-relational.R) and kernel.R



## in kernel.R



#' Turn a matrix or a dissimilarity matrix into a kernel matrix
#'
#' `as.kernelmatrix()` turns a Gram matrix (the evaluations of a kernel
#' function on all the pairs of observations) or a dissimilarity matrix into
#' a `"kernelmatrix"` object, for the kernel SOM ([fit()])
#' and the kernel k-means ([batchkmeans.kernelmatrix()]).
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



#' Batch k-means clustering
#'
#' `batchkmeans()` clusters data with the batch k-means algorithm (Lloyd's
#' algorithm), alternating the assignment of the observations to their
#' closest prototype and the replacement of each prototype by the centre of
#' mass of its cluster.
#'
#' yasomi implements `batchkmeans()` for two data representations:
#'
#' - [batchkmeans.default()], for a matrix or a data frame of observations,
#'   is the standard k-means;
#' - [batchkmeans.kernelmatrix()], for a kernel matrix (a `"kernelmatrix"`
#'   object, see [as.kernelmatrix()]), is the kernel k-means, which
#'   (implicitly) clusters the data in the feature space induced by the
#'   kernel.
#'
#' When `prototypes` is missing, the initial prototypes are computed by the
#' method given by `init`:
#'
#' - `"prototypes"` (default): a random subset of the data of the requested
#'   size (drawn with replacement when `ncenters` is larger than the data
#'   set). When `weights` are given, the probability of choosing a data point
#'   is proportional to its weight.
#' - `"random"`: for vector data, points drawn uniformly in the hypercube
#'   spanned by the data; for kernel data, random convex combinations of the
#'   data points. The `weights` are not used.
#' - `"cluster"`: a random partition of the data into balanced clusters,
#'   whose centres of mass are the initial prototypes. The `weights` are not
#'   used.
#'
#' @param data the data to cluster (see Details for the supported
#'   representations).
#' @param ncenters the number of clusters.
#' @param init the initialisation method used when `prototypes` is missing,
#'   `"prototypes"` (default), `"random"` or `"cluster"` (see Details).
#' @param prototypes initial prototypes, whose representation depends on the
#'   data type (see the methods). If missing, they are computed by the method
#'   given by `init`.
#' @param weights optional weights of the data points, which act as
#'   replication counts.
#' @param max.iter the maximum number of iterations.
#' @param verbose whether to report the quantisation error of each iteration
#'   at the end of the clustering, in messages of class
#'   `"yasomi_message_training"`. Whether `verbose` is set or not, a warning of
#'   class `"yasomi_warning_not_stable"` is given when the partition is not
#'   stable after `max.iter` iterations.
#' @param keepdata whether the data (and their weights) are stored in the
#'   result.
#' @param ... additional arguments passed to the methods.
#' @returns An object of class `"batchkmeans"` and of a more specific class
#'   (`"batchkmeansnum"` or `"kernelbatchkmeans"`): a list with at least the
#'   components
#'
#'   - `prototypes`: the prototypes, whose representation depends on the
#'     data type;
#'   - `classif`: the index of the cluster of each observation;
#'   - `errors`: the quantisation error after each iteration;
#'   - `data`: the data, when `keepdata` is `TRUE`;
#'   - `weights`: the weights of the data points, when `keepdata` is `TRUE`
#'     and `weights` is given.
#' @seealso [som_model()] for self-organising maps, which provide both a
#'   clustering and a visualisation.
#' @family k-means
#' @export
batchkmeans <- function(data,ncenters,
                        init=c("prototypes","random","cluster"),
                        prototypes,weights,max.iter,
                        verbose=FALSE,keepdata=TRUE,...) {
    UseMethod("batchkmeans")
}
