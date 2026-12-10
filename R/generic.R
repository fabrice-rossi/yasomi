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
#' Without `newdata`, every method returns the last element of the `errors`
#' component of the fitted object, i.e. the quantisation error at the end of
#' the training, weighted by the weights of the observations (this is what
#' the methods for objects of class `"som"` and `"batchkmeans"` do; they
#' cannot handle new data).
#'
#' @param som a fitted map, an object of a class derived from `"som"`.
#' @param newdata optional new observations, represented as required by the
#'   method (see the methods).
#' @param ... additional arguments passed to the methods.
#' @returns The quantisation error (a single number) of the map on the data
#'   used to fit it if `newdata` is missing, on `newdata` otherwise.
#' @examples
#' X <- scale(iris[1:4])
#' som <- batchsom(X, som_grid(xdim = 7, ydim = 7, topology = "hex"))
#' error.quantisation(som)
#'
#' # a larger grid gives in general a lower quantisation error
#' som <- batchsom(X, som_grid(xdim = 12, ydim = 12, topology = "hex"))
#' error.quantisation(som)
#' @seealso The methods [error.quantisation.somnum()] (numerical SOM),
#'   [error.quantisation.relationalsom()] (relational SOM) and
#'   [error.quantisation.kernelsom()] (kernel SOM); [som.tunecontrol()] to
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
#'   fitted object, which is the default of [batchsom()]), on `newdata`
#'   otherwise.
#' @seealso The methods [error.kaskilagus.somnum()] (numerical SOM),
#'   [error.kaskilagus.relationalsom()] (relational SOM) and
#'   [error.kaskilagus.kernelsom()] (kernel SOM); [som.tunecontrol()] to use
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



#' Initialise the prototypes of a SOM with a principal component analysis
#'
#' `sominit.pca()` initialises the prototypes of a self-organising map with
#' a principal component analysis or a related method (e.g. classical
#' multidimensional scaling for a dissimilarity matrix, kernel PCA for a
#' kernel matrix): the prototypes are regularly positioned, according to the
#' prior structure, in the plane spanned by the first two principal axes.
#'
#' @param data the data to which the SOM will be fitted: a matrix or data
#'   frame of observations (which should be scaled), a dissimilarity matrix
#'   (`"dist"` object) or a kernel matrix (`"kernelmatrix"` object).
#' @param somgrid the prior structure of the map, an object of class
#'   `"som_grid"` (see [som_grid()]).
#' @param ... additional arguments passed to the methods.
#' @returns A list with at least a component `prototypes`, the initial
#'   prototypes. The methods add other components, in particular the results
#'   of the PCA or of the related method used to compute the prototypes.
#' @seealso The methods [sominit.pca.default()] (vector data),
#'   [sominit.pca.dist()] (dissimilarity data) and
#'   [sominit.pca.kernelmatrix()] (kernel data); [sominit.random()] for
#'   random initialisations.
#' @family initialisation methods
#' @export
sominit.pca <- function(data,somgrid,...) {
    UseMethod("sominit.pca")
}



#' Initialise the prototypes of a SOM randomly
#'
#' `sominit.random()` initialises the prototypes of a self-organising map by
#' choosing a random subset of the data, by computing the centres of mass of
#' the clusters of a random partition of the data, or by sampling random
#' points in the region spanned by the data.
#'
#' The three methods for generating the initial prototypes are:
#'
#' - `"prototypes"` (default): a random subset of the data of the requested
#'   size (drawn with replacement when the grid is larger than the data set).
#'   When `weights` are given, the probability of choosing a data point is
#'   proportional to its weight.
#' - `"random"`: for vector data, points drawn uniformly in the hypercube
#'   spanned by the data; the `weights` are not used, as they do not change
#'   this hypercube. For dissimilarity and kernel data, random convex
#'   combinations of the data points, in which the `weights` give the prior
#'   importance of the observations: if the first observation has weight 2
#'   and the second weight 1, the coefficient of the first observation is on
#'   average twice that of the second.
#' - `"cluster"`: a random partition of the data into balanced clusters,
#'   whose centres of mass are the initial prototypes. The `weights` are used
#'   to balance the clusters: the clusters have approximately equal total
#'   weights.
#'
#' For dissimilarity and kernel data, the prototypes are represented by their
#' coefficients over the data points, as in [batchsom.dist()] and
#' [batchsom.kernelmatrix()].
#'
#' @param data the data to which the SOM will be fitted: a matrix or data
#'   frame of observations (which should be scaled), a dissimilarity matrix
#'   (`"dist"` object) or a kernel matrix (`"kernelmatrix"` object).
#' @param somgrid the prior structure of the map, an object of class
#'   `"som_grid"` (see [som_grid()]).
#' @param method the initialisation method, `"prototypes"`, `"random"` or
#'   `"cluster"` (see Details).
#' @param weights optional weights of the data points.
#' @param ... not used.
#' @returns A matrix of initial prototypes with one row per unit of the
#'   prior structure: coordinates for vector data, coefficients over the data
#'   points for dissimilarity and kernel data.
#' @seealso [sominit.pca()] for an initialisation based on a principal
#'   component analysis.
#' @family initialisation methods
#' @examples
#' X <- cbind(rnorm(500), rnorm(500))
#' sg <- som_grid(xdim = 7, ydim = 7, topology = "rect")
#' proto <- sominit.random(X, sg)
#' plot(X,
#'   pch = "+", col = "red", xlim = range(X[, 1], proto[, 1]),
#'   ylim = range(X[, 2], proto[, 2])
#' )
#' points(proto, pch = 20)
#'
#' # centres of mass of a random partition
#' proto <- sominit.random(X, sg, method = "cluster")
#' @export
sominit.random <- function(data,somgrid,method=c("prototypes","random","cluster"),...) {
    UseMethod("sominit.random")
}



#' Fit a self-organising map with the batch algorithm
#'
#' `batchsom()` fits a self-organising map (SOM) to data with a batch
#' algorithm: at each epoch, every observation is assigned to its best
#' matching unit, then every prototype is replaced by a weighted mean of the
#' observations, in which the weight of an observation depends on the
#' distance in the prior structure between the unit of the prototype and the
#' unit of the observation (Kohonen, 2001).
#'
#' yasomi implements `batchsom()` for three data representations:
#'
#' - [batchsom.default()], for a matrix or a data frame of observations, is
#'   the standard batch SOM;
#' - [batchsom.dist()], for all the pairwise dissimilarities between the
#'   observations (a `"dist"` object), is the *relational* SOM, whose
#'   prototypes are virtual linear combinations of the observations (Hammer
#'   and Hasenfuss, 2010);
#' - [batchsom.kernelmatrix()], for a kernel matrix (a `"kernelmatrix"`
#'   object, see [as.kernelmatrix()]) holding all the pairwise evaluations of
#'   a positive semi-definite kernel, is the batch *kernel* SOM, which
#'   (implicitly) fits a SOM in the feature space induced by the kernel
#'   (Boulet et al., 2008).
#'
#' When `prototypes` is missing, the initial prototypes are computed by the
#' method given by `init`: `"pca"` (default) calls [sominit.pca()] and
#' `"random"` calls [sominit.random()]; the additional arguments `...` are
#' passed to these functions (e.g. `method` for [sominit.random()]).
#'
#' @section Annealing and radii:
#' The neighbourhood radius decreases from `max.radius` to `min.radius`
#' through \eqn{S} = `steps` values \eqn{r_1, \ldots, r_S}{r[1], ..., r[S]},
#' stored in the `radii` element of the `control` component of the fitted
#' map. With \eqn{R_{max}}{Rmax} = `max.radius`, \eqn{R_{min}}{Rmin} =
#' `min.radius` and `decrease = "power"` (default),
#' \deqn{r_k = R_{max}\left(\frac{R_{min} + 1}{R_{max}}\right)^{(k - 1)/(S - 1)} - 1,}{r[k] = Rmax * ((Rmin + 1) / Rmax)^((k - 1) / (S - 1)) - 1,}
#' which decreases geometrically from \eqn{R_{max} - 1}{Rmax - 1} to
#' \eqn{R_{min}}{Rmin}; with `decrease = "linear"`, the radii are evenly
#' spaced from \eqn{R_{max}}{Rmax} to \eqn{R_{min}}{Rmin}.
#'
#' The default `max.radius` is two thirds of the diameter of the prior
#' structure plus one (see [som_grid()]), the default `min.radius` is 0. The
#' default number of radii is `max(20, ceiling(5 * max.radius))` in the
#' `"continuous"` mode and `max(2, ceiling(2 * max.radius))` in the
#' `"stepwise"` mode.
#'
#' In the `"continuous"` mode (default), the algorithm performs one epoch for
#' each radius. In the `"stepwise"` mode, it performs epochs with the same
#' radius until the assignment of the observations to the units no longer
#' changes, for at most `max.iter` epochs (75 by default), then moves to the
#' next radius.
#'
#' @section Neighbourhood kernels:
#' The influence of a unit on another unit at distance \eqn{d} in the prior
#' structure, for a radius \eqn{r}, is given by the neighbourhood kernel:
#'
#' - `"gaussian"` (default): \eqn{\exp(\ln(0.01) d^2 / (r + 1)^2)}{exp(log(0.01) d^2 / (r + 1)^2)},
#'   which equals 0.01 at \eqn{d = r + 1};
#' - `"linear"`: \eqn{1 - d / (r + 1)} when \eqn{d < r + 1}, 0 otherwise;
#' - `"zeroone"`: 1 when \eqn{d \le r}{d <= r}, 0 otherwise.
#'
#' Influences below `cut` are ignored. When `normalised` is `TRUE`, the
#' influences of the units on a given unit are divided by their sum. The
#' vignette on grids (`vignette("grids", package = "yasomi")`) illustrates
#' the three kernels.
#'
#' @section Assignment rules and weights:
#' With the `"single"` assignment rule (default), the best matching unit of
#' an observation is the unit of its closest prototype. With Heskes' rule
#' (`"heskes"`, Heskes, 1999), it is the unit \eqn{u} that minimises the sum
#' over the units \eqn{v} of the influence of \eqn{u} on \eqn{v} times the
#' squared distance between the observation and the prototype of \eqn{v}:
#' the prototype of the best matching unit and the prototypes of its
#' neighbours must all be close to the observation. Heskes' rule is
#' implemented for vector data only; `normalised` defaults to `TRUE` with
#' this rule and to `FALSE` otherwise.
#'
#' The optional `weights` of the observations act as replication counts: an
#' observation of weight 2 has the same influence on the fit as two copies of
#' this observation.
#'
#' @param data the data to which the SOM will be fitted (see Details for the
#'   supported representations).
#' @param somgrid the prior structure of the map, an object of class
#'   `"som_grid"` (see [som_grid()]).
#' @param init the initialisation method used when `prototypes` is missing,
#'   `"pca"` (default) or `"random"` (see Details).
#' @param prototypes initial prototypes, whose representation depends on the
#'   data type (see the methods). If missing, they are computed by the method
#'   given by `init`.
#' @param weights optional weights of the data points (see the section
#'   "Assignment rules and weights").
#' @param mode the annealing mode, `"continuous"` (default) or `"stepwise"`
#'   (see the section "Annealing and radii").
#' @param min.radius the final neighbourhood radius (0 by default).
#' @param max.radius the initial neighbourhood radius (two thirds of the
#'   diameter of the prior structure plus one by default).
#' @param steps the number of radii used during the annealing.
#' @param decrease the formula that generates the `steps` radii from
#'   `max.radius` to `min.radius`, `"power"` (default) or `"linear"`.
#' @param max.iter the maximum number of epochs for one radius in the
#'   `"stepwise"` annealing mode (75 by default).
#' @param kernel the neighbourhood kernel that transforms distances in the
#'   prior structure into influences, `"gaussian"` (default), `"linear"` or
#'   `"zeroone"` (see the section "Neighbourhood kernels").
#' @param normalised whether the influences are normalised (see the section
#'   "Neighbourhood kernels"); by default, `TRUE` with Heskes' assignment rule
#'   and `FALSE` otherwise. It has no effect with the `"single"` assignment
#'   rule.
#' @param assignment the rule that computes the best matching unit of an
#'   observation during training, `"single"` (default) or `"heskes"` (see the
#'   section "Assignment rules and weights").
#' @param cut the minimal influence taken into account.
#' @param verbose whether to report the training at its end, in messages of
#'   class `"yasomi_message_training"`: the quantisation error reached with
#'   each radius and, in the `"stepwise"` mode, the number of epochs and
#'   whether the partition was stable.
#' @param keepdata whether the data (and their weights) are stored in the
#'   fitted map, which some functions need (e.g. [error.kaskilagus()] without
#'   new data, [plot.som()] with `mode = "data"`).
#' @param ... additional arguments passed to the methods, and from them to
#'   the initialisation method.
#' @returns A fitted map, an object of class `"som"` and of a more specific
#'   class (`"somnum"`, `"relationalsom"` or `"kernelsom"`): a list with at
#'   least the components
#'
#'   - `somgrid`: the prior structure;
#'   - `prototypes`: the prototypes, whose representation depends on the
#'     data type;
#'   - `classif`: the index of the best matching unit of each observation;
#'   - `errors`: the quantisation error after each epoch;
#'   - `control`: the parameters of the training, including the radii
#'     (`radii`), the kernel (`kernel`) and the assignment rule
#'     (`assignment`);
#'   - `data`: the data, when `keepdata` is `TRUE`;
#'   - `weights`: the weights of the data points, when `keepdata` is `TRUE`
#'     (see the methods for the case of missing weights).
#' @references Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition,
#'   Springer Series in Information Sciences 30, Springer.
#'
#'   Heskes, T. (1999) Energy functions for self-organizing maps, in: E. Oja
#'   and S. Kaski (eds.), *Kohonen Maps*, Elsevier, pp. 303--315.
#'
#'   Hammer, B. and Hasenfuss, A. (2010) Topographic mapping of large
#'   dissimilarity data sets, *Neural Computation*, 22(9), 2229--2284.
#'
#'   Boulet, R., Jouve, B., Rossi, F. and Villa, N. (2008) Batch kernel SOM
#'   and related Laplacian methods for social network analysis,
#'   *Neurocomputing*, 71(7--9), 1257--1273.
#' @seealso [sominit.pca()] and [sominit.random()] for the initial
#'   prototypes, [som.tune()] for the choice of the radii and of the other
#'   parameters, [umatrix()] and [distance.grid()] for visual analyses of the
#'   distances between the prototypes.
#' @family SOM fitting
#' @export
batchsom <- function(data,somgrid,init=c("pca","random"),prototypes,weights,
                     mode = c("continuous","stepwise"),
                     min.radius, max.radius, steps,
                     decrease = c("power", "linear"), max.iter,
                     kernel = c("gaussian", "linear", "zeroone"), normalised,
                     assignment = c("single", "heskes"),
                     cut = 1e-07,
                     verbose=FALSE,keepdata=TRUE,...) {
    UseMethod("batchsom")
}

## in kernel.R



#' Turn a matrix or a dissimilarity matrix into a kernel matrix
#'
#' `as.kernelmatrix()` turns a Gram matrix (the evaluations of a kernel
#' function on all the pairs of observations) or a dissimilarity matrix into
#' a `"kernelmatrix"` object, for the kernel SOM ([batchsom.kernelmatrix()])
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


## in annealing.R

#' Training parameters of a self-organising map
#'
#' The generic function of `batchsom_control.default()`, called by the
#' methods of `batchsom()`.
#'
#' @inheritParams batchsom
#' @param ... additional arguments passed to the methods.
#' @returns A list of training parameters (see `batchsom_control.default()`).
#' @noRd
batchsom_control <- function(data,somgrid,
                             mode = c("continuous","stepwise"),
                             min.radius, max.radius, steps,
                             decrease = c("power", "linear"), max.iter,
                             kernel = c("gaussian", "linear", "zeroone"),
                             normalised,
                             assignment = c("single", "heskes"),
                             cut = 1e-07,...) {
    UseMethod("batchsom_control")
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
#' @seealso [batchsom()] for self-organising maps, which provide both a
#'   clustering and a visualisation.
#' @family k-means
#' @export
batchkmeans <- function(data,ncenters,
                        init=c("prototypes","random","cluster"),
                        prototypes,weights,max.iter,
                        verbose=FALSE,keepdata=TRUE,...) {
    UseMethod("batchkmeans")
}
