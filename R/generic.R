## in quality.R


#' Quantisation error for a Self-Organising Map
#' 
#' `error.quantisation` is a generic function for computing the
#' quantisation error made by a fitted Self-Organising Map on a dataset. The
#' exact definition depends on the data type, but should be compatible with the
#' standard definition for vector data; in this case the quantisation error is
#' the mean of the Euclidean distance between each observation and the
#' prototype of its best matching unit.
#' 
#' 
#' @param som an object of class derived from `"som"`
#' @param newdata optional observations (see details)
#' @param \dots additional arguments to be passed to methods
#' @return If `newdata` is not given, the function returns the
#' quantisation error made by the fitted som on the data used to fit it.
#' 
#' When `newdata` is specified, the function returns the quantisation
#' error of the fitted som on the corresponding data. The representation of the
#' new data depends on the actual SOM.
#' @author Fabrice Rossi
#' @seealso [error.kaskilagus()], [som.tunecontrol()],
#' [error.quantisation.somnum()] for numerical SOM and
#' [error.quantisation.relationalsom()] for relational SOM
#' @keywords cluster
#' @export
error.quantisation <- function(som,newdata,...) {
    UseMethod("error.quantisation")
}



#' Kaski and Lagus' error measure for Self-Organising Maps
#' 
#' Compute an error measure of a fitted Self-Organising Maps defined by S.
#' Kaski and K. Lagus.  This measure takes into account both the quantisation
#' error and a type of continuity (i.e., close observations in the original
#' space should be mapped to close units in the grid).
#' `error.quantisation` is the generic function for this calculation.
#' 
#' 
#' @param som an object of class derived `"som"`
#' @param newdata optional observations (see details)
#' @param \dots additional arguments to be passed to methods
#' @return If `newdata` is not given, the function returns the error made
#' by the fitted som on the data used to fit it. Those data must have been
#' saved in the som object (this is the default behavior of
#' [batchsom()]).
#' 
#' When `newdata` is specified, the function returns the error made by the
#' fitted som on the corresponding data. The representation of the new data
#' depends on the actual SOM.
#' @author Fabrice Rossi
#' @seealso [error.quantisation()],
#' [som.tunecontrol()],[error.kaskilagus.somnum()] for
#' numerical SOM and [error.kaskilagus.relationalsom()] for
#' relational SOM
#' @references Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps,
#' in: C. von der Malsburg, W. von Seelen, J. Vorbrüggen, B. Sendhoff (eds.),
#' Proceedings of International Conference on Artificial Neural Networks
#' (ICANN'96, Bochum, Germany), vol. 1112 of Lecture Notes in Computer Science,
#' Springer, pp. 809--814.
#' @keywords cluster
#' @export
error.kaskilagus <- function(som,newdata,...) {
    UseMethod("error.kaskilagus")
}

## in umatrix.R
protoDist <- function(som,i,j,k,l,check) {
    UseMethod("protoDist")
}

## in som.R (slow-versions.R), relational.R (slow-relational.R) and kernel.R



#' Initialise the prototypes of a SOM with PCA
#' 
#' Initialise the prototypes of a Self-Organising Map with Principal Component
#' Analysis or a related method (e.g., classical multidimensional scaling for a
#' dissimilarity matrix).
#' 
#' 
#' @param data the data to which the SOM will be fitted. This can be, e.g., a
#' matrix or data frame of observations (which should be scaled), or a distance
#' matrix
#' @param somgrid a `somgrid` object
#' @param \dots additional parameters to be passed to methods
#' @return A list with at least a component `prototypes` containing
#' initial prototypes. Different implementations of the function provide other
#' components, in particular the results of the PCA or the related method used
#' to compute the prototypes.
#' @author Fabrice Rossi
#' @seealso [sominit.pca.default()] and
#' [sominit.pca.dist()] for implementations, and
#' [sominit.random()] for an alternative.
#' @keywords cluster
#' @export
sominit.pca <- function(data,somgrid,...) {
    UseMethod("sominit.pca")
}



#' Initialise the prototypes of a SOM via some random sample
#' 
#' Initialise the prototypes of a Self-Organising Map by choosing randomly some
#' subset of the data, or as centre of mass of the clusters of a random
#' partition of the data, or as uniformly sampled random points in the
#' hypercube spanned by the data.
#' 
#' There are three methods for generating the initial prototypes: \describe{
#' \item{list("\"prototypes\"")}{the standard method proceeds by choosing
#' randomly a subset of the data of the requested size (with repetition if the
#' grid size is larger than the data size). If the `weights` parameter is
#' given, the probability of choosing a data point is proportionnal to its
#' weight.} \item{list("\"random\"")}{the `"random"` method generate
#' prototypes randomly and uniformly in the hypercube spanned by the data for
#' standard Euclidean data. For dissimilarity data or for the Kernel data, the
#' method generates prototypes via random convex combinations of the data
#' points. In the Euclidean case, the optional `weights` are not taken
#' into account as they do not modify the definition of the span of the data.
#' In the dissimilarity/kernel case, `weights` are used to define the
#' prior importance of each observation in the random convex conbinations: if
#' the first observation has weight 2 while the second has weight 1, then in
#' average, the coefficient of the first observation in random convex
#' combinations will be twice the one of the second observation.  }
#' \item{list("\"cluster\"")}{the clustering initialisation method build a
#' random partition the data into balanced clusters and uses as initial
#' prototypes the centre of mass of those clusters. The optional `weights`
#' are taken into account for balancing the clusters: the algorithm produces
#' random clusters with approximate identical total weights.} }
#' 
#' @param data the data to which the SOM will be fitted. This can be, e.g., a
#' matrix or data frame of observations (which should be scaled), a distance
#' matrix or a kernel matrix
#' @param somgrid a `somgrid` object
#' @param method the initialisation method (see details)
#' @param weights optional weights for the data points
#' @param \dots additional parameters
#' @return A matrix containing appropriate initial prototypes. It should be
#' compatible with the SOM prior structure (i.e., it should have as many rows
#' as the size of the grid) and with the data.
#' @author Fabrice Rossi
#' @seealso [sominit.pca()] for a PCA based initialisation.
#' @keywords cluster
#' @examples
#' 
#' X <- cbind(rnorm(500),rnorm(500))
#' 
#' sg <- somgrid(xdim=7,ydim=7,topo="rect")
#' 
#' proto <- sominit.random(X,sg)
#' 
#' plot(X,pch="+",col="red",xlim=range(X[,1],proto[,1]),
#'      ylim=range(X[,2],proto[,2]))
#' points(proto,pch=20)
#' 
#' 
#' @export
sominit.random <- function(data,somgrid,method=c("prototypes","random","cluster"),...) {
    UseMethod("sominit.random")
}



#' Generic Self-Organising Map fitting function
#' 
#' Generic function for fitting a Self-Organising Map to some data, using a
#' batch algorithm.
#' 
#' In yasomi, the `batchsom` generic function is implemented by three
#' methods which provide Self-Organising Map fitting for three distinct data
#' representation: \itemize{ \item the default implementation
#' [batchsom.default()] is used when the dataset `data` is given
#' by a matrix or a data frame: it provides a standard batch SOM
#' implementation; \item for a dataset given by all the pairwise
#' dissimilarities between the observations (`data` is an object of class
#' `"dist"` from the `proxy` package), the method
#' [batchsom.dist()] implements the *relational* Self-Organising
#' Map algorithm. It is based on prototypes represented by virtual linear
#' combination of the original data points; \item when the dataset is given as
#' a kernel matrix (`data` is an object of class `"kernelmatrix"`,
#' see [as.kernelmatrix()]), the method
#' [batchsom.kernelmatrix()] implements the batch *kernel*
#' Self-Organising Map algorithm. In this case, it is assumed that `data`
#' contains all pairwise evaluation of a positive semi-definite kernel function
#' and a batch SOM is performed (implicitly) in the kernel induced feature
#' space.  } If the initial value of `prototypes` is not provided, it is
#' obtained by a call to an initialisation method specified via the `init`
#' parameter (of character type). All `batchsom` methods accept the
#' `"random"` value for `init` (see [sominit.random()] for
#' the corresponding generic random initialisation method) as well as the
#' `"pca"` value which covers ordered initialisation methods inspired by
#' principal component analysis in the standard vector case (see
#' [sominit.pca()] for the corresponding generic method).
#' 
#' @param data the data to which the SOM will be fitted. Acceptable data type
#' depend on the available methods, see details
#' @param somgrid an object of class `"som_grid"` that specifies the prior
#' structure of the Self-Organising Map: see [somgrid()]
#' @param init the initialisation method (defaults to `"pca"`, see
#' details)
#' @param prototypes Initial values for the prototypes (the exact
#' representation of the prototypes depends on the data type). If missing,
#' initial prototypes are chosen via the method specified by the `init`
#' parameter (see details)
#' @param weights optional weights for the data points
#' @param mode annealing mode: \describe{ \item{list("\"continuous\"")}{this is
#' the standard annealing strategy for SOM: the influence of neighbours changes
#' at each epoch of the algorithm, from `max.radius` to `min.radius`
#' in exactly `step` steps.}\item{ (default)}{this is the standard
#' annealing strategy for SOM: the influence of neighbours changes at each
#' epoch of the algorithm, from `max.radius` to `min.radius` in
#' exactly `step` steps.} \item{list("\"stepwise\"")}{in this strategy,
#' the algorithm performs several epochs (a maximum of `max.iter`) for
#' each of the `step` radii (from `max.radius` to `min.radius`).
#' The algorithm changes the neighbours influence only when the classification
#' remains stable from one epoch to another. The `max.iter` parameter
#' provides a safeguard against cycling behaviours.} }
#' @param min.radius the minimum neighbourhood influence radius. If missing,
#' the value might depend on the one of `kernel` but ensures in practice a
#' local learning only (currently defaults to one)
#' @param max.radius the maximal neighbourhood influence radius. If missing two
#' third of the prior structure diameter plus one
#' @param steps the number of radii to use during annealing
#' @param decrease the radii generating formula (`"power"` or
#' `"linear"`), i.e., the way the `steps` radii are generated from
#' the extremal values given by `min.radius` and `max.radius`
#' @param max.iter maximal number of epochs for one radius in the
#' `"stepwise"` annealing mode (defaults to 75)
#' @param kernel the kernel used to transform distances in the prior structure
#' into influence coefficients
#' @param normalised switch for normalising the neighbouring interactions. Has
#' no influence with the `"single"` assignment method
#' @param assignment the assignment method used to compute the best matching
#' unit (BMU) of an observation during training: \describe{
#' \item{list("\"single\"")}{this is the standard BMU calculation approach in
#' which the best unit for an observation is the one of the closest prototype
#' of this observation }\item{ (default)}{this is the standard BMU calculation
#' approach in which the best unit for an observation is the one of the closest
#' prototype of this observation } \item{list("\"heskes\"")}{Tom Heskes'
#' variant for the BMU in which a weighted fit of all the prototypes to an
#' observation is used to compute the best unit. The rationale is that the
#' BMU's prototype and its neighbouring units' prototypes must be close to the
#' observation.} }
#' @param cut minimal value below wich neighbouring interactions are not take
#' into account
#' @param verbose switch for tracing the fitting process
#' @param keepdata if `TRUE`, the original data are returned as part of
#' the result object
#' @param \dots additional arguments to be passed to methods
#' @return An object of class `"som"`, a list with components including
#' \item{somgrid}{as in the arguments to `batchsom`} \item{prototypes}{a
#' representation of the prototypes that depends on the actual method}
#' \item{classif}{a vector of integer indicating to which unit each observation
#' has been assigned} \item{errors}{a vector containing the evolution of the
#' quantisation error during the fitting process} \item{control}{a list
#' containing all the parameters used to fit the SOM} \item{data}{the original
#' data if the function is called with `keepdata = TRUE`}
#' \item{weights}{the weights of the data points if the function is called with
#' `keepdata = TRUE` and if the `weights` is given} The list will
#' generally contain additional components specific to each implementation. The
#' returned object will also generally have another class more specific than
#' `"som"`.
#' @author Fabrice Rossi
#' @seealso See [sominit.pca()] and [sominit.random()] for
#' some control on the initial configuration of the prototypes,
#' [som.tune()] for the optimisation of some magic parameters (such
#' as the radii), [umatrix()] and [distance.grid()] for
#' visual analysis of the distances between the prototypes.
#' @keywords cluster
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



#' Turn a standard matrix into a Kernel matrix
#' 
#' This function simply adds the `"kernelmatrix"` class to a standard
#' matrix for subsequent use for a Kernel Self-Organising Map. Optionally
#' performs some sanity check on the matrix to verify that it represents a non
#' negative kernel matrix.
#' 
#' The current version of the function only checks for symmetry of the
#' `data`. Future versions will provide optional non negativity tests.
#' 
#' @param data an object of class `"matrix"`
#' @param \dots not used
#' @return An object of class `"kernelmatrix"` which is in fact a matrix.
#' @author Fabrice Rossi
#' @seealso See [batchsom.kernelmatrix()] for the main use of Kernel
#' matrices
#' @keywords cluster
#' @examples
#' 
#' ## the linear kernel applied to the Iris dataset
#' data(iris)
#' # scaling and kernel computation
#' data <- as.kernelmatrix(tcrossprod(scale(iris[1:4])))
#' 
#' @export
as.kernelmatrix <- function(data,...) {
    UseMethod("as.kernelmatrix")
}


## in annealing.R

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



#' Generic K-means Clustering
#' 
#' Generic function to perform K-means clustering on some data.
#' 
#' In yasomi, the `batchkmeans` generic function is implemented by two
#' methods which provide K-means for two distinct data representation:
#' \itemize{ \item the default implementation [batchkmeans.default()]
#' is used when the dataset `data` is given by a matrix or a data frame:
#' it provides a standard (batch) K-means implementation; \item when the
#' dataset is given as a kernel matrix (`data` is an object of class
#' `"kernelmatrix"`, see [as.kernelmatrix()]), the method
#' [batchkmeans.kernelmatrix()] implements the (batch) *kernel*
#' K-means algorithm. In this case, it is assumed that `data` contains all
#' pairwise evaluation of a positive semi-definite kernel function and a batch
#' K-means clustering is performed (implicitly) in the kernel induced feature
#' space. } If the initial value of `prototypes` is not provided, it is
#' obtained by one of the following method specified by the `init`
#' parameter: \describe{ \item{list("\"prototypes\"")}{the standard method
#' proceeds by choosing randomly a subset of the data of the requested size
#' (with repetition if the grid size is larger than the data size). If the
#' `weights` parameter is given, the probability of choosing a data point
#' is proportionnal to its weight.} \item{list("\"random\"")}{the
#' `"random"` method generate prototypes randomly and uniformly in the
#' hypercube spanned by the data for standard Euclidean data. For dissimilarity
#' data or for the Kernel data, the method generates prototypes via random
#' convex combinations of the data points. In all cases, the optional
#' `weights` are not taken into account by this method.}
#' \item{list("\"cluster\"")}{the clustering initialisation method build a
#' random partition the data into balanced clusters and uses as initial
#' prototypes the centre of mass of those clusters. The optional `weights`
#' are not taken into account for balancing the clusters.} }
#' 
#' @param data the data to cluster. Acceptable data type depend on the
#' available methods, see details
#' @param ncenters the number of clusters
#' @param init the initialisation method (see details)
#' @param prototypes Initial values for the prototypes (the exact
#' representation of the prototypes depends on the data type). If missing,
#' initial prototypes are chosen via the method specified by the `init`
#' parameter (see details)
#' @param weights optional weights for the data points
#' @param max.iter maximal number of iterations of the algorithm
#' @param verbose switch for tracing the clustering process
#' @param keepdata if `TRUE`, the original data are returned as part of
#' the result object
#' @param \dots additional arguments to be passed to methods
#' @return An object of class `"batchkmeans"`, a list with components
#' including \item{prototypes}{a representation of the prototypes that depends
#' on the actual method} \item{classif}{a vector of integer indicating to which
#' cluster each observation has been assigned} \item{errors}{a vector
#' containing the evolution of the quantisation error during the fitting
#' process} \item{data}{the original data if the function is called with
#' `keepdata = TRUE`} \item{weights}{the weights of the data points if the
#' function is called with `keepdata = TRUE` and if the `weights` is
#' given} The list will generally contain additional components specific to
#' each implementation. The returned object will also generally have another
#' class more specific than `"batchkmeans"`.
#' @author Fabrice Rossi
#' @seealso See [batchsom()] for Self-Oganising Map which provides
#' both clustering and visualisation.
#' @keywords cluster
#' @export
batchkmeans <- function(data,ncenters,
                        init=c("prototypes","random","cluster"),
                        prototypes,weights,max.iter,
                        verbose=FALSE,keepdata=TRUE,...) {
    UseMethod("batchkmeans")
}
