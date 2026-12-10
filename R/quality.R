## quantisation error

#' @export
error.quantisation.som <- function(som,newdata,...) {
    ## basic case without newdata
    if(!missing(newdata)) {
        stop("cannot compute the quantisation for new data")
    }
    som$errors[length(som$errors)]
}



#' Quantisation error for a Self-Organising Map fitted on vector data
#' 
#' Compute the quantisation error made by a fitted Self-Organising Map: this is
#' the mean of the Euclidean distance between each observation and the
#' prototype of its best matching unit.
#' 
#' 
#' @param som an object of class `"somnum"`
#' @param newdata an optional matrix or a data frame of observations compatible
#' with the fitted som
#' @param \dots not used
#' @return If `newdata` is not given, the function returns the
#' quantisation error made by the fitted som on the data used to fit it. When
#' `newdata` is specified, the function returns the quantisation error of
#' the fitted som on the corresponding data.
#' @author Fabrice Rossi
#' @seealso [error.kaskilagus.somnum()],
#' [som.tunecontrol()]
#' @keywords cluster
#' @examples
#' 
#' data(iris)
#' # scaling
#' data <- scale(iris[1:4])
#' 
#' # a small hexagonal grid
#' sg <- somgrid(xdim=7,ydim=7,topo="hex")
#' 
#' # fit the SOM
#' som <- batchsom(data,sg)
#' 
#' print(error.quantisation(som))
#' 
#' # a larger grid should in general give a lower quantisation error
#' sg <- somgrid(xdim=12,ydim=12,topo="hex")
#' som <- batchsom(data,sg)
#' print(error.quantisation(som))
#' 
#' @export
error.quantisation.somnum <- function(som,newdata,...) {
    if(missing(newdata)) {
        NextMethod()
    } else {
        newdata <- as.matrix(newdata)
        ## data compatibility is verified in bmu
        bmu(som$prototypes,newdata)$error
    }
}



#' Quantisation error for a Relational Self-Organising Map
#' 
#' Compute the quantisation error made by a fitted Self-Organising Map on
#' dissimilarity data: this is the mean of the dissimilarity between each
#' observation and the prototype of its best matching unit.
#' 
#' 
#' @param som an object of class `"somnum"`
#' @param newdata an optional object of class `"crossdist"` compatible
#' with the fitted som (see details)
#' @param \dots not used
#' @return If `newdata` is not given, the function returns the
#' quantisation error made by the fitted som on the data used to fit it. The
#' dissimilarity between a data point and the prototype of its best matching
#' unit is computed via the relationa formula. Negative values that might occur
#' in this formula are replaced by zero values (a warning is generated during
#' this process).
#' 
#' When `newdata` is specified, the function returns the quantisation
#' error of the fitted som on the corresponding data. The object must be of
#' class `"crossdist"` as returned by [proxy::dist()] and must
#' contain the dissimilarities between the original data (used to fit the SOM)
#' and the new data (for which the quantisation error is to be computed).
#' @author Fabrice Rossi
#' @seealso [error.kaskilagus.relationalsom()],
#' [som.tunecontrol()]
#' @keywords cluster
#' @examples
#' 
#' data(iris)
#' # scaling and dissimilarity computation
#' data <- dist(scale(iris[1:4]))
#' 
#' # a small hexagonal grid
#' sg <- somgrid(xdim=7,ydim=7,topo="hex")
#' 
#' # fit the SOM
#' som <- batchsom(data,sg)
#' 
#' print(error.quantisation(som))
#' 
#' # a larger grid should in general give a lower quantisation error
#' sg <- somgrid(xdim=12,ydim=12,topo="hex")
#' som <- batchsom(data,sg)
#' print(error.quantisation(som))
#' 
#' @export
error.quantisation.relationalsom <- function(som,newdata,...) {
    if(missing(newdata)) {
        NextMethod()
    } else {
        ## data compatibility is verified in predict
        predict(som,newdata)$error
    }
}



#' Quantisation error for a Kernel Self-Organising Map
#' 
#' Compute the quantisation error made by a Self-Organising Map fitted on data
#' mapped in a kernel induced feature space: this is the mean of the distance
#' between each observation and the prototype of its best matching unit,
#' computed in the kernel space.
#' 
#' 
#' @param som an object of class `"somnum"`
#' @param newdata an optional matrix compatible with the fitted som (see
#' details)
#' @param newdatanorms an optional vector containing the squared norm in kernel
#' space of the new data (see details)
#' @param \dots not used
#' @return If `newdata` is not given, the function returns the
#' quantisation error made by the fitted som on the data used to fit it.
#' 
#' When `newdata` is specified, the function returns the quantisation
#' error of the fitted som on the corresponding data.  The `newdata`
#' matrix must contain the values of the kernel used to fit the SOM evaluated
#' between the original data and the new data. More precisely,
#' `newdata[i,j]` contains the value of \eqn{K(x_i,nx_j)}, where \eqn{x_i}
#' is the i-th original data point and \eqn{nx_j} is the j-th new data point.
#' In addition, when `newdata` is specified, then the function needs the
#' value of the squared norm in kernel space of the new data, that is a vector
#' `newdatanorms` such that `newdatanorms[j]` contains
#' \eqn{K(nx_j,nx_j)}.
#' 
#' The distance between a data point and the prototype of its best matching
#' unit is computed in the kernel space. If the kernel used to fit the SOM is
#' not postive, negative values that might occur during the distance
#' computation are replaced by zero values (a warning is generated during this
#' process).
#' @author Fabrice Rossi
#' @seealso [error.kaskilagus.kernelsom()],
#' [som.tunecontrol()]
#' @keywords cluster
#' @examples
#' 
#' data(iris)
#' # scaling and kernel computation
#' data <- as.kernelmatrix(tcrossprod(scale(iris[1:4])))
#' 
#' # a small hexagonal grid
#' sg <- somgrid(xdim=7,ydim=7,topo="hex")
#' 
#' # fit the SOM
#' som <- batchsom(data,sg)
#' 
#' print(error.quantisation(som))
#' 
#' # a larger grid should in general give a lower quantisation error
#' sg <- somgrid(xdim=12,ydim=12,topo="hex")
#' som <- batchsom(data,sg)
#' print(error.quantisation(som))
#' 
#' @export
error.quantisation.kernelsom <- function(som,newdata,newdatanorms,...) {
    if(missing(newdata)) {
        NextMethod()
    } else {
        if(missing(newdatanorms)) {
            stop("cannot compute a full quantisation error without newdata norms")
        }
        predict(som,newdata,newdatanorms)$error
    }
}

## Kasksi and Lagus' error measure



#' Kaski and Lagus' error measure for Self-Organising Maps on vector data
#' 
#' Compute an error measure of a fitted Self-Organising Maps defined by S.
#' Kaski and K. Lagus. For vector data, the error combines for each observation
#' its quantisation error and a graph based distance in the prior structure
#' compute with the Euclidean distance between the prototypes (in the data
#' space).
#' 
#' 
#' @param som an object of class `"somnum"`
#' @param newdata an optional matrix or a data frame of observations
#' @param \dots not used
#' @return If `newdata` is not given, the function returns the error made
#' by the fitted som on the data used to fit it. Those data must have been
#' saved in the som object (this is the default behavior of
#' [batchsom()]). When `newdata` is specified, the function
#' returns the error made by the fitted som on the corresponding data.
#' @author Fabrice Rossi
#' @seealso [error.quantisation.somnum()],
#' [som.tunecontrol()]
#' @references Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps,
#' in: C. von der Malsburg, W. von Seelen, J. Vorbrüggen, B. Sendhoff (eds.),
#' Proceedings of International Conference on Artificial Neural Networks
#' (ICANN'96, Bochum, Germany), vol. 1112 of Lecture Notes in Computer Science,
#' Springer, pp. 809--814.
#' @keywords cluster
#' @examples
#' 
#' data(iris)
#' # scaling
#' data <- scale(iris[1:4])
#' 
#' # a medium hexagonal grid
#' sg <- somgrid(xdim=15,ydim=15,topo="hex")
#' 
#' # choose a good SOM via Kaski and Lagus' error measure
#' st <- som.tune(data,sg,som.tunecontrol(sg,criterion=error.kaskilagus))
#' som <- st$best.som
#' 
#' # and display the prototypes
#' plot(som)
#' 
#' @export
error.kaskilagus.somnum <- function(som,newdata,...) {
    if(missing(newdata)) {
        if(is.null(som$data)) {
            stop("cannot compute the quality measure without saved data or new data")
        }
        pre <- KaskiLagus.somnum(som,som$data)
        sum(som$weights*(pre$quant+pre$path))/sum(som$weights)
    } else {
        pre <- KaskiLagus.somnum(som,newdata)
        mean(pre$quant+pre$path)
    }
}

KaskiLagus.somnum <- function(som,data) {
    data <- as.matrix(data)
    winners <- secondBmu(som$prototypes,data)
    pdist <- as.matrix(prototype.distances(som))
    list(quant=sqrt(rowSums((data-som$prototypes[winners[,1],])^2)),path=pdist[winners])
}



#' Kaski and Lagus' error measure for Relational Self-Organising Maps
#' 
#' Compute an error measure of a fitted Self-Organising Maps defined by S.
#' Kaski and K. Lagus. The relational formula is used both to compute the
#' quantisation error and dissimilarities between prototypes.
#' 
#' 
#' @param som an object of class `"relationalsom"`
#' @param newdata an optional object of class `"crossdist"` compatible
#' with the fitted som (see details)
#' @param \dots not used
#' @return If `newdata` is not given, the function returns the error made
#' by the fitted som on the data used to fit it. The dissimilarity between a
#' data point and the prototype of its best matching unit is computed via the
#' relationa formula. It is also used to compute dissimilarities between
#' prototypes. Negative values that might occur in this formula are replaced by
#' zero values (a warning is generated during this process).
#' 
#' When `newdata` is specified, the function returns the error of the
#' fitted som on the corresponding data. The object must be of class
#' `"crossdist"` as returned by [proxy::dist()] and must contain
#' the dissimilarities between the original data (used to fit the SOM) and the
#' new data (for which the error is to be computed).
#' @author Fabrice Rossi
#' @seealso [error.quantisation()], [som.tunecontrol()]
#' @references Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps,
#' in: C. von der Malsburg, W. von Seelen, J. Vorbrüggen, B. Sendhoff (eds.),
#' Proceedings of International Conference on Artificial Neural Networks
#' (ICANN'96, Bochum, Germany), vol. 1112 of Lecture Notes in Computer Science,
#' Springer, pp. 809--814.
#' @keywords cluster
#' @examples
#' 
#' data(iris)
#' # scaling and dissimilarity computation
#' data <- dist(scale(iris[1:4]))
#' 
#' # a medium hexagonal grid
#' sg <- somgrid(xdim=11,ydim=11,topo="hex")
#' 
#' # random initialisation (leads generally to medium quality results)
#' som <- batchsom(data,sg,init="random")
#' print(paste("Quantisation error:",error.quantisation(som)))
#' print(paste("Kaski and Lagus' error:",error.kaskilagus(som)))
#' 
#' # pca initialisation (leads generally to better results that random initialisation)
#' som <- batchsom(data,sg,init="pca")
#' print(paste("Quantisation error:",error.quantisation(som)))
#' print(paste("Kaski and Lagus' error:",error.kaskilagus(som)))
#' 
#' 
#' @export
error.kaskilagus.relationalsom <- function(som,newdata,...) {
    if(missing(newdata)) {
        pre <- KaskiLagus.relationalsom(som)
        if(is.null(som$weights)) {
            mean(pre$quant+pre$path)
        } else {
            sum(som$weights*(pre$quant+pre$path))/sum(som$weights)
        }
    } else {
        pre <- KaskiLagus.relationalsom(som,newdata)
        mean(pre$quant+pre$path)
    }
}

KaskiLagus.relationalsom <- function(som,newdata) {
    if(missing(newdata)) {
        ## on the original data, we use Dalpha and nf
        second <- relationalsecondbmu.R(som$Dalpha,som$nf)
    } else {
        ## on new data we use predict in extended mode
        second <- predict(som,newdata,with.secondwinner=TRUE)
    }
    pdist <- as.matrix(prototype.distances(som))
    list(quant=sqrt(second$error),path=pdist[second$winners])
}



#' Kaski and Lagus' error measure for Kernel Self-Organising Maps
#' 
#' Compute an error measure of a fitted Kernel Self-Organising Maps defined by
#' S. Kaski and K. Lagus. All the calculation are performed in the kernel
#' induced feature space.
#' 
#' 
#' @param som an object of class `"kernelsom"`
#' @param newdata an optional matrix compatible with the fitted som (see
#' details)
#' @param newdatanorms an optional vector containing the squared norm in kernel
#' space of the new data (see details)
#' @param \dots not used
#' @return If `newdata` is not given, the function returns the error made
#' by the fitted som on the data used to fit it.
#' 
#' When `newdata` is specified, the function returns the error of the
#' fitted som on the corresponding data.  The `newdata` matrix must
#' contain the values of the kernel used to fit the SOM evaluated between the
#' original data and the new data. More precisely, `newdata[i,j]` contains
#' the value of \eqn{K(x_i,nx_j)}, where \eqn{x_i} is the i-th original data
#' point and \eqn{nx_j} is the j-th new data point. In addition, when
#' `newdata` is specified, then the function needs the value of the
#' squared norm in kernel space of the new data, that is a vector
#' `newdatanorms` such that `newdatanorms[j]` contains
#' \eqn{K(nx_j,nx_j)}.
#' 
#' The distance between a data point and the prototype of its best matching
#' unit is computed in the kernel space. If the kernel used to fit the SOM is
#' not postive, negative values that might occur during the distance
#' computation are replaced by zero values (a warning is generated during this
#' process).
#' @author Fabrice Rossi
#' @seealso [error.quantisation()], [som.tunecontrol()]
#' @references Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps,
#' in: C. von der Malsburg, W. von Seelen, J. Vorbrüggen, B. Sendhoff (eds.),
#' Proceedings of International Conference on Artificial Neural Networks
#' (ICANN'96, Bochum, Germany), vol. 1112 of Lecture Notes in Computer Science,
#' Springer, pp. 809--814.
#' @keywords cluster
#' @examples
#' 
#' data(iris)
#' # scaling and kernel computation
#' data <- as.kernelmatrix(tcrossprod(scale(iris[1:4])))
#' 
#' # a medium hexagonal grid
#' sg <- somgrid(xdim=11,ydim=11,topo="hex")
#' 
#' # random initialisation (leads generally to medium quality results)
#' som <- batchsom(data,sg,init="random")
#' print(paste("Quantisation error:",error.quantisation(som)))
#' print(paste("Kaski and Lagus' error:",error.kaskilagus(som)))
#' 
#' # pca initialisation (leads generally to better results that random initialisation)
#' som <- batchsom(data,sg,init="pca")
#' print(paste("Quantisation error:",error.quantisation(som)))
#' print(paste("Kaski and Lagus' error:",error.kaskilagus(som)))
#' 
#' 
#' @export
error.kaskilagus.kernelsom <- function(som,newdata,newdatanorms,...) {
    if(missing(newdata)) {
        pre <- KaskiLagus.kernelsom(som)
        if(is.null(som$weights)) {
            mean(pre$quant+pre$path)
        } else {
            sum(som$weights*(pre$quant+pre$path))/sum(som$weights)
        }
    } else {
        if(missing(newdatanorms)) {
            stop("cannot compute a full quantisation error without newdata norms")
        }
        pre <- KaskiLagus.kernelsom(som,newdata,newdatanorms)
        mean(pre$quant+pre$path)
    }
}

KaskiLagus.kernelsom <- function(som,newdata,newdatanorms) {
    if(missing(newdata)) {
        ## on the original data, we use saved information
        second <- kernelsomsecondbmu(som$prototypes,som$data)
    } else {
        ## on new data we use predict in extended mode
        second <- predict(som,newdata,newdatanorms,with.secondwinner=TRUE)
    }
    pdist <- as.matrix(prototype.distances(som))
    list(quant=sqrt(second$error),path=pdist[second$winners])
}

