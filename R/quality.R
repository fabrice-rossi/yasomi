## quantisation error

#' @rdname error.quantisation
#' @export
error.quantisation.som <- function(som,newdata,...) {
    ## basic case without newdata
    if(!missing(newdata)) {
        cli::cli_abort(
            "{.fn error.quantisation} cannot use new data with a map of class
             {.cls {class(som)}}",
            class = "yasomi_error_unsupported")
    }
    som$errors[length(som$errors)]
}



#' Quantisation error of a self-organising map fitted to vector data
#'
#' Computes the quantisation error of a self-organising map fitted to vector
#' data: the mean of the squared Euclidean distances between each
#' observation and the prototype of its best matching unit (see
#' [error.quantisation()]).
#'
#' @param som a fitted map, an object of class `"somnum"`.
#' @param newdata an optional matrix or data frame of new observations, with
#'   the same variables as the data used to fit the map.
#' @param ... not used.
#' @returns The quantisation error of the map on the data used to fit it if
#'   `newdata` is missing, on `newdata` otherwise.
#' @family quality measures
#' @examples
#' X <- scale(iris[1:4])
#' train <- sample(nrow(X), 100)
#' som <- batchsom(X[train, ], som_grid(xdim = 6, ydim = 6, topology = "hex"))
#' error.quantisation(som)
#' error.quantisation(som, X[-train, ])
#' @export
error.quantisation.somnum <- function(som,newdata,...) {
    if(missing(newdata)) {
        NextMethod()
    } else {
        newdata <- as.matrix(newdata)
        check_dimension(newdata,ncol(som$prototypes),
                        "one column per variable of the map",rows=FALSE)
        bmu(som$prototypes,newdata)$error
    }
}



#' Quantisation error of a relational self-organising map
#'
#' Computes the quantisation error of a self-organising map fitted to
#' dissimilarity data: the mean of the squared dissimilarities, given by the
#' relational formula, between each observation and the prototype of its
#' best matching unit (see [error.quantisation()]).
#'
#' `newdata` holds the dissimilarities between the data used to fit the map
#' (in rows) and the new observations (in columns): an object of class
#' `"crossdist"`, as returned by [proxy::dist()] called with two data sets.
#' The relational formula can give negative squared dissimilarities for new
#' observations: they are replaced by zero, with a warning when they are not
#' negligible.
#'
#' @param som a fitted map, an object of class `"relationalsom"`.
#' @param newdata optional dissimilarities between the training data and new
#'   observations, an object of class `"crossdist"` (see Details).
#' @param ... not used.
#' @returns The quantisation error of the map on the data used to fit it if
#'   `newdata` is missing, on the new observations otherwise.
#' @family quality measures
#' @examples
#' X <- scale(iris[1:4])
#' train <- sample(nrow(X), 100)
#' som <- batchsom(dist(X[train, ]), som_grid(xdim = 6, ydim = 6, topology = "hex"))
#' error.quantisation(som)
#' error.quantisation(som, dist(X[train, ], X[-train, ]))
#' @export
error.quantisation.relationalsom <- function(som,newdata,...) {
    if(missing(newdata)) {
        NextMethod()
    } else {
        ## data compatibility is verified in predict
        predict(som,newdata)$error
    }
}



#' Quantisation error of a kernel self-organising map
#'
#' Computes the quantisation error of a self-organising map fitted to a
#' kernel matrix: the mean of the squared distances, in the feature space of
#' the kernel, between each observation and the prototype of its best
#' matching unit (see [error.quantisation()]).
#'
#' `newdata` holds the values of the kernel between the data used to fit the
#' map and the new observations: `newdata[i, j]` is \eqn{K(x_i, y_j)}, where
#' \eqn{x_i} is the i-th training observation and \eqn{y_j} the j-th new
#' observation; `newdatanorms` holds the squared norms of the new
#' observations in the feature space, \eqn{K(y_j, y_j)}. When the kernel is
#' not positive semi-definite, some squared distances can be negative: they
#' are replaced by zero, with a warning when they are not negligible.
#'
#' @param som a fitted map, an object of class `"kernelsom"`.
#' @param newdata an optional matrix of kernel values between the training
#'   data, in rows, and new observations, in columns (see Details).
#' @param newdatanorms the squared norms of the new observations in the
#'   feature space, required with `newdata` (see Details).
#' @param ... not used.
#' @returns The quantisation error of the map on the data used to fit it if
#'   `newdata` is missing, on the new observations otherwise.
#' @family quality measures
#' @examples
#' X <- scale(iris[1:4])
#' train <- sample(nrow(X), 100)
#' K <- as.kernelmatrix(tcrossprod(X[train, ]))
#' som <- batchsom(K, som_grid(xdim = 6, ydim = 6, topology = "hex"))
#' error.quantisation(som)
#' error.quantisation(
#'   som, tcrossprod(X[train, ], X[-train, ]),
#'   rowSums(X[-train, ]^2)
#' )
#' @export
error.quantisation.kernelsom <- function(som,newdata,newdatanorms,...) {
    if(missing(newdata)) {
        NextMethod()
    } else {
        if(missing(newdatanorms)) {
            abort_newdatanorms()
        }
        predict(som,newdata,newdatanorms)$error
    }
}

## Kasksi and Lagus' error measure



#' Kaski and Lagus' error measure of a self-organising map for vector data
#'
#' Computes the error measure of Kaski and Lagus (1996) for a
#' self-organising map fitted to vector data, with the Euclidean distances
#' between the observations and the prototypes, and between the prototypes
#' (see [error.kaskilagus()]).
#'
#' @inheritParams error.quantisation.somnum
#' @returns The error measure of the map on the data used to fit it if
#'   `newdata` is missing (the data must have been saved in the map, see the
#'   `keepdata` argument of [batchsom()]), on `newdata` otherwise.
#' @references Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps,
#'   in: C. von der Malsburg, W. von Seelen, J. Vorbrüggen and B. Sendhoff
#'   (eds.), *Proceedings of the International Conference on Artificial Neural
#'   Networks (ICANN'96, Bochum, Germany)*, vol. 1112 of Lecture Notes in
#'   Computer Science, Springer, pp. 809--814.
#' @family quality measures
#' @examples
#' X <- scale(iris[1:4])
#' sg <- som_grid(xdim = 8, ydim = 8, topology = "hex")
#'
#' # random initialisation (generally of medium quality)
#' som <- batchsom(X, sg, init = "random")
#' error.quantisation(som)
#' error.kaskilagus(som)
#'
#' # PCA initialisation (generally better)
#' som <- batchsom(X, sg)
#' error.quantisation(som)
#' error.kaskilagus(som)
#' @export
error.kaskilagus.somnum <- function(som,newdata,...) {
    if(missing(newdata)) {
        if(is.null(som$data)) {
            abort_missing_data("Kaski and Lagus' error measure without {.arg newdata}")
        }
        pre <- KaskiLagus.somnum(som,som$data)
        sum(som$weights*(pre$quant+pre$path))/sum(som$weights)
    } else {
        newdata <- as.matrix(newdata)
        check_dimension(newdata,ncol(som$prototypes),
                        "one column per variable of the map",rows=FALSE)
        pre <- KaskiLagus.somnum(som,newdata)
        mean(pre$quant+pre$path)
    }
}

#' Terms of Kaski and Lagus' error measure
#'
#' Computes, for each observation, the two terms of Kaski and Lagus' error
#' measure (see `error.kaskilagus()`), for vector data, dissimilarity data
#' and kernel data.
#'
#' @param som a fitted map of class `"somnum"`, `"relationalsom"` or
#'   `"kernelsom"`.
#' @param data a matrix of observations (vector data).
#' @param newdata optional new data, represented as for `predict()`; the
#'   training data are used when it is missing (relational and kernel maps).
#' @param newdatanorms the squared norms of the new observations in the
#'   feature space (kernel maps).
#' @returns A list with components `quant`, the distance between each
#'   observation and the prototype of its best matching unit, and `path`, the
#'   length of the shortest path between its best and second best matching
#'   units in the graph of the neighbouring prototypes (see
#'   `prototype.distances()`).
#' @noRd
KaskiLagus.somnum <- function(som,data) {
    data <- as.matrix(data)
    winners <- secondBmu(som$prototypes,data)
    pdist <- as.matrix(prototype.distances(som))
    list(quant=sqrt(rowSums((data-som$prototypes[winners[,1],])^2)),path=pdist[winners])
}



#' Kaski and Lagus' error measure of a relational self-organising map
#'
#' Computes the error measure of Kaski and Lagus (1996) for a
#' self-organising map fitted to dissimilarity data (see
#' [error.kaskilagus()]). The relational formula gives both the
#' dissimilarities between the observations and the prototypes and the
#' dissimilarities between the prototypes; negative squared dissimilarities
#' are replaced by zero, with a warning.
#'
#' @inheritParams error.quantisation.relationalsom
#' @returns The error measure of the map on the data used to fit it if
#'   `newdata` is missing, on the new observations otherwise.
#' @references Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps,
#'   in: C. von der Malsburg, W. von Seelen, J. Vorbrüggen and B. Sendhoff
#'   (eds.), *Proceedings of the International Conference on Artificial Neural
#'   Networks (ICANN'96, Bochum, Germany)*, vol. 1112 of Lecture Notes in
#'   Computer Science, Springer, pp. 809--814.
#' @family quality measures
#' @examples
#' D <- dist(scale(iris[1:4]))
#' som <- batchsom(D, som_grid(xdim = 8, ydim = 8, topology = "hex"))
#' error.kaskilagus(som)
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

#' @rdname KaskiLagus.somnum
#' @noRd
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



#' Kaski and Lagus' error measure of a kernel self-organising map
#'
#' Computes the error measure of Kaski and Lagus (1996) for a
#' self-organising map fitted to a kernel matrix (see [error.kaskilagus()]),
#' with distances computed in the feature space of the kernel. Negative
#' squared distances, which can appear when the kernel is not positive
#' semi-definite, are replaced by zero, with a warning.
#'
#' @inheritParams error.quantisation.kernelsom
#' @returns The error measure of the map on the data used to fit it if
#'   `newdata` is missing, on the new observations otherwise.
#' @references Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps,
#'   in: C. von der Malsburg, W. von Seelen, J. Vorbrüggen and B. Sendhoff
#'   (eds.), *Proceedings of the International Conference on Artificial Neural
#'   Networks (ICANN'96, Bochum, Germany)*, vol. 1112 of Lecture Notes in
#'   Computer Science, Springer, pp. 809--814.
#' @family quality measures
#' @examples
#' K <- as.kernelmatrix(tcrossprod(scale(iris[1:4])))
#' som <- batchsom(K, som_grid(xdim = 8, ydim = 8, topology = "hex"))
#' error.kaskilagus(som)
#' @export
error.kaskilagus.kernelsom <- function(som,newdata,newdatanorms,...) {
    if(missing(newdata)) {
        if(is.null(som$data)) {
            abort_missing_data("Kaski and Lagus' error measure without {.arg newdata}")
        }
        pre <- KaskiLagus.kernelsom(som)
        if(is.null(som$weights)) {
            mean(pre$quant+pre$path)
        } else {
            sum(som$weights*(pre$quant+pre$path))/sum(som$weights)
        }
    } else {
        if(missing(newdatanorms)) {
            abort_newdatanorms()
        }
        pre <- KaskiLagus.kernelsom(som,newdata,newdatanorms)
        mean(pre$quant+pre$path)
    }
}

#' @rdname KaskiLagus.somnum
#' @noRd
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

