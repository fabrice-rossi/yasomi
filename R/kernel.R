#' @rdname as.kernelmatrix
#' @export
as.kernelmatrix.matrix <- function(data,...) {
### FIXME: check for positivity
    if(!is.matrix(data) || !is.numeric(data)) {
        cli::cli_abort(c("{.arg data} must be a numeric matrix",
                         "x" = "{.arg data} is {.obj_type_friendly {data}}."))
    }
    if(!isSymmetric(unclass(data))) {
        cli::cli_abort("{.arg data} must be a symmetric matrix")
    }
    class(data) <- c("kernelmatrix",class(data))
    data
}

#' @rdname as.kernelmatrix
#' @export
as.kernelmatrix.dist <- function(data,...) {
### FIXME: check for positivity
    result <- -0.5*double.centering(as.matrix(data^2,diag=0))
    class(result) <- c("kernelmatrix",class(result))
    result
}

#' @rdname as.kernelmatrix
#' @method as.dist kernelmatrix
#' @export
as.dist.kernelmatrix <- function(x,FUN=NULL) {
    predist <- sweep(-2*x,1,diag(x),"+")
    predist <- sweep(predist,2,diag(x),"+")
    class(predist) <- c("matrix")
    as.dist(sqrt(predist))
}



#' Map new data to a fitted kernel self-organising map
#'
#' Computes the best matching unit of new observations in a self-organising
#' map fitted to a kernel matrix.
#'
#' `newdata` holds the values of the kernel between the data used to fit the
#' map and the new observations: `newdata[i, j]` is \eqn{K(x_i, y_j)}, where
#' \eqn{x_i} is the i-th training observation and \eqn{y_j} the j-th new
#' observation. The squared norms of the new observations in the feature
#' space, \eqn{K(y_j, y_j)}, are also needed, in `newdatanorms`, to compute
#' the quantisation error.
#'
#' @param object a fitted map, an object of class `"kernelsom"`.
#' @param newdata the kernel values between the training data (in rows) and
#'   the new observations (in columns), a matrix (see Details).
#' @param newdatanorms the squared norms of the new observations in the
#'   feature space (see Details).
#' @param with.secondwinner whether the second best matching unit of each
#'   observation is also computed.
#' @param ... not used.
#' @returns A list with components
#'
#'   - `classif`: the index of the best matching unit of each observation;
#'   - `error`: the quantisation error of the map on the new observations
#'     (see [error.quantisation.kernelsom()]);
#'   - `distances`: the matrix of the squared distances in the feature space
#'     between the prototypes and the new observations (some values can be
#'     negative when the kernel is not positive semi-definite);
#'   - `winners`: when `with.secondwinner` is `TRUE`, a two-column matrix
#'     with the indices of the best and second best matching units of each
#'     observation.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#'
#' # fit the SOM on part of the data, with the linear kernel
#' train <- sample(nrow(X), 100)
#' K <- as.kernelmatrix(tcrossprod(X[train, ]))
#' sg <- somgrid(xdim = 5, ydim = 5, topo = "hex")
#' som <- batchsom(K, sg)
#'
#' # map the remaining data
#' results <- predict(
#'   som, tcrossprod(X[train, ], X[-train, ]),
#'   rowSums(X[-train, ]^2)
#' )
#' error.quantisation(som)
#' results$error
#' @export
predict.kernelsom <- function(object,newdata,newdatanorms,with.secondwinner=FALSE,...) {
    check_dimension(newdata,ncol(object$prototypes),
                    "one row per observation used to fit {.arg object}")
    if(length(newdatanorms)!=ncol(newdata)) {
        cli::cli_abort(
            c("{.arg newdatanorms} must have one value per new observation (column of {.arg newdata})",
              "x" = "{.arg newdatanorms} has length {.val {length(newdatanorms)}},
                     expected {.val {ncol(newdata)}}."),
            class = "yasomi_error_dimension")
    }
    nKp <- object$prototypes%*%newdata
    distances <- t(sweep(sweep(-2*nKp,1,object$pnorms,"+"),2,newdatanorms,"+"))
    if(with.secondwinner) {
### FIXME: very suboptimal
        ordered <- apply(distances,1,order)
        winners <- t(ordered[1:2,])
        bmu <- winners[,1]
    } else {
        bmu <- apply(distances,1,which.min)
    }
    error <- mean(relational.keeppositive(distances[cbind(1:length(bmu),bmu)]))
    if(with.secondwinner) {
        list(classif=bmu,error=error,distances=distances,winners=winners)
    } else {
        list(classif=bmu,error=error,distances=distances)
    }
}

#' Best and second best matching units of kernel data
#'
#' @param prototypes the matrix of the coefficients of the prototypes, one
#'   prototype per row.
#' @param K the kernel matrix.
#' @returns A list with components `clusters`, the best matching unit of each
#'   observation, `error`, the squared distance in the feature space between
#'   each observation and the prototype of its best matching unit, `pnorms`,
#'   the squared norms of the prototypes, and `winners`, a two-column matrix
#'   with the best and second best matching units of each observation.
#' @noRd
kernelsomsecondbmu <- function(prototypes,K) {
    Kp <- tcrossprod(K,prototypes)
    pnorms <- double(nrow(prototypes))
    for(i in 1:length(pnorms)) {
        pnorms[i] <- c(prototypes[i,]%*%Kp[,i])
    }
    predistances <- sweep(-2*Kp,2,pnorms,"+")
### FIXME: very suboptimal
    ordered <- apply(predistances,1,order)
    winners <- t(ordered[1:2,])
    bmu <- winners[,1]
    error <- predistances[cbind(1:length(bmu),bmu)]+diag(K)
    list(clusters=bmu,error=error,pnorms=pnorms,winners=winners)
}

#' Best matching units of the next kernel prototypes
#'
#' The kernel version of `fastRelationalBMU.R()`: computes the best matching
#' units of the observations for the prototypes defined by the batch update
#' of a kernel SOM from a cluster assignment, from partial sums of the kernel
#' matrix over the clusters. `weightedFastKernelsombmu()` weights the
#' observations.
#'
#' @param cluster the current cluster of each observation.
#' @param nclust the number of units.
#' @param K the kernel matrix.
#' @param nv the square matrix of the neighbourhood influences (see
#'   `neighborhood()`).
#' @param weights the weights of the observations.
#' @returns A list with components `clusters`, the new best matching units,
#'   `error`, the (weighted) mean of the squared distances in the feature
#'   space between the observations and the prototypes of their best matching
#'   units, `Kp`, the inner products between the observations (rows) and the
#'   prototypes (columns), and `pnorms`, the squared norms of the prototypes.
#' @noRd
fastKernelsombmu <- function(cluster,nclust,K,nv) {
    ps <- partialSums(cluster,nclust,K)
    csize <- table(factor(cluster,levels=1:nclust))
    normed <- nv%*%csize
    nvnormed <- sweep(nv,1,normed,"/")
    innerProducts <- nvnormed%*%ps$ps
    interm <- tcrossprod(ps$bips,nvnormed)
    pnorms <- double(nclust)
    for(i in 1:nclust) {
        pnorms[i] <- c(nvnormed[i,]%*%interm[,i])
    }
    predistances <- sweep(-2*innerProducts,1,pnorms,"+")
    bmu <- apply(predistances,2,which.min)
    error <- mean(predistances[cbind(bmu,1:length(bmu))]+diag(K))
    list(clusters=bmu,error=error,Kp=t(innerProducts),pnorms=pnorms)
}

#' @rdname fastKernelsombmu
#' @noRd
weightedFastKernelsombmu <- function(cluster,nclust,K,nv,weights) {
    ps <- weightedPartialSums(cluster,nclust,K,weights)
    csize <- tapply(weights,factor(cluster,levels=1:nclust),sum)
    csize[is.na(csize)] <- 0
    normed <- nv%*%csize
    nvnormed <- sweep(nv,1,normed,"/")
    innerProducts <- nvnormed%*%ps$ps
    interm <- tcrossprod(ps$bips,nvnormed)
    pnorms <- double(nclust)
    for(i in 1:nclust) {
        pnorms[i] <- c(nvnormed[i,]%*%interm[,i])
    }
    predistances <- sweep(-2*innerProducts,1,pnorms,"+")
    bmu <- apply(predistances,2,which.min)
    error <- sum(weights*(predistances[cbind(bmu,1:length(bmu))]+diag(K)))/sum(weights)
    list(clusters=bmu,error=error,Kp=t(innerProducts),pnorms=pnorms)
}


#' Kernel SOM training loops
#'
#' `fastKernelsom.lowlevel.R()` runs the `"stepwise"` annealing mode and
#' `fastKernelsom.lowlevelcontinuous.R()` the `"continuous"` mode, with the
#' partial sums of `fastKernelsombmu()`.
#'
#' @param somgrid the prior structure, with its `dist` component.
#' @param K the kernel matrix.
#' @param prototypes the matrix of the coefficients of the initial
#'   prototypes.
#' @param weights optional weights of the observations.
#' @param control the training parameters given by `batchsom_control()`,
#'   with the kernel function (`kernel.fun`, see `kernel.gaussian()`).
#' @param verbose whether to report the progress of the training.
#' @returns A fitted map of class `"kernelsom"` and `"som"` with components
#'   `somgrid`, `prototypes`, `classif`, `errors`, `Kp`, the inner products
#'   between the observations and the prototypes, and `pnorms`, the squared
#'   norms of the prototypes.
#' @noRd
fastKernelsom.lowlevel.R <- function(somgrid,K,prototypes,weights,control,
                                     verbose) {
    oldClassif <- rep(NA,nrow(K))
    errors <- vector("list",length(control$radii))
    ## a round of initialisation is needed
    nv <- neighborhood(somgrid,control$radii[1],control$kernel.fun,normalised=control$normalised)
    bmus <- kernelsombmu(prototypes,K,weights)
    classif <- bmus$clusters
    errors[[1]] <- bmus$error
    if(verbose) {
        print(paste(1,1,bmus$error))
    }
    for(i in 1:length(control$radii)) {
        if(i==1) {
            iterations <- 2:control$max.iter
        } else {
            iterations <- 1:control$max.iter
        }
        for(j in iterations) {
            ## assignment
            if(control$assignment == "single") {
                if(is.null(weights)) {
                    bmus <-  fastKernelsombmu(classif,somgrid$size,K,nv)
                } else {
                    bmus <-  weightedFastKernelsombmu(classif,somgrid$size,K,nv,weights)
                }
            } else {
                abort_assignment(control$assignment,"kernel data")
            }
            nclassif <- bmus$clusters
            noChange <- identical(classif,nclassif)
            hasLoop <- identical(oldClassif,nclassif)
            oldClassif <- classif
            classif <- nclassif
            error <- bmus$error
            if(verbose) {
                print(paste(i,j,error))
            }
            errors[[i]] <- c(errors[[i]],error)
            ## there is no representation phase!
            if(noChange | hasLoop | j==control$max.iter) {
                if(verbose) {
                    if(noChange) {
                        print(paste("radius:",control$radii[i],"iteration",j,
                                    "is stable, decreasing radius"))
                    } else {
                        print(paste("radius:",control$radii[i],"iteration",j,
                                    "oscillation detected, decreasing radius"))
                    }
                }
                if(i==length(control$radii)) {
                    ## the fitting is done
                    break;
                }
                ## preparing the loop with the next radius
                nv <- neighborhood(somgrid,control$radii[i+1],
                                   control$kernel.fun,
                                   normalised=control$normalised)
            }
            ## break the loop if the partition is stable or when we have
            ## an oscillating behaviour
            if(noChange || hasLoop) {
                break;
            }
        }
        if(!noChange && verbose) {
            print(paste("warning: can't reach a stable configuration with radius",i))
        }
    }
    if(!noChange) {
        ## final assignment
        if(is.null(weights)) {
            bmus <-  fastKernelsombmu(classif,somgrid$size,K,nv)
        } else {
            bmus <-  weightedFastKernelsombmu(classif,somgrid$size,K,nv,weights)
        }
        classif <- bmus$clusters
        errors[[length(control$radii)]] <- c(errors[[length(control$radii)]],bmus$error)
    }
    ## for latter use
### FIXME: shouldn't that be moved before the last assignment?
    if(is.null(weights)) {
        nvcl <- nv[,classif]
    } else {
        nvcl <- sweep(nv[,classif],2,weights,"*")
    }
    normed <- rowSums(nvcl)
    prototypes <- sweep(nvcl,1,normed,"/")
    Kp <- tcrossprod(K,prototypes)
    pnorms <- double(nrow(prototypes))
    for(i in 1:length(pnorms)) {
        pnorms[i] <- c(prototypes[i,]%*%Kp[,i])
    }
    res <- list(somgrid=somgrid,prototypes=prototypes,classif=classif,
                errors=unlist(errors),Kp=Kp,pnorms=pnorms)
    class(res) <- c("kernelsom","som")
    res
}

#' @rdname fastKernelsom.lowlevel.R
#' @noRd
fastKernelsom.lowlevelcontinuous.R <-
    function(somgrid,K,prototypes,weights,control,verbose) {
    oldClassif <- rep(NA,nrow(K))
    errors <- rep(NA,length(control$radii))
    ## a round of initialisation is needed
    bmus <- kernelsombmu(prototypes,K,weights)
    classif <- bmus$clusters
    errors[1] <- bmus$error
    if(verbose) {
        print(paste(1,bmus$error))
    }
    ## no representation phase is needed
    nv <- neighborhood(somgrid,control$radii[1],control$kernel.fun,normalised=control$normalised)
    for(i in 2:length(control$radii)) {
        ## assignment
        if(control$assignment == "single") {
            if(is.null(weights)) {
                bmus <-  fastKernelsombmu(classif,somgrid$size,K,nv)
            } else {
                bmus <-  weightedFastKernelsombmu(classif,somgrid$size,K,nv,weights)
            }
        } else {
            abort_assignment(control$assignment,"kernel data")
        }
        nclassif <- bmus$clusters
        noChange <- identical(classif,nclassif)
        classif <- nclassif
        errors[i] <- bmus$error
        if(verbose) {
            print(paste(i,errors[i]))
        }
        nv <- neighborhood(somgrid,control$radii[i],
                           control$kernel.fun,
                           normalised=control$normalised)
    }
    ## for latter use
    if(is.null(weights)) {
        nvcl <- nv[,classif]
    } else {
        nvcl <- sweep(nv[,classif],2,weights,"*")
    }
    normed <- rowSums(nvcl)
    prototypes <- sweep(nvcl,1,normed,"/")
    Kp <- tcrossprod(K,prototypes)
    pnorms <- double(nrow(prototypes))
    for(i in 1:length(pnorms)) {
        pnorms[i] <- c(prototypes[i,]%*%Kp[,i])
    }
    if(!noChange) {
        ## final assignment
        if(is.null(weights)) {
            bmus <-  fastKernelsombmu(classif,somgrid$size,K,nv)
        } else {
            bmus <-  weightedFastKernelsombmu(classif,somgrid$size,K,nv,weights)
        }
        classif <- bmus$clusters
        errors <- c(errors,bmus$error)
    }
    res <- list(somgrid=somgrid,prototypes=prototypes,classif=classif,
                errors=errors,Kp=Kp,pnorms=pnorms)
    class(res) <- c("kernelsom","som")
    res
}

#' Best matching units of kernel data
#'
#' @param prototypes the matrix of the coefficients of the prototypes, one
#'   prototype per row.
#' @param K the kernel matrix.
#' @param weights optional weights of the observations.
#' @returns A list with components `clusters`, the best matching unit of each
#'   observation, `error`, the (weighted) mean of the squared distances in
#'   the feature space between the observations and the prototypes of their
#'   best matching units, `Kp`, `K %*% t(prototypes)`, and `pnorms`, the
#'   squared norms of the prototypes.
#' @noRd
kernelsombmu <- function(prototypes,K,weights) {
###FIXME: rename and share with kmeans
    Kp <- tcrossprod(K,prototypes)
    pnorms <- double(nrow(prototypes))
    for(i in 1:length(pnorms)) {
        pnorms[i] <- c(prototypes[i,]%*%Kp[,i])
    }
    predistances <- sweep(-2*Kp,2,pnorms,"+")
    bmu <- apply(predistances,1,which.min)
    if(missing(weights) || is.null(weights)) {
        error <- mean(predistances[cbind(1:length(bmu),bmu)]+diag(K))
    } else {
        error <- sum(weights*(predistances[cbind(1:length(bmu),bmu)]+diag(K)))/sum(weights)
    }
    list(clusters=bmu,error=error,Kp=Kp,pnorms=pnorms)
}

#' Kernel SOM training loop (R version)
#'
#' Direct R version of `fastKernelsom.lowlevel.R()`, which computes the
#' distances between the observations and the prototypes from the
#' prototypes rather than from partial sums. Currently unused and untested.
#'
#' @param somgrid the prior structure, with its `dist` component.
#' @param K the kernel matrix.
#' @param prototypes the matrix of the coefficients of the initial
#'   prototypes.
#' @param assignment the assignment rule (`"single"` only).
#' @param radii the radii of the annealing schedule.
#' @param weights optional weights of the observations.
#' @param maxiter the maximum number of epochs for one radius.
#' @param kernel the neighbourhood kernel function (see `kernel.gaussian()`).
#' @param normalised whether the influences are normalised.
#' @param cut the minimal influence taken into account.
#' @param verbose whether to report the progress of the training.
#' @returns As `fastKernelsom.lowlevel.R()`.
#' @noRd
kernelsom.lowlevel.R <- function(somgrid,K,prototypes,
                                 assignment,radii,weights,maxiter,
                                 kernel,normalised,cut,verbose) {
    oldClassif <- rep(NA,nrow(K))
    classif <- rep(NA,nrow(K))
    errors <- vector("list",length(radii))
    if(missing(weights) || is.null(weights)) {
        weights <- rep(1,nrow(K))
    }
    nv <- neighborhood(somgrid,radii[1],kernel,normalised=normalised)
    for(i in 1:length(radii)) {
        for(j in 1:maxiter) {
            ## assignment
            if(assignment == "single") {
                bmus <- kernelsombmu(prototypes,K,weights)
            } else {
                abort_assignment(assignment,"kernel data")
            }
            nclassif <- bmus$clusters
            noChange <- identical(classif,nclassif)
            hasLoop <- identical(oldClassif,nclassif)
            oldClassif <- classif
            classif <- nclassif
            error <- bmus$error
            if(verbose) {
                print(paste(i,j,error))
            }
            errors[[i]] <- c(errors[[i]],error)
            ## there is no representation phase!
            if(noChange | hasLoop | j==maxiter) {
                if(verbose) {
                    if(noChange) {
                        print(paste("radius:",radii[i],"iteration",j,
                                    "is stable, decreasing radius"))
                    } else {
                        print(paste("radius:",radii[i],"iteration",j,
                                    "oscillation detected, decreasing radius"))
                    }
                }
                if(i==length(radii)) {
                    ## the fitting is done
                    break;
                }
                ## preparing the loop with the next radius
                nv <- neighborhood(somgrid,radii[i+1],kernel,
                                   normalised=normalised)
            }
            ## always update the weights
            nvcl <-  sweep(nv[,classif],2,weights,"*")
            normed <- rowSums(nvcl)
            prototypes <- sweep(nvcl,1,normed,"/")
            ## break the loop if the partition is stable or when we have
            ## an oscillating behaviour
            if(noChange || hasLoop) {
                break;
            }
        }
        if(!noChange && verbose) {
            print(paste("warning: can't reach a stable configuration with radius",i))
        }
    }
    if(!noChange) {
        ## final assignment
        bmus <- kernelsombmu(prototypes,K,weights)
        classif <- bmus$clusters
        errors[[length(radii)]] <- c(errors[[length(radii)]],bmus$error)
    }
    ## for latter use
    if(is.null(weights)) {
        nvcl <- nv[,classif]
    } else {
        nvcl <- sweep(nv[,classif],2,weights,"*")
    }
    res <- list(somgrid=somgrid,prototypes=prototypes,classif=classif,
                errors=unlist(errors),Kp=bmus$Kp,pnorms=bmus$pnorms)
    class(res) <- c("kernelsom","som")
    res
}



#' Fit a self-organising map to a kernel matrix
#'
#' The `"kernelmatrix"` method of [batchsom()] fits a batch kernel
#' self-organising map (Boulet et al., 2008): the observations are
#' (implicitly) mapped to the feature space induced by the kernel, in which
#' the map is fitted. The prototypes are linear combinations of the images of
#' the observations, represented by their coefficients.
#'
#' When `prototypes` is missing, they are computed by
#' [sominit.pca.kernelmatrix()] when `init` is `"pca"` (default) and by
#' [sominit.random()] when `init` is `"random"`; the additional arguments
#' `...` are passed to these functions. See [batchsom()] for the annealing
#' schedule and the neighbourhood kernels. Heskes' assignment rule is not
#' implemented for kernel data.
#'
#' @inheritParams batchsom
#' @param data a kernel matrix, an object of class `"kernelmatrix"` (see
#'   [as.kernelmatrix()]).
#' @param prototypes a matrix of initial prototypes, with one row per unit of
#'   the prior structure and one column per observation: each row holds the
#'   coefficients of the prototype as a linear combination of the images of
#'   the observations in the feature space. If missing, they are computed by
#'   the method given by `init`.
#' @param ... additional arguments passed to the initialisation method.
#' @returns A fitted map, an object of class `"kernelsom"` and `"som"`: a
#'   list with the components described in [batchsom()], where `prototypes`
#'   is a matrix holding the coefficients of the prototypes over the
#'   observations (each row sums to one). When `keepdata` is `TRUE`,
#'   `weights` holds the weights of the data points if `weights` is given.
#' @references Boulet, R., Jouve, B., Rossi, F. and Villa, N. (2008) Batch
#'   kernel SOM and related Laplacian methods for social network analysis,
#'   *Neurocomputing*, 71(7--9), 1257--1273.
#' @family SOM fitting
#' @examples
#' K <- as.kernelmatrix(tcrossprod(scale(iris[1:4])))
#' sg <- somgrid(xdim = 7, ydim = 7, topo = "hex")
#'
#' # fit the SOM (random initialisation by clustering)
#' som <- batchsom(K, sg, init = "random", method = "cluster")
#'
#' # and display the u-matrix
#' umatrix(som)
#' @export
batchsom.kernelmatrix <- function(data,somgrid,init=c("pca","random"),
                                  prototypes,
                                  weights,
                                  mode = c("continuous","stepwise"),
                                  min.radius, max.radius, steps,
                                  decrease = c("power", "linear"), max.iter,
                                  kernel = c("gaussian", "linear", "zeroone"),
                                  normalised,
                                  assignment = c("single", "heskes"),
                                  cut = 1e-07,
                                  verbose=FALSE,keepdata=TRUE,...) {
    ## process parameters and perform a few sanity checks
    check_som_grid(somgrid)
    check_flag(verbose)
    check_flag(keepdata)
    the.call <- match.call()
    the.call[[1]] <- batchsom_control
    the.call$error_call <- environment()
    control <- eval(the.call,envir = parent.frame())
    if(control$assignment!="single") {
        abort_assignment(control$assignment,"kernel data")
    }
    control$kernel.fun <- switch(control$kernel,"gaussian"=kernel.gaussian,"linear"=kernel.linear,"zeroone"=kernel.zeroone)
    if(!missing(weights)) {
        check_weights(weights,nrow(data))
    } else {
        weights <- NULL
    }
    if(missing(prototypes)) {
        ## initialisation based on the value of init
        init <- match.arg(init)
        args <- list(...)
        params <- c(list(data=data,somgrid=somgrid,weights=weights),args)
        if(init=="random") {
            prototypes <- do.call("sominit.random",params)
        } else {
            initresults <- do.call("sominit.pca",params)
            prototypes <- initresults$prototypes
        }
    } else {
        check_prototypes(prototypes,somgrid,ncol(data),
                         "one column per observation of {.arg data}")
    }
    ## distances?
    if(is.null(somgrid$dist)) {
        somgrid$dist <- as.matrix(dist(somgrid$pts,method="Euclidean"),diag=0)
    }
    pre <- switch(control$mode,
                  "stepwise"=fastKernelsom.lowlevel.R(somgrid,data,
                  prototypes,weights,control,verbose),
                  "continuous"=fastKernelsom.lowlevelcontinuous.R(somgrid,data,
                  prototypes,weights,control,verbose))
    pre$control <- control
    if(keepdata) {
        pre$data  <- data
        pre$weights <- weights
    }
    pre
}

#' @rdname sominit.random
#' @export
sominit.random.kernelmatrix <- function(data,somgrid,
                                        method=c("prototypes","random","cluster"),weights,...) {
    method <- match.arg(method)
    if(missing(weights)) {
        weights <- NULL
    }
    convex.prototypes.random(data,somgrid$size,method,weights)
}



#' Initialise the prototypes of a kernel SOM with a kernel PCA
#'
#' Initialises the prototypes of a kernel self-organising map with a kernel
#' principal component analysis: the prototypes are regularly positioned,
#' according to the prior structure, in the plane spanned in the feature
#' space by the first two principal components of the images of the data.
#' When the kernel matrix holds the inner products of vectors, this is
#' equivalent to [sominit.pca.default()].
#'
#' The method computes the eigendecomposition of the doubly centred kernel
#' matrix, generates a regular grid in the plane spanned by the first two
#' eigenvectors, and returns the nodes of the grid as linear combinations of
#' the images of the data points.
#'
#' @inheritParams sominit.pca
#' @param data a kernel matrix, an object of class `"kernelmatrix"`.
#' @param ... not used.
#' @returns A list with components
#'
#'   - `prototypes`: a matrix of initial prototypes, one row per unit, whose
#'     rows are the coefficients of the prototypes over the data points;
#'   - `D.c`: the doubly centred kernel matrix;
#'   - `D.eigen`: the eigendecomposition of `D.c`;
#'   - `sdev`: the standard deviations along the two principal axes in the
#'     feature space.
#' @family initialisation methods
#' @examples
#' X <- scale(as.matrix(unique(iris[1:2])))
#' sg <- somgrid(xdim = 7, ydim = 7, topo = "rect")
#' proto <- sominit.pca(as.kernelmatrix(tcrossprod(X)), sg)$prototypes
#'
#' # the prototypes in the data space
#' proto.mapped <- proto %*% X
#' plot(X,
#'   pch = "+", col = "red", xlim = range(X[, 1], proto.mapped[, 1]),
#'   ylim = range(X[, 2], proto.mapped[, 2])
#' )
#' points(proto.mapped, pch = 20)
#' @export
sominit.pca.kernelmatrix <- function(data, somgrid, ...) {
### FIXME: data weights support
    ## we do something very close to MDS and kernel PCA
    ## first double centering
    D.c <- double.centering(data)
    ## then eigenanalysis
    D.eigen <- eigen(D.c,symmetric=T)
    min.eigenvalue <- min(D.eigen$values)
    if(min.eigenvalue < -sqrt(.Machine$double.eps)) {
        cli::cli_warn(
            c("The centred kernel matrix is not positive semi-definite",
              "i" = "Its smallest eigenvalue is {.val {min.eigenvalue}}."),
            class = "yasomi_warning_negative")
    }
    ## normalize (positive eigen values only)
    positive <- D.eigen$values>0
    if(sum(positive)<2) {
        cli::cli_abort(
            c("The centred kernel matrix must have at least two positive
               eigenvalues",
              "x" = "It has {.val {sum(positive)}}."))
    }
    D.eigen$vectors[,positive] <- sweep(D.eigen$vectors[,positive],2,sqrt(D.eigen$values[positive]),"/")
    ## and center
    D.eigen$vectors <- scale(D.eigen$vectors,scale=FALSE)
    ## compute standard deviations
    sdev <- sqrt(D.eigen$values[positive]/nrow(data))

    ## the more detailled axis is assigned to the axis with the largest
    ## standard deviation
    if (somgrid$xdim>=somgrid$ydim) {
        x.ev <- 1
        y.ev <- 2
    } else {
        x.ev <- 2
        y.ev <- 1
    }
    if(somgrid$topo=="hexagonal") {
        xspan <- somgrid$xdim - 1
        if(somgrid$ydim>1) {
            xspan <- xspan+0.5
        }
        x <- seq(from=-2*sdev[x.ev],by=4*sdev[x.ev]/xspan,length.out=somgrid$xdim)
    } else {
        x <- seq(from=-2*sdev[x.ev],to=2*sdev[x.ev],length.out=somgrid$xdim)
    }
    y <- seq(from=2*sdev[y.ev],to=-2*sdev[y.ev],length.out=somgrid$ydim)
    base <- as.matrix(expand.grid(x = x, y = y))
    ## correction for hexagonal grids
    if(somgrid$topo=="hexagonal") {
        base[,1] <- base[,1]+rep(c(0,2*sdev[x.ev]/xspan),each=somgrid$xdim,length.out=nrow(base))
    }
    ## map back the grid to the dissimilarity space
    ## and centers at the same time
    prototypes <- tcrossprod(base,D.eigen$vectors[,c(x.ev,y.ev)])+1/nrow(data)
    list(prototypes=prototypes,D.c=D.c,D.eigen=D.eigen,sdev=sdev)
}

#' @rdname print.som
#' @export
summary.kernelsom <- function(object,...)
{
    cat("\nKernel Self-Organising Map\n\n")
    NextMethod()
}

#' @rdname print.som
#' @export
print.kernelsom <- function(x,...)
{
    cat("\nKernel Self-Organising Map\n\n")
    NextMethod()
}


#' @rdname as.dist.somnum
#' @export
as.matrix.kernelsom <- function(x,...) {
### FIXME: check for negative values?
    predist <- -2*x$prototypes%*%x$Kp
    thedist <- sweep(predist,1,x$pnorms,"+")
    thedist <- sweep(thedist,2,x$pnorms,"+")
    sqrt(thedist)
}



#' @rdname as.dist.somnum
#' @method as.dist kernelsom
#' @export
as.dist.kernelsom <- function(x,FUN=NULL) {
    as.dist(as.matrix(x))
}
