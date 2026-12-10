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
#' @param object a fitted map, an object of class `"som_kernel"`.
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
#'     (see [error.quantisation.som_kernel()]);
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
#' sg <- som_grid(xdim = 5, ydim = 5, topology = "hex")
#' som <- fit(som_model(sg), K)
#'
#' # map the remaining data
#' results <- predict(
#'   som, tcrossprod(X[train, ], X[-train, ]),
#'   rowSums(X[-train, ]^2)
#' )
#' error.quantisation(som)
#' results$error
#' @export
predict.som_kernel <- function(object,newdata,newdatanorms,with.secondwinner=FALSE,...) {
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
    distances <- t(sweep(sweep(-2*nKp,1,object$cache$pnorms,"+"),2,newdatanorms,"+"))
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
#' @param control the training parameters given by `model_control()`.
#' @returns A list with components `prototypes`, `unit`, `trace` (see
#'   `fit.som_model()`) and `cache`, a list with `Kp`, the inner products
#'   between the observations and the prototypes, and `pnorms`, the squared
#'   norms of the prototypes.
#' @noRd
fastKernelsom.lowlevel.R <- function(somgrid,K,prototypes,weights,control) {
    tr <- trace_recorder()
    oldClassif <- rep(NA,nrow(K))
    ## a round of initialisation is needed
    nv <- neighborhood(somgrid,control$radii[1],control$kernel.fun,normalised=control$normalised)
    bmus <- kernelsombmu(prototypes,K,weights)
    classif <- bmus$clusters
    tr$add(1,control$radii[1],1,bmus$error,FALSE)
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
            tr$add(i,control$radii[i],j,error,noChange,hasLoop)
            ## there is no representation phase!
            if(noChange | hasLoop | j==control$max.iter) {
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
    }
    if(!noChange) {
        ## final assignment
        if(is.null(weights)) {
            bmus <-  fastKernelsombmu(classif,somgrid$size,K,nv)
        } else {
            bmus <-  weightedFastKernelsombmu(classif,somgrid$size,K,nv,weights)
        }
        classif <- bmus$clusters
        tr$add(length(control$radii),control$radii[length(control$radii)],NA,bmus$error,FALSE)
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
    list(prototypes=prototypes,unit=classif,trace=tr$get(),
         cache=list(Kp=Kp,pnorms=pnorms))
}

#' @rdname fastKernelsom.lowlevel.R
#' @noRd
fastKernelsom.lowlevelcontinuous.R <-
    function(somgrid,K,prototypes,weights,control) {
    tr <- trace_recorder()
    oldClassif <- rep(NA,nrow(K))
    ## a round of initialisation is needed
    bmus <- kernelsombmu(prototypes,K,weights)
    classif <- bmus$clusters
    tr$add(1,control$radii[1],1,bmus$error,FALSE)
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
        tr$add(i,control$radii[i],1,bmus$error,noChange)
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
        tr$add(length(control$radii),control$radii[length(control$radii)],NA,bmus$error,FALSE)
    }
    list(prototypes=prototypes,unit=classif,trace=tr$get(),
         cache=list(Kp=Kp,pnorms=pnorms))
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
#' @returns As `fastKernelsom.lowlevel.R()`.
#' @noRd
kernelsom.lowlevel.R <- function(somgrid,K,prototypes,
                                 assignment,radii,weights,maxiter,
                                 kernel,normalised,cut) {
    tr <- trace_recorder()
    oldClassif <- rep(NA,nrow(K))
    classif <- rep(NA,nrow(K))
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
            tr$add(i,radii[i],j,error,noChange,hasLoop)
            ## there is no representation phase!
            if(noChange | hasLoop | j==maxiter) {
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
    }
    if(!noChange) {
        ## final assignment
        bmus <- kernelsombmu(prototypes,K,weights)
        classif <- bmus$clusters
        tr$add(length(radii),radii[length(radii)],NA,bmus$error,FALSE)
    }
    list(prototypes=prototypes,unit=classif,trace=tr$get(),
         cache=list(Kp=bmus$Kp,pnorms=bmus$pnorms))
}



#' @rdname fit_som
#' @noRd
#' @export
fit_som.kernelmatrix <- function(data,model,weights,keep_data,verbose,call) {
    if(model$assignment!="single") {
        abort_assignment(model$assignment,"kernel data",call=call)
    }
    control <- model_control(model)
    prototypes <- compute_init(model$init,data,model$grid,weights,
                               call=call)$prototypes
    result <- switch(control$mode,
                     "stepwise"=fastKernelsom.lowlevel.R(model$grid,data,
                         prototypes,weights,control),
                     "continuous"=fastKernelsom.lowlevelcontinuous.R(
                         model$grid,data,prototypes,weights,control))
    if(verbose) {
        report_training(result$trace,model)
    }
    new_som_fit(model,result$prototypes,result$unit,result$trace,
                data=if(keep_data) data,weights=if(keep_data) weights,
                cache=result$cache,class="som_kernel")
}

#' @rdname init_pca.kernelmatrix
#' @noRd
#' @export
init_random.kernelmatrix <- function(data,grid,method,weights) {
    convex.prototypes.random(data,grid$size,method,weights)
}



#' Kernel PCA initialisation of kernel data
#'
#' Computes the eigendecomposition of the doubly centred kernel matrix,
#' generates a regular grid in the plane spanned by the first two
#' eigenvectors, and returns the nodes of the grid as linear combinations of
#' the images of the observations. When the kernel matrix holds the inner
#' products of vectors, this is equivalent to `init_pca.default()`. The
#' weights are not used.
#'
#' @inheritParams init_pca
#' @returns A list with a component `prototypes`, the coefficients of the
#'   prototypes over the observations.
#' @noRd
#' @export
init_pca.kernelmatrix <- function(data, grid, weights) {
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
    if (grid$xdim>=grid$ydim) {
        x.ev <- 1
        y.ev <- 2
    } else {
        x.ev <- 2
        y.ev <- 1
    }
    if(grid$topology=="hexagonal") {
        xspan <- grid$xdim - 1
        if(grid$ydim>1) {
            xspan <- xspan+0.5
        }
        x <- seq(from=-2*sdev[x.ev],by=4*sdev[x.ev]/xspan,length.out=grid$xdim)
    } else {
        x <- seq(from=-2*sdev[x.ev],to=2*sdev[x.ev],length.out=grid$xdim)
    }
    y <- seq(from=2*sdev[y.ev],to=-2*sdev[y.ev],length.out=grid$ydim)
    base <- as.matrix(expand.grid(x = x, y = y))
    ## correction for hexagonal grids
    if(grid$topology=="hexagonal") {
        base[,1] <- base[,1]+rep(c(0,2*sdev[x.ev]/xspan),each=grid$xdim,length.out=nrow(base))
    }
    ## map back the grid to the dissimilarity space
    ## and centers at the same time
    prototypes <- tcrossprod(base,D.eigen$vectors[,c(x.ev,y.ev)])+1/nrow(data)
    list(prototypes=prototypes)
}

#' @rdname as.dist.som_numeric
#' @export
as.matrix.som_kernel <- function(x,...) {
### FIXME: check for negative values?
    predist <- -2*x$prototypes%*%x$cache$Kp
    thedist <- sweep(predist,1,x$cache$pnorms,"+")
    thedist <- sweep(thedist,2,x$cache$pnorms,"+")
    sqrt(thedist)
}



#' @rdname as.dist.som_numeric
#' @method as.dist som_kernel
#' @export
as.dist.som_kernel <- function(x,FUN=NULL) {
    as.dist(as.matrix(x))
}
