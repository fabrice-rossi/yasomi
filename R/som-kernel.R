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

#' @rdname fit_som
#' @noRd
#' @export
fit_som.kernel_matrix <- function(data,model,weights,keep_data,verbose,call) {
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
