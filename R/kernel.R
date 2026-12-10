#' @export
as.kernelmatrix.matrix <- function(data,...) {
### FIXME: check for positivity
    if(!is.matrix(data)) {
        stop("'data' is not a matrix")
    }
    if(!isSymmetric(data)) {
        stop("'data' is not symmetric")
    }
    class(data) <- c("kernelmatrix",class(data))
    data
}

#' @export
as.kernelmatrix.dist <- function(data,...) {
### FIXME: check for positivity
    result <- -0.5*double.centering(as.matrix(data^2,diag=0))
    class(result) <- c("kernelmatrix",class(result))
    result
}

#' @method as.dist kernelmatrix
#' @export
as.dist.kernelmatrix <- function(x,FUN=NULL) {
    predist <- sweep(-2*x,1,diag(x),"+")
    predist <- sweep(predist,2,diag(x),"+")
    class(predist) <- c("matrix")
    as.dist(sqrt(predist))
}



#' Map new data to a fitted Kernel Self-Organising Map
#' 
#' Map new data to a fitted Self-Organising Map, i.e., compute the best
#' matching unit for each given observation.
#' 
#' The `newdata` matrix must contain the values of the kernel used to fit
#' the SOM evaluated between the original data and the new data. More
#' precisely, `newdata[i,j]` contains the value of \eqn{K(x_i,nx_j)},
#' where \eqn{x_i} is the i-th original data point and \eqn{nx_j} is the j-th
#' new data point.
#' 
#' While this is not needed to compute the best matching unit, this function
#' requires in addition the value of the squared norm in kernel space of the
#' new data, that is a vector `newdatanorms` such that
#' `newdatanorms[j]` contains \eqn{K(nx_j,nx_j)}.
#' 
#' @param object an object of class `"kernelsom"`
#' @param newdata a matrix compatible with the fitted som (see details)
#' @param newdatanorms a vector containing the squared norm in kernel space of
#' the new data (see details)
#' @param with.secondwinner switch to specify whether the second best matching
#' unit should be computed and returned
#' @param \dots not used
#' @return A list with components \item{classif}{a vector of integer indicating
#' to which unit each observation has been assigned} \item{error}{the
#' quantisation error of the observations by the prototypes of this
#' Self-Organising Map (see [error.quantisation.kernelsom()] for a
#' definition of this value)} \item{rdist}{a matrix of squared dissimilarities
#' between the new data and the prototypes (some values might be negative if
#' the underlying kernel is not positive)} \item{winners}{if
#' `with.secondwinner=TRUE` a two column matrix with a line per
#' observation containing the index of the best matching unit and of the second
#' best matching unit (in this order)}
#' @author Fabrice Rossi
#' @keywords cluster
#' @examples
#' 
#' data(iris)
#' # scaling
#' data <- scale(iris[1:4])
#' 
#' # use only part of the data
#' train <- sample(1:nrow(data),100)
#' data.train <- data[train,]
#' K <- as.kernelmatrix(tcrossprod(data.train))
#' 
#' # a small hexagonal grid
#' sg <- somgrid(xdim=5,ydim=5,topo="hex")
#' 
#' # fit the SOM
#' som <- batchsom(K,sg)
#' 
#' # map remaining data
#' results <- predict(som,tcrossprod(data.train,data[-train,]),
#'                    diag(tcrossprod(data[-train,])))
#' print(paste("Learning quantisation error:",error.quantisation(som)))
#' print(paste("Test quantisation error:",results$error))
#' 
#' @export
predict.kernelsom <- function(object,newdata,newdatanorms,with.secondwinner=FALSE,...) {
    if(nrow(newdata)!=ncol(object$prototypes)) {
        stop("'newdata' and 'object$prototypes' have different dimensions")
    }
    if(length(newdatanorms)!=ncol(newdata)) {
        stop("'newdata' and 'newdatanorms' have incompatible sizes")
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
                stop(paste(control$assignment,"is not implemented for kernel SOM"))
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
            stop(paste(control$assignment,"is not implemented for kernel SOM"))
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
                stop(paste(assignment,"is not implemented for kernel SOM"))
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



#' Fit a Kernel Self-Organising Map to some data
#' 
#' `batchsom.kernelmatrix` is used to fit a Self-Organising Map to some
#' data via an implicit mapping to a kernel induced feature space.
#' 
#' This methods implements the Kernel Self-Organising Map algorithm in the
#' original data are implicitly mapped to a kernel induced feature space. If
#' the initial value of `prototypes` is not provided, it is obtained by a
#' call to a function specified by the `init` parameter. If its value is
#' `"pca"` proprototypes are obtained by a call to
#' [sominit.pca.kernelmatrix()] (this is also the case when
#' `init` is not specified), while [sominit.random.dist()] is
#' called when `init` is `"random"`. In both case, the additional
#' parameters submitted to the method are transmitted to the initialisation
#' method.
#' 
#' @param data the data to which the SOM will be fitted represented by a kernel
#' matrix (an object of class `"kernelmatrix"`, see
#' [as.kernelmatrix()]).
#' @param somgrid an object of class `"som_grid"` that specifies the prior
#' structure of the Self-Organising Map: see [somgrid()]
#' @param prototypes a matrix of initial values for the prototypes. It contains
#' linear coefficients that describe the prototypes as linear combination of
#' the initial data points mapped in the kernel induced feature space. It has
#' therefore one row for each prototype (as specified by the prior structure
#' `somgrid`) and has many columns as data points. If missing chosen via
#' the method specified by the `init` parameter (see details)
#' @param init the initialisation method (see details)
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
#' @param \dots additional arguments to be passed to the initialisation method
#' @return An object of class `"som"` and of class `"kernelsom"`, a
#' list with components including \item{somgrid}{as in the arguments to
#' `batchsom`} \item{prototypes}{a matrix containing the coordinates of
#' the prototypes: each row of the matrix sums to one and contains the
#' coefficients of a linear combination of the original observations in the
#' kernel induced feature space} \item{classif}{a vector of integer indicating
#' to which unit each observation has been assigned} \item{errors}{a vector
#' containing the evolution of the quantisation error during the fitting
#' process} \item{control}{a list containing all the parameters used to fit the
#' SOM} \item{data}{the original data if the function is called with
#' `keepdata = TRUE`} \item{weights}{the weights of the data points if the
#' function is called with `keepdata = TRUE` and if the `weights` is
#' given}
#' @author Fabrice Rossi
#' @seealso See [sominit.pca.kernelmatrix()] and
#' [sominit.random.kernelmatrix()] for some control on the initial
#' configuration of the prototypes, [som.tune()] for the optimisation
#' of some magic parameters (such as the radii), [umatrix()] and
#' [distance.grid()] for visual analysis of the distances between the
#' prototypes.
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
#' # fit the SOM (random initialisation)
#' som <- batchsom(data,sg,init="random",method="cluster")
#' 
#' # and display the umatrix
#' umatrix(som)
#' 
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
    if(!inherits(somgrid,"som_grid")) {
        stop("'somgrid' is not of som_grid class")
    }
    the.call <- match.call()
    if(verbose) {
        print(the.call)
    }
    the.call[[1]] <- batchsom_control
    control <- eval(the.call,envir = parent.frame())
    control$kernel.fun <- switch(control$kernel,"gaussian"=kernel.gaussian,"linear"=kernel.linear,"zeroone"=kernel.zeroone)
    if(!missing(weights)) {
        if(length(weights)!=nrow(data)) {
            stop("'weights' and 'data' have different dimensions")
        }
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
        if(ncol(prototypes)!=ncol(data)) {
            stop("'prototypes' and 'data' have different dimensions")
        }
        if(nrow(prototypes)!=somgrid$size) {
            stop("'prototypes' and 'somgrid' are not compatible")
        }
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



#' Initialise the prototypes of a kernel SOM with kernel PCA
#' 
#' Initialise the prototypes of a kernel Self-Organising Map with a kernel
#' Principal Component Analysis. The prototypes are regulary positioned
#' (according to the prior structure) in the hyperplane spanned in the kernel
#' induced feature space by the two first principal components of the data
#' mapped in this space.  If the kernel matrix contains standard Euclidean
#' inner products vector data, then this method is equivalent to
#' [sominit.pca.default()].
#' 
#' The method first conducts an eigen analysis of the doubly centred kernel
#' matrix. It generates a regular grid in the two dimensional representation
#' space spanned by the first two eigen vectors and returns the coordinates of
#' the nodes of the grid as linear combinations of the original points.
#' 
#' @param data the data to which the SOM will be fitted, i.e., a object of
#' class `"kernelmatrix"`
#' @param somgrid a `somgrid` object
#' @param \dots not used
#' @return A list with the following components \item{prototype}{a matrix
#' containing appropriate initial prototypes} \item{D.c}{the doubly centered
#' kernel matrix} \item{D.eigen}{the result of the eigen analysis of D.c}
#' \item{sdev}{standard deviations on each principal axis in kernel space}
#' @author Fabrice Rossi
#' @seealso [sominit.random()] and [somgrid()]
#' @keywords cluster
#' @examples
#' 
#' data(iris)
#' 
#' X <- scale(as.matrix(unique(iris[1:2])))
#' 
#' sg <- somgrid(xdim=7,ydim=7,topo="rect")
#' 
#' proto <- sominit.pca(as.kernelmatrix(tcrossprod(X)),sg)$prototypes
#' 
#' proto.mapped <- proto%*%X
#' 
#' plot(X,pch="+",col="red",xlim=range(X[,1],proto.mapped[,1]),
#'      ylim=range(X[,2],proto.mapped[,2]))
#' 
#' points(proto.mapped,pch=20)
#' 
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
        warning(paste("Non negligible negative eigenvalue ",min.eigenvalue))
    }
    ## normalize (positive eigen values only)
    positive <- D.eigen$values>0
    if(sum(positive)<2) {
        stop("The centered kernel matrix must have at least two positive eigenvalues")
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


#' @rdname as.dist.kernelsom
#' @export
as.matrix.kernelsom <- function(x,...) {
### FIXME: check for negative values?
    predist <- -2*x$prototypes%*%x$Kp
    thedist <- sweep(predist,1,x$pnorms,"+")
    thedist <- sweep(thedist,2,x$pnorms,"+")
    sqrt(thedist)
}



#' Compute all the distances between prototypes in a fitted Self-Organising Map
#' 
#' Computes all the pairwaise distances between the prototypes of a fitted
#' Kernel Self-Organising Map (SOM).
#' 
#' Contrarily to the [prototype.distances()] function, those methods
#' compute all the pairwise distances between the prototypes of the SOM in the
#' kernel space. This is useful in order to display those prototypes via a
#' nonlinear projection method such the Sammon mapping
#' ([MASS::sammon()]).
#' 
#' The distances are computed in the kernel space. If the kernel used to fit
#' the SOM is not positive, negative values may be obtained. When such values
#' are generated, they are replaced by `NA`.
#' 
#' @param x an object of class `"kernelsom"`
#' @param \dots not used
#' @param FUN not used
#' @return `as.matrix` returns a square matrix and `as.dist` an
#' object of class `"dist"`.
#' @author Fabrice Rossi
#' @seealso [prototype.distances()] for a quite different approach
#' based on path calculation in the prior structure.
#' @keywords cluster
#' @examples
#' 
#' data(iris)
#' # scaling
#' K <- as.kernelmatrix(tcrossprod(scale(iris[1:4])))
#' 
#' # a small hexagonal grid
#' sg <- somgrid(xdim=8,ydim=8,topo="hex")
#' 
#' # fit the SOM (random initialisation)
#' som <- batchsom(K,sg,init="random",method="cluster")
#' 
#' # display the prototypes via sammon mapping
#' library(MASS)
#' proto.sam <- sammon(as.dist(som))
#' plot(proto.sam$points)
#' 
#' # overlay the prior structure
#' lines(grid2lines(som,proto.sam$points))
#' 
#' @method as.dist kernelsom
#' @export
as.dist.kernelsom <- function(x,FUN=NULL) {
    as.dist(as.matrix(x))
}
