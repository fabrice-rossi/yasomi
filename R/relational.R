# relational SOM

relational.keeppositive <- function(val,with.warning=TRUE) {
    valmin <- min(val)
    if(with.warning && valmin < -sqrt(.Machine$double.eps)) {
        warning(paste("Non negligible negative minimal values (",valmin,") discared",sep=""))
    }
    val[val<0] <- 0
    val
}

relational.sqrt <- function(val,with.warning=TRUE) {
    sqrt(relational.keeppositive(val,with.warning))
}

#' @rdname sominit.random
#' @export
sominit.random.dist <- function(data,somgrid,
                                method=c("prototypes","random","cluster"),
                                weights,...) {
    method <- match.arg(method)
    if(missing(weights)) {
        weights <- NULL
    }
    convex.prototypes.random(data,somgrid$size,method,weights)
}

double.centering <- function(D) {
    D.rowmean <- rowMeans(D)
    D.mean <- mean(D.rowmean)
    sweep(sweep(D,1,D.rowmean,"-"),2,D.rowmean,"-")+D.mean
}

weighted.double.centering <- function(D,weights) {
    D.rowmean <- apply(sweep(D,1,weights,"*"),2,sum)/sum(weights)
    D.mean <- sum(weights*D.rowmean)/sum(weights)
    sweep(sweep(D,1,D.rowmean,"-"),2,D.rowmean,"-")+D.mean
}

normsFromDist <- function(D) {
    D.rowmean <- rowMeans(D)
    D.mean <- mean(D.rowmean)
    -0.5*(diag(D)+D.mean-2*D.rowmean)
}



#' Initialise the prototypes of a dissimilarity SOM with classical MDS
#' 
#' Initialise the prototypes of a dissimilarity Self-Organising Map with a
#' classical multidimensional scaling. The prototypes are regulary positioned
#' (according to the prior structure) in the two dimensional space
#' representation of the data according to a classical MDS. If the
#' dissimilarity matrix contains squared Euclidean distances between vector
#' data, then this method is equivalent to [sominit.pca.default()].
#' 
#' The method first conducts an eigen analysis of the doubly centred squared
#' dissimilarity matrix. It generates a regular grid in the two dimensional
#' representation space spanned by the first two eigen vectors and returns the
#' coordinates of the nodes of the grid as linear combinations of the original
#' points.
#' 
#' @param data the data to which the SOM will be fitted, i.e., a distance
#' matrix of class `"dist"`
#' @param somgrid a `somgrid` object
#' @param weights optional weights for the data points
#' @param \dots not used
#' @return A list with the following components \item{prototype}{a matrix
#' containing appropriate initial prototypes} \item{D}{the matrix of squared
#' dissimilarities} \item{D.c}{the doubly centered matrix obtained from D}
#' \item{D.eigen}{the result of the eigen analysis of D.c}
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
#' proto <- sominit.pca(dist(X),sg)$prototypes
#' 
#' proto.mapped <- proto%*%X
#' 
#' plot(X,pch="+",col="red",xlim=range(X[,1],proto.mapped[,1]),
#'      ylim=range(X[,2],proto.mapped[,2]))
#' 
#' points(proto.mapped,pch=20)
#' 
#' @export
sominit.pca.dist <- function(data, somgrid, weights, ...) {
### FIXME: data weights support
    D <- as.matrix(data^2,diag=0)
    ## we do something very close to MDS and kernel PCA
    ## first double centering
    if(missing(weights) || is.null(weights)) {
        D.c <- -0.5*double.centering(D)
    } else {
        D.c <- -0.5*weighted.double.centering(D,weights)
    }
    ## then eigenanalysis
    D.eigen <- eigen(D.c,symmetric=T)
    ## normalize (positive eigen values only)
    positive <- D.eigen$values>0
    D.eigen$vectors[,positive] <- sweep(D.eigen$vectors[,positive],2,sqrt(D.eigen$values[positive]),"/")
    ## compute standard deviations
    sdev <- sqrt(D.eigen$values[positive]/nrow(D))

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
    prototypes <- tcrossprod(base,D.eigen$vectors[,c(x.ev,y.ev)])
    list(prototypes=prototypes,D=D,D.c=D.c,D.eigen=D.eigen,sdev=sdev)
}

fastRelationalBMU.R <- function(cluster,nclust,diss,nv) {
    ps <- partialSums(cluster,nclust,diss)
    csize <- table(factor(cluster,levels=1:nclust))
    normed <- nv%*%csize
    nvnormed <- sweep(nv,1,normed,"/")
    Dalpha <- nvnormed%*%ps$ps
    interm <- tcrossprod(ps$bips,nvnormed)
    nf <- double(nclust)
    for(i in 1:nclust) {
        nf[i] <- 0.5*c(nvnormed[i,]%*%interm[,i])
    }
    ## the alternate C version is barely faster
    ## nf <- 0.5*nfPS(ps$bips,nvnormed,nclust)
    distances <- sweep(Dalpha,1,nf,"-")
    bmu <- apply(distances,2,which.min)
    error <- mean(relational.keeppositive(distances[cbind(bmu,1:length(bmu))]))
    list(clusters=bmu,error=error,Dalpha=Dalpha,nf=nf)
}

weightedFastRelationalBMU.R <- function(cluster,nclust,diss,nv,weights) {
    ps <- weightedPartialSums(cluster,nclust,diss,weights)
    csize <- tapply(weights,factor(cluster,levels=1:nclust),sum)
    csize[is.na(csize)] <- 0
    normed <- nv%*%csize
    nvnormed <- sweep(nv,1,normed,"/")
    Dalpha <- nvnormed%*%ps$ps
    interm <- tcrossprod(ps$bips,nvnormed)
    nf <- double(nclust)
    for(i in 1:nclust) {
        nf[i] <- 0.5*c(nvnormed[i,]%*%interm[,i])
    }
    ## the alternate C version is barely faster
    ## nf <- 0.5*nfPS(ps$bips,nvnormed,nclust)
    distances <- sweep(Dalpha,1,nf,"-")
    bmu <- apply(distances,2,which.min)
    error <- sum(weights*relational.keeppositive(distances[cbind(bmu,1:length(bmu))]))/sum(weights)
    list(clusters=bmu,error=error,Dalpha=Dalpha,nf=nf)
}

partialSums <- function(cluster,nclust,diss) {
    datasize <- as.integer(length(cluster))
    result <- .C("partial_sums",
                 as.integer(cluster-1),
                 datasize,
                 as.integer(nclust),
                 as.double(diss),
                 sums=double(nclust*datasize),
                 bisums=double(nclust^2))
    list(ps=matrix(result$sums,nrow=nclust,ncol=datasize),
         bips=matrix(result$bisums,nrow=nclust,ncol=nclust))
}

weightedPartialSums <- function(cluster,nclust,diss,weights) {
    datasize <- as.integer(length(cluster))
    result <- .C("weighted_partial_sums",
                 as.integer(cluster-1),
                 datasize,
                 as.integer(nclust),
                 as.double(diss),
                 as.double(weights),
                 sums=double(nclust*datasize),
                 bisums=double(nclust^2))
    list(ps=matrix(result$sums,nrow=nclust,ncol=datasize),
         bips=matrix(result$bisums,nrow=nclust,ncol=nclust))
}

nfPS <- function(bips,nvnormed,nclust) {
    .C("th_bips_h",as.double(bips),as.double(nvnormed),as.integer(nclust),
       nf=double(nclust))$nf
}

relationalbmu.R <- function(prototypes,diss,weights) {
    ## first compute the base distances
    Dalpha <- tcrossprod(diss,prototypes)
    ## then the normalisation factor
    ## can we do this faster?
    nf <- double(nrow(prototypes))
    for(i in 1:length(nf)) {
        nf[i] <- 0.5*c(prototypes[i,]%*%Dalpha[,i])
    }
    distances <- sweep(Dalpha,2,nf,"-")
    clusters <- apply(distances,1,which.min)
    if(missing(weights) || is.null(weights)) {
        error <- mean(relational.keeppositive(distances[cbind(1:length(clusters),clusters)]))
    } else {
        error <- sum(weights*relational.keeppositive(distances[cbind(1:length(clusters),clusters)]))/sum(weights)
    }
    list(clusters=clusters,error=error,Dalpha=Dalpha,nf=nf)
}



#' Map new data to a fitted Relational Self-Organising Map
#' 
#' Map new data to a fitted Self-Organising Map, i.e., compute the best
#' matching unit for each given observation.
#' 
#' The `newdata` object must be of class `"crossdist"` as returned by
#' [proxy::dist()] and must contain the dissimilarities between the
#' original data (used to fit the SOM) and the new data (for which the
#' quantisation error is to be computed).
#' 
#' @param object an object of class `"relationalsom"`
#' @param newdata an object of class `"crossdist"` compatible with the
#' fitted som (see details)
#' @param with.secondwinner switch to specify whether the second best matching
#' unit should be computed and returned
#' @param \dots not used
#' @return A list with components \item{classif}{a vector of integer indicating
#' to which unit each observation has been assigned} \item{error}{the
#' quantisation error of the observations by the prototypes of this
#' Self-Organising Map (see [error.quantisation.relationalsom()] for
#' a definition of this value)} \item{rdist}{a matrix of squared
#' dissimilarities between the new data and the prototypes, as obtained by the
#' relational formula (with possible negative values preserved)}
#' \item{winners}{if `with.secondwinner=TRUE` a two column matrix with a
#' line per observation containing the index of the best matching unit and of
#' the second best matching unit (in this order)}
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
#' d <- dist(data.train)
#' 
#' # a small hexagonal grid
#' sg <- somgrid(xdim=5,ydim=5,topo="hex")
#' 
#' # fit the SOM
#' som <- batchsom(d,sg)
#' 
#' # map remaining data
#' results <- predict(som,dist(data.train,data[-train,]))
#' print(paste("Learning quantisation error:",error.quantisation(som)))
#' print(paste("Test quantisation error:",results$error))
#' 
#' @export
predict.relationalsom <- function(object,newdata,with.secondwinner=FALSE,...) {
    if(!inherits(newdata,"crossdist")) {
        stop("'newdata' is not a crossdist object")
    }
    if(nrow(newdata)!=ncol(object$prototypes)) {
        stop("'newdata' and 'object$prototypes' have different dimensions")
    }
    rdist <- sweep(object$prototypes%*%(newdata^2),1,object$nf,"-")
    if(with.secondwinner) {
### FIXME: very suboptimal
        ordered <- apply(rdist,2,order)
        winners <- t(ordered[1:2,])
        clusters <- winners[,1]
    } else {
        clusters <- apply(rdist,2,which.min)
    }
    error <- mean(relational.keeppositive(rdist[cbind(clusters,1:length(clusters))]))
    if(with.secondwinner) {
        list(classif=clusters,error=error,distances=rdist,winners=winners)
    } else {
        list(classif=clusters,error=error,distances=rdist)
    }
}


extended.relationalbmu.R <- function(prototypes,diss,norms,weights) {
    ## we use here the extended formula when rowSums(prototypes)!=1
    Dalpha <- tcrossprod(diss,prototypes)
    ## then the normalisation factor
    ## can we do this faster?
    nf <- double(nrow(prototypes))
    for(i in 1:length(nf)) {
        nf[i] <- 0.5*c(prototypes[i,]%*%Dalpha[,i])
    }
    sums <- 1-rowSums(prototypes)
    protonorms <- prototypes%*%norms
    distances <- sweep(Dalpha,2,nf+sums*protonorms,"-")+norms%o%sums
    clusters <- apply(distances,1,which.min)
    if(missing(weights) || is.null(weights)) {
        error <- mean(relational.keeppositive(distances[cbind(1:length(clusters),clusters)]))
    } else {
        error <- sum(weights*relational.keeppositive(distances[cbind(1:length(clusters),clusters)]))/sum(weights)
    }
    list(clusters=clusters,error=error,Dalpha=Dalpha,nf=nf)
}

relationalsecondbmu.R <- function(Dalpha,nf) {
    distances <- sweep(Dalpha,2,nf,"-")
    ## very suboptimal
    ordered <- apply(distances,1,order)
    winners <- t(ordered[1:2,])
    error <- relational.keeppositive(distances[cbind(1:nrow(winners),winners[,1])])
    list(winners=winners,error=error)
}

fastRelationalsom.lowlevelcontinuous.R <- function(somgrid,diss,prototypes,
                                                   weights,
                                                   control,verbose,extended,
                                                   data.norms) {
    oldClassif <- rep(NA,nrow(diss))
    errors <- rep(NA,length(control$radii))
    ## a round of initialisation is needed
    if(extended) {
        bmus <- extended.relationalbmu.R(prototypes,diss,data.norms,weights)
    } else {
        bmus <- relationalbmu.R(prototypes,diss,weights)
    }
    classif <- bmus$clusters
    errors[1] <- bmus$error
    if(verbose) {
        print(paste(1,bmus$error))
    }
    nv <- neighborhood(somgrid,control$radii[1],control$kernel.fun,normalised=control$normalised)
    for(i in 2:length(control$radii)) {
        ## assignment
        if(control$assignment == "single") {
            if(is.null(weights)) {
                bmus <- fastRelationalBMU.R(classif,somgrid$size,diss,nv)
            } else {
                bmus <- weightedFastRelationalBMU.R(classif,somgrid$size,diss,nv,weights)
            }
        } else {
            stop(paste(control$assignment,"is not implemented for relational SOM"))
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
    if(verbose) {
        print("computing final prototypes, Dalpha and nf")
    }
    prototypes <- sweep(nvcl,1,normed,"/")
    Dalpha <- tcrossprod(diss,prototypes)
    ## this is slow
    nf <- 0.5*diag(prototypes%*%Dalpha)
    if(!noChange) {
        ## final assignment
        if(is.null(weights)) {
            bmus <- fastRelationalBMU.R(classif,somgrid$size,diss,nv)
        } else {
            bmus <- weightedFastRelationalBMU.R(classif,somgrid$size,diss,nv,weights)
        }
        classif <- bmus$clusters
        errors <- c(errors,bmus$error)
    }
    res <- list(somgrid=somgrid,prototypes=prototypes,classif=classif,
                errors=errors,Dalpha=Dalpha,nf=nf)
    class(res) <- c("relationalsom","som")
    res
}

fastRelationalsom.lowlevel.R <- function(somgrid,diss,prototypes,weights,
                                         control,verbose,extended,
                                         data.norms) {
    oldClassif <- rep(NA,nrow(diss))
    errors <- vector("list",length(control$radii))
    nv <- neighborhood(somgrid,control$radii[1],control$kernel.fun,normalised=control$normalised)
    ## a round of initialisation is needed
    if(extended) {
        bmus <- extended.relationalbmu.R(prototypes,diss,data.norms,weights)
    } else {
        bmus <- relationalbmu.R(prototypes,diss,weights)
    }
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
                    bmus <- fastRelationalBMU.R(classif,somgrid$size,diss,nv)
                } else {
                    bmus <- weightedFastRelationalBMU.R(classif,somgrid$size,diss,nv,weights)
                }
            } else {
                stop(paste(control$assignment,"is not implemented for relational SOM"))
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
            if(noChange | hasLoop | j == control$max.iter) {
                if(verbose) {
                    if(noChange) {
                        print(paste("radius:",control$radii[i],"iteration",j,
                                    "is stable, decreasing radius"))
                    } else if(hasLoop) {
                        print(paste("radius:",control$radii[i],"iteration",j,
                                    "oscillation detected, decreasing radius"))
                    }
                }
                if(i<length(control$radii)) {
                    ## preparing the loop with the next radius
                    nv <- neighborhood(somgrid,control$radii[i+1],
                                       control$kernel.fun,
                                       normalised=control$normalised)
                }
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
            bmus <- fastRelationalBMU.R(classif,somgrid$size,diss,nv)
        } else {
            bmus <- weightedFastRelationalBMU.R(classif,somgrid$size,diss,nv,weights)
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
    if(verbose) {
        print("computing final prototypes, Dalpha and nf")
    }
    prototypes <- sweep(nvcl,1,normed,"/")
    Dalpha <- tcrossprod(diss,prototypes)
    ## this is slow
    nf <- 0.5*diag(prototypes%*%Dalpha)
    res <- list(somgrid=somgrid,prototypes=prototypes,classif=classif,
                errors=unlist(errors),Dalpha=Dalpha,nf=nf)
    class(res) <- c("relationalsom","som")
    res
}



#' Fit a Self-Organising Map to dissimilarity data
#' 
#' `batchsom.dist` is used to fit a Self-Organising Map to dissimilarity
#' data.
#' 
#' This function implements the relational Self-Organising Map algorithm in
#' which virtual linear combination of the original data are used to represent
#' the prototypes. If the initial value of `prototypes` is not provided,
#' it is obtained by a call to a function specified by the `init`
#' parameter. If its value is `"pca"` proprototypes are obtained by a call
#' to [sominit.pca.dist()] (this is also the case when `init` is
#' not specified), while [sominit.random.dist()] is called when
#' `init` is `"random"`. In both case, the additional parameters
#' submitted to the method are transmitted to the initialisation method.
#' 
#' @param data the data to which the SOM will be fitted represented by a
#' dissimilarity matrix (an object of class `"dist"` from the `proxy`
#' package) with all pairwise dissimilarities between the observations.
#' @param somgrid an object of class `"som_grid"` that specifies the prior
#' structure of the Self-Organising Map: see [somgrid()]
#' @param prototypes a matrix of initial values for the prototypes. It contains
#' linear coefficients that describe the prototypes as virtual linear
#' combination of the initial data points. It has therefore one row for each
#' prototype (as specified by the prior structure `somgrid`) and has many
#' columns as data points. If missing chosen via the method specified by the
#' `init` parameter (see details)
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
#' @return An object of class `"som"` and of class `"relationalsom"`,
#' a list with components including \item{somgrid}{as in the arguments to
#' `batchsom`} \item{prototypes}{a matrix containing the virtual
#' coordinates of the prototypes: each row of the matrix sums to one and can be
#' interpreted as the coefficients of a linear combination of the original
#' observations.} \item{classif}{a vector of integer indicating to which unit
#' each observation has been assigned} \item{errors}{a vector containing the
#' evolution of the quantisation error during the fitting process}
#' \item{control}{a list containing all the parameters used to fit the SOM}
#' \item{data}{the original data if the function is called with `keepdata
#' = TRUE`} \item{weights}{the weights of the data points if the function is
#' called with `keepdata = TRUE` and if the `weights` is given}
#' @author Fabrice Rossi
#' @seealso See [sominit.pca.dist()] and
#' [sominit.random.dist()] for some control on the initial
#' configuration of the prototypes, [som.tune()] for the optimisation
#' of some magic parameters (such as the radii), [umatrix()] and
#' [distance.grid()] for visual analysis of the distances between the
#' prototypes.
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
#' # fit the SOM (random initialisation)
#' som <- batchsom(data,sg,init="random",method="cluster")
#' 
#' # and display the umatrix
#' umatrix(som)
#' 
#' @export
batchsom.dist <- function(data,somgrid,init=c("pca","random"),prototypes,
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
#    the.call[[1]] <- as.name("batchsom_control")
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
    ## diss is initialized in this code
    data.norms <- NULL
    if(missing(prototypes)) {
        if(verbose) {
            print("Initializing prototypes")
        }
        ## initialisation based on the value of init
        init <- match.arg(init)
        args <- list(...)
        params <- c(list(data=data,somgrid=somgrid,weights=weights),args)
        if(init=="random") {
            prototypes <- do.call("sominit.random",params)
            extended <- FALSE
            diss <- as.matrix(data^2,diag=0)
        } else {
            initresults <- do.call("sominit.pca",params)
            prototypes <- initresults$prototypes
            extended <- TRUE
            data.norms <- diag(initresults$D.c)
            diss <- initresults$D
        }
    } else {
        diss <- as.matrix(data^2,diag=0)
        if(ncol(prototypes)!=ncol(diss)) {
            stop("'prototypes' and 'diss' have different dimensions")
        }
        if(nrow(prototypes)!=somgrid$size) {
            stop("'prototypes' and 'somgrid' are not compatible")
        }
        if(!isTRUE(all.equal(rowSums(prototypes),rep(1,nrow(prototypes))))) {
            if(verbose) {
                print("'prototypes' rows do not sum to one, using extended relational formula")
            }
            extended <- TRUE
            data.norms <- normsFromDist(diss)
        } else {
            extended <- FALSE
        }
    }
    ## distances?
    if(is.null(somgrid$dist)) {
        somgrid$dist <- as.matrix(dist(somgrid$pts,method="Euclidean"),diag=0)
    }
    pre <- switch(control$mode,
                  "stepwise"=fastRelationalsom.lowlevel.R(somgrid,diss,
                  prototypes,weights,control,verbose,extended,data.norms),
                  "continuous"=fastRelationalsom.lowlevelcontinuous.R(somgrid,
                  diss,prototypes,weights,control,verbose,extended,data.norms))
    pre$control <- control
    if(keepdata) {
        pre$data  <- data
        pre$weights <- weights
    }
    pre
}

#' @rdname print.som
#' @export
summary.relationalsom <- function(object,...)
{
    cat("\nRelational Self-Organising Map\n\n")
    NextMethod()
}

#' @rdname print.som
#' @export
print.relationalsom <- function(x,...)
{
    cat("\nRelational Self-Organising Map\n\n")
    NextMethod()
}


#' @rdname as.dist.relationalsom
#' @export
as.matrix.relationalsom <- function(x,...) {
    predist <- x$prototypes%*%x$Dalpha
    thedist <- sweep(predist,1,x$nf,"-")
    thedist <- sweep(thedist,2,x$nf,"-")
    relational.sqrt(thedist)
}



#' Compute all the distances between prototypes in a fitted Self-Organising Map
#' 
#' Computes all the pairwaise distances between the prototypes of a fitted
#' Relational Self-Organising Map (SOM).
#' 
#' Contrarily to the [prototype.distances()] function, those methods
#' compute all the pairwise distances between the prototypes of the SOM in the
#' original space. This is useful in order to display those prototypes via a
#' nonlinear projection method such the Sammon mapping
#' ([MASS::sammon()]).
#' 
#' The distances are obtained via the relational formula which can lead to
#' negative values. When such values are obtained, they are replaced by zeros
#' and a warning is generated.
#' 
#' @param x an object of class `"relationalsom"`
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
#' data <- dist(scale(iris[1:4]))
#' 
#' # a small hexagonal grid
#' sg <- somgrid(xdim=8,ydim=8,topo="hex")
#' 
#' # fit the SOM (random initialisation)
#' som <- batchsom(data,sg,init="random",method="cluster")
#' 
#' # display the prototypes via sammon mapping
#' library(MASS)
#' proto.sam <- sammon(as.dist(som))
#' plot(proto.sam$points)
#' 
#' # overlay the prior structure
#' lines(grid2lines(som,proto.sam$points))
#' 
#' @method as.dist relationalsom
#' @export
as.dist.relationalsom <- function(x,FUN=NULL) {
    as.dist(as.matrix(x))
}
