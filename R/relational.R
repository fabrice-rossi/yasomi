# relational SOM

#' Replace negative values by zero
#'
#' The relational formula can give negative squared dissimilarities when the
#' dissimilarities are not Euclidean.
#'
#' @param val a numerical vector or matrix.
#' @param with.warning whether to warn when the smallest value is a non
#'   negligible negative value.
#' @returns `val` with its negative values replaced by zero.
#' @noRd
relational.keeppositive <- function(val,with.warning=TRUE) {
    valmin <- min(val)
    if(with.warning && valmin < -sqrt(.Machine$double.eps)) {
        warning(paste("Non negligible negative minimal values (",valmin,") discared",sep=""))
    }
    val[val<0] <- 0
    val
}

#' Square root of values made non negative
#'
#' @inheritParams relational.keeppositive
#' @returns The square root of `relational.keeppositive(val)`.
#' @noRd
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

#' Double centring of a matrix
#'
#' `weighted.double.centering()` uses weighted means.
#'
#' @param D a square matrix, typically of squared dissimilarities.
#' @param weights the weights of the rows (and columns).
#' @returns `D` minus its row and column means, plus its global mean: for
#'   squared Euclidean distances, `-0.5` times the result is the Gram matrix
#'   of the centred observations.
#' @noRd
double.centering <- function(D) {
    D.rowmean <- rowMeans(D)
    D.mean <- mean(D.rowmean)
    sweep(sweep(D,1,D.rowmean,"-"),2,D.rowmean,"-")+D.mean
}

#' @rdname double.centering
#' @noRd
weighted.double.centering <- function(D,weights) {
    D.rowmean <- apply(sweep(D,1,weights,"*"),2,sum)/sum(weights)
    D.mean <- sum(weights*D.rowmean)/sum(weights)
    sweep(sweep(D,1,D.rowmean,"-"),2,D.rowmean,"-")+D.mean
}

#' Squared norms of the centred observations from their dissimilarities
#'
#' @param D the square matrix of the squared dissimilarities.
#' @returns The diagonal of the doubly centred kernel `-0.5 * J D J`, i.e. for
#'   squared Euclidean distances the squared distances between the
#'   observations and their centre of mass; used by
#'   `extended.relationalbmu.R()`.
#' @noRd
normsFromDist <- function(D) {
    D.rowmean <- rowMeans(D)
    D.mean <- mean(D.rowmean)
    -0.5*(diag(D)+D.mean-2*D.rowmean)
}



#' Initialise the prototypes of a relational SOM with a classical MDS
#'
#' Initialises the prototypes of a self-organising map for dissimilarity
#' data with a classical multidimensional scaling: the prototypes are
#' regularly positioned, according to the prior structure, in the two
#' dimensional representation of the data given by the scaling. When the
#' dissimilarities are Euclidean distances between vectors, this is
#' equivalent to [sominit.pca.default()].
#'
#' The method computes the eigen decomposition of the doubly centred matrix
#' of the squared dissimilarities, generates a regular grid in the plane
#' spanned by the first two eigenvectors, and returns the nodes of the grid
#' as linear combinations of the data points.
#'
#' @inheritParams sominit.pca
#' @param data a dissimilarity matrix, an object of class `"dist"`.
#' @param weights optional weights of the data points.
#' @param ... not used.
#' @returns A list with components
#'
#'   - `prototypes`: a matrix of initial prototypes, one row per unit, whose
#'     rows are the coefficients of the prototypes over the data points;
#'   - `D`: the matrix of the squared dissimilarities;
#'   - `D.c`: the doubly centred version of `D`;
#'   - `D.eigen`: the eigen decomposition of `D.c`;
#'   - `sdev`: the standard deviations along the two principal axes.
#' @family initialisation methods
#' @examples
#' X <- scale(as.matrix(unique(iris[1:2])))
#' sg <- somgrid(xdim = 7, ydim = 7, topo = "rect")
#' proto <- sominit.pca(dist(X), sg)$prototypes
#'
#' # the prototypes in the data space
#' proto.mapped <- proto %*% X
#' plot(X,
#'   pch = "+", col = "red", xlim = range(X[, 1], proto.mapped[, 1]),
#'   ylim = range(X[, 2], proto.mapped[, 2])
#' )
#' points(proto.mapped, pch = 20)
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

#' Best matching units of the next relational prototypes
#'
#' Computes the best matching units of the observations for the prototypes
#' defined by the batch update of a relational SOM from a cluster
#' assignment, without computing these prototypes, from partial sums of the
#' dissimilarities over the clusters (see `partialSums()`).
#' `weightedFastRelationalBMU.R()` weights the observations.
#'
#' @param cluster the current cluster of each observation.
#' @param nclust the number of units.
#' @param diss the square matrix of the squared dissimilarities.
#' @param nv the square matrix of the neighbourhood influences (see
#'   `neighborhood()`).
#' @param weights the weights of the observations.
#' @returns A list with components `clusters`, the new best matching units,
#'   `error`, the (weighted) mean of the squared dissimilarities between the
#'   observations and the prototypes of their best matching units, `Dalpha`,
#'   the matrix of the products of the prototype coefficients with the
#'   dissimilarities (one row per unit), and `nf`, half the squared norms of
#'   the prototypes.
#' @noRd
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

#' @rdname fastRelationalBMU.R
#' @noRd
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

#' Partial sums of a dissimilarity matrix over clusters
#'
#' Calls the C routines `partial_sums` and `weighted_partial_sums`
#' (`src/relational.c`); `partialSums.R()` and `weightedPartialSums.R()` are
#' the R reference versions, which describe the results.
#'
#' @inheritParams partialSums.R
#' @returns As `partialSums.R()`.
#' @noRd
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

#' @rdname partialSums
#' @noRd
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

#' Half squared norms of relational prototypes from partial sums
#'
#' Calls the C routine `th_bips_h` (`src/relational.c`). Currently unused:
#' the R computation in `fastRelationalBMU.R()` is about as fast.
#'
#' @param bips the bi-partial sums (see `partialSums.R()`).
#' @param nvnormed the normalised neighbourhood influences.
#' @param nclust the number of units.
#' @returns The squared norms of the prototypes (to be halved).
#' @noRd
nfPS <- function(bips,nvnormed,nclust) {
    .C("th_bips_h",as.double(bips),as.double(nvnormed),as.integer(nclust),
       nf=double(nclust))$nf
}

#' Best matching units of dissimilarity data
#'
#' Uses the relational formula: the squared dissimilarity between
#' observation \eqn{i} and the prototype of coefficients \eqn{\alpha} is
#' \eqn{(D\alpha)_i - \frac{1}{2}\alpha^T D \alpha}{(D alpha)[i] - alpha' D
#' alpha / 2}, for prototypes whose coefficients sum to one.
#'
#' @param prototypes the matrix of the coefficients of the prototypes, one
#'   prototype per row.
#' @param diss the square matrix of the squared dissimilarities.
#' @param weights optional weights of the observations.
#' @returns A list with components `clusters`, the best matching unit of each
#'   observation, `error`, the (weighted) mean of the squared dissimilarities
#'   between the observations and the prototypes of their best matching
#'   units, `Dalpha`, `diss %*% t(prototypes)`, and `nf`, half the squared
#'   norms of the prototypes.
#' @noRd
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



#' Map new data to a fitted relational self-organising map
#'
#' Computes the best matching unit of new observations in a self-organising
#' map fitted to dissimilarity data.
#'
#' `newdata` holds the dissimilarities between the data used to fit the map
#' (in rows) and the new observations (in columns): an object of class
#' `"crossdist"`, as returned by [proxy::dist()] called with two data sets.
#'
#' @param object a fitted map, an object of class `"relationalsom"`.
#' @param newdata the dissimilarities between the training data and the new
#'   observations, an object of class `"crossdist"` (see Details).
#' @param with.secondwinner whether the second best matching unit of each
#'   observation is also computed.
#' @param ... not used.
#' @returns A list with components
#'
#'   - `classif`: the index of the best matching unit of each observation;
#'   - `error`: the quantisation error of the map on the new observations
#'     (see [error.quantisation.relationalsom()]);
#'   - `distances`: the matrix of the squared dissimilarities between the
#'     prototypes and the new observations given by the relational formula
#'     (negative values are kept);
#'   - `winners`: when `with.secondwinner` is `TRUE`, a two column matrix
#'     with the indices of the best and second best matching units of each
#'     observation.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#'
#' # fit the SOM on part of the data
#' train <- sample(nrow(X), 100)
#' sg <- somgrid(xdim = 5, ydim = 5, topo = "hex")
#' som <- batchsom(dist(X[train, ]), sg)
#'
#' # map the remaining data
#' results <- predict(som, dist(X[train, ], X[-train, ]))
#' error.quantisation(som)
#' results$error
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


#' Best matching units of dissimilarity data, any prototype coefficients
#'
#' The version of `relationalbmu.R()` for prototypes whose coefficients do
#' not sum to one (e.g. given by the PCA initialisation), which needs the
#' squared norms of the centred observations.
#'
#' @inheritParams relationalbmu.R
#' @param norms the squared norms of the centred observations (see
#'   `normsFromDist()`).
#' @returns As `relationalbmu.R()`.
#' @noRd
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

#' Best and second best matching units of dissimilarity data
#'
#' @param Dalpha,nf the quantities computed by `relationalbmu.R()`.
#' @returns A list with components `winners`, a two column matrix with the
#'   best and second best matching units of each observation, and `error`,
#'   the squared dissimilarity between each observation and the prototype of
#'   its best matching unit.
#' @noRd
relationalsecondbmu.R <- function(Dalpha,nf) {
    distances <- sweep(Dalpha,2,nf,"-")
    ## very suboptimal
    ordered <- apply(distances,1,order)
    winners <- t(ordered[1:2,])
    error <- relational.keeppositive(distances[cbind(1:nrow(winners),winners[,1])])
    list(winners=winners,error=error)
}

#' @rdname fastRelationalsom.lowlevel.R
#' @noRd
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

#' Relational SOM training loops
#'
#' `fastRelationalsom.lowlevel.R()` runs the `"stepwise"` annealing mode and
#' `fastRelationalsom.lowlevelcontinuous.R()` the `"continuous"` mode, with
#' the partial sums of `fastRelationalBMU.R()`; `relationalsom.lowlevel.R()`
#' is the direct R reference version.
#'
#' @param somgrid the prior structure, with its `dist` component.
#' @param diss the square matrix of the squared dissimilarities.
#' @param prototypes the matrix of the coefficients of the initial
#'   prototypes.
#' @param weights optional weights of the observations.
#' @param control the training parameters given by `batchsom_control()`,
#'   with the kernel function (`kernel.fun`, see `kernel.gaussian()`).
#' @param verbose whether to report the progress of the training.
#' @param extended whether the first assignment uses
#'   `extended.relationalbmu.R()`.
#' @param data.norms the norms used by `extended.relationalbmu.R()`.
#' @returns As `relationalsom.lowlevel.R()`.
#' @noRd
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



#' Fit a self-organising map to dissimilarity data
#'
#' The `"dist"` method of [batchsom()] fits a relational self-organising map
#' to dissimilarity data (Hammer and Hasenfuss, 2010). The prototypes are
#' virtual linear combinations of the observations, represented by their
#' coefficients, and the dissimilarities between the observations and the
#' prototypes are computed from the dissimilarities between the observations
#' by the relational formula.
#'
#' When `prototypes` is missing, they are computed by [sominit.pca.dist()]
#' when `init` is `"pca"` (default) and by [sominit.random()] when `init` is
#' `"random"`; the additional arguments `...` are passed to these functions.
#' See [batchsom()] for the annealing schedule and the neighbourhood kernels.
#' Heskes' assignment rule is not implemented for dissimilarity data.
#'
#' @inheritParams batchsom
#' @param data the dissimilarities between the observations, an object of
#'   class `"dist"`.
#' @param prototypes a matrix of initial prototypes, with one row per unit of
#'   the prior structure and one column per observation: each row holds the
#'   coefficients of the prototype as a linear combination of the
#'   observations. If missing, they are computed by the method given by
#'   `init`.
#' @param ... additional arguments passed to the initialisation method.
#' @returns A fitted map, an object of class `"relationalsom"` and `"som"`:
#'   a list with the components described in [batchsom()], where
#'   `prototypes` is a matrix holding the coefficients of the prototypes over
#'   the observations (each row sums to one). When `keepdata` is `TRUE`,
#'   `weights` holds the weights of the data points if `weights` is given.
#' @references Hammer, B. and Hasenfuss, A. (2010) Topographic mapping of
#'   large dissimilarity data sets, *Neural Computation*, 22(9),
#'   2229--2284.
#' @family SOM fitting
#' @examples
#' D <- dist(scale(iris[1:4]))
#' sg <- somgrid(xdim = 7, ydim = 7, topo = "hex")
#'
#' # fit the SOM (random initialisation by clustering)
#' som <- batchsom(D, sg, init = "random", method = "cluster")
#'
#' # and display the u-matrix
#' umatrix(som)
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


#' @rdname as.dist.somnum
#' @export
as.matrix.relationalsom <- function(x,...) {
    predist <- x$prototypes%*%x$Dalpha
    thedist <- sweep(predist,1,x$nf,"-")
    thedist <- sweep(thedist,2,x$nf,"-")
    relational.sqrt(thedist)
}



#' @rdname as.dist.somnum
#' @method as.dist relationalsom
#' @export
as.dist.relationalsom <- function(x,FUN=NULL) {
    as.dist(as.matrix(x))
}
