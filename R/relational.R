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
        cli::cli_warn(
            c("Negative squared dissimilarities replaced by zero",
              "i" = "The smallest value is {.val {valmin}}: the
                     dissimilarities may not be Euclidean."),
            class = "yasomi_warning_negative")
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

#' @rdname init_pca.dist
#' @noRd
#' @export
init_random.dist <- function(data,grid,method,weights) {
    convex.prototypes.random(data,grid$size,method,weights)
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



#' Classical MDS initialisation of dissimilarity data
#'
#' Computes the eigendecomposition of the doubly centred matrix of the
#' squared dissimilarities (weighted by the weights of the observations),
#' generates a regular grid in the plane spanned by the first two
#' eigenvectors, and returns the nodes of the grid as linear combinations of
#' the observations. When the dissimilarities are Euclidean distances
#' between vectors, this is equivalent to `init_pca.default()`.
#'
#' @inheritParams init_pca
#' @returns A list with components `prototypes`, the coefficients of the
#'   prototypes over the observations (they do not sum to one), `D`, the
#'   matrix of the squared dissimilarities, and `data_norms`, the diagonal of
#'   the doubly centred matrix, for the extended relational formula.
#' @noRd
#' @export
init_pca.dist <- function(data, grid, weights) {
    D <- as.matrix(data^2,diag=0)
    ## we do something very close to MDS and kernel PCA
    ## first double centering
    if(is.null(weights)) {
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
    prototypes <- tcrossprod(base,D.eigen$vectors[,c(x.ev,y.ev)])
    list(prototypes=prototypes,D=D,data_norms=diag(D.c))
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
    distances <- sweep(Dalpha,1,nf,"-")
    bmu <- apply(distances,2,which.min)
    error <- sum(weights*relational.keeppositive(distances[cbind(bmu,1:length(bmu))]))/sum(weights)
    list(clusters=bmu,error=error,Dalpha=Dalpha,nf=nf)
}

#' Partial sums of a dissimilarity matrix over clusters
#'
#' Calls the compiled `cpp_partial_sums()` (`src/relational.cpp`); `partialSums.R()` and `weightedPartialSums.R()` are
#' the R reference versions, which describe the results.
#'
#' @inheritParams partialSums.R
#' @returns As `partialSums.R()`.
#' @noRd
partialSums <- function(cluster,nclust,diss) {
    cpp_partial_sums(as.integer(cluster),as.integer(nclust),as.matrix(diss),
                     double(0))
}

#' @rdname partialSums
#' @noRd
weightedPartialSums <- function(cluster,nclust,diss,weights) {
    cpp_partial_sums(as.integer(cluster),as.integer(nclust),as.matrix(diss),
                     as.double(weights))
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
#' @param object a fitted map, an object of class `"som_relational"`.
#' @param newdata the dissimilarities between the training data and the new
#'   observations, an object of class `"crossdist"` (see Details).
#' @param with.secondwinner whether the second best matching unit of each
#'   observation is also computed.
#' @param ... not used.
#' @returns A list with components
#'
#'   - `classif`: the index of the best matching unit of each observation;
#'   - `error`: the quantisation error of the map on the new observations
#'     (see [error.quantisation.som_relational()]);
#'   - `distances`: the matrix of the squared dissimilarities between the
#'     prototypes and the new observations given by the relational formula
#'     (negative values are kept);
#'   - `winners`: when `with.secondwinner` is `TRUE`, a two-column matrix
#'     with the indices of the best and second best matching units of each
#'     observation.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#'
#' # fit the SOM on part of the data
#' train <- sample(nrow(X), 100)
#' sg <- som_grid(xdim = 5, ydim = 5, topology = "hex")
#' som <- fit(som_model(sg), dist(X[train, ]))
#'
#' # map the remaining data
#' results <- predict(som, dist(X[train, ], X[-train, ]))
#' error.quantisation(som)
#' results$error
#' @export
predict.som_relational <- function(object,newdata,with.secondwinner=FALSE,...) {
    if(!inherits(newdata,"crossdist")) {
        cli::cli_abort(
            c("{.arg newdata} must be a {.cls crossdist} object",
              "x" = "{.arg newdata} is {.obj_type_friendly {newdata}}.",
              "i" = "Compute it with {.code proxy::dist(training_data,
                     new_data)}."))
    }
    check_dimension(newdata,ncol(object$prototypes),
                    "one row per observation used to fit {.arg object}")
    rdist <- sweep(object$prototypes%*%(newdata^2),1,object$cache$nf,"-")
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
#' @returns A list with components `winners`, a two-column matrix with the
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
                                                   control,extended,
                                                   data.norms) {
    tr <- trace_recorder()
    oldClassif <- rep(NA,nrow(diss))
    ## a round of initialisation is needed
    if(extended) {
        bmus <- extended.relationalbmu.R(prototypes,diss,data.norms,weights)
    } else {
        bmus <- relationalbmu.R(prototypes,diss,weights)
    }
    classif <- bmus$clusters
    tr$add(1,control$radii[1],1,bmus$error,FALSE)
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
            abort_assignment(control$assignment,"dissimilarity data")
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
        tr$add(length(control$radii),control$radii[length(control$radii)],NA,bmus$error,FALSE)
    }
    list(prototypes=prototypes,unit=classif,trace=tr$get(),
         cache=list(Dalpha=Dalpha,nf=nf))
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
#' @param control the training parameters given by `model_control()`.
#' @param extended whether the first assignment uses
#'   `extended.relationalbmu.R()`.
#' @param data.norms the norms used by `extended.relationalbmu.R()`.
#' @returns A list with components `prototypes`, `unit`, `trace` (see
#'   `fit.som_model()`) and `cache`, a list with `Dalpha`, the matrix `diss
#'   %*% t(prototypes)`, and `nf`, half the squared norms of the prototypes,
#'   both reused by the relational formula.
#' @noRd
fastRelationalsom.lowlevel.R <- function(somgrid,diss,prototypes,weights,
                                         control,extended,
                                         data.norms) {
    tr <- trace_recorder()
    oldClassif <- rep(NA,nrow(diss))
    nv <- neighborhood(somgrid,control$radii[1],control$kernel.fun,normalised=control$normalised)
    ## a round of initialisation is needed
    if(extended) {
        bmus <- extended.relationalbmu.R(prototypes,diss,data.norms,weights)
    } else {
        bmus <- relationalbmu.R(prototypes,diss,weights)
    }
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
                    bmus <- fastRelationalBMU.R(classif,somgrid$size,diss,nv)
                } else {
                    bmus <- weightedFastRelationalBMU.R(classif,somgrid$size,diss,nv,weights)
                }
            } else {
                abort_assignment(control$assignment,"dissimilarity data")
            }
            nclassif <- bmus$clusters
            noChange <- identical(classif,nclassif)
            hasLoop <- identical(oldClassif,nclassif)
            oldClassif <- classif
            classif <- nclassif
            error <- bmus$error
            tr$add(i,control$radii[i],j,error,noChange,hasLoop)
            ## there is no representation phase!
            if(noChange | hasLoop | j == control$max.iter) {
                if(i<length(control$radii)) {
                    ## preparing the loop with the next radius
                    nv <- neighborhood(somgrid,control$radii[i+1],
                                       control$kernel.fun,
                                       normalised=control$normalised)
                }
                break;
            }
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
    Dalpha <- tcrossprod(diss,prototypes)
    ## this is slow
    nf <- 0.5*diag(prototypes%*%Dalpha)
    list(prototypes=prototypes,unit=classif,trace=tr$get(),
         cache=list(Dalpha=Dalpha,nf=nf))
}



#' @rdname fit_som
#' @noRd
#' @export
fit_som.dist <- function(data,model,weights,keep_data,verbose,call) {
    if(model$assignment!="single") {
        abort_assignment(model$assignment,"dissimilarity data",call=call)
    }
    control <- model_control(model)
    init <- compute_init(model$init,data,model$grid,weights,call=call)
    prototypes <- init$prototypes
    if(is.null(init$D)) {
        diss <- as.matrix(data^2,diag=0)
    } else {
        diss <- init$D
    }
    data.norms <- NULL
    if(!is.null(init$data_norms)) {
        ## PCA initialisation
        extended <- TRUE
        data.norms <- init$data_norms
    } else if(!isTRUE(all.equal(rowSums(prototypes),rep(1,nrow(prototypes))))) {
        if(verbose) {
            cli::cli_inform("The initial prototypes do not sum to one: using
                             the extended relational formula.")
        }
        extended <- TRUE
        data.norms <- normsFromDist(diss)
    } else {
        extended <- FALSE
    }
    result <- switch(control$mode,
                     "stepwise"=fastRelationalsom.lowlevel.R(model$grid,diss,
                         prototypes,weights,control,extended,data.norms),
                     "continuous"=fastRelationalsom.lowlevelcontinuous.R(
                         model$grid,diss,prototypes,weights,control,extended,
                         data.norms))
    if(verbose) {
        report_training(result$trace,model)
    }
    new_som_fit(model,result$prototypes,result$unit,result$trace,
                data=if(keep_data) data,weights=if(keep_data) weights,
                cache=result$cache,class="som_relational")
}

#' @rdname as.dist.som_numeric
#' @export
as.matrix.som_relational <- function(x,...) {
    predist <- x$prototypes%*%x$cache$Dalpha
    thedist <- sweep(predist,1,x$cache$nf,"-")
    thedist <- sweep(thedist,2,x$cache$nf,"-")
    relational.sqrt(thedist)
}



#' @rdname as.dist.som_numeric
#' @method as.dist som_relational
#' @export
as.dist.som_relational <- function(x,FUN=NULL) {
    as.dist(as.matrix(x))
}
