#' Random initial prototypes for vector data
#'
#' Implements the random initialisations (see `som_init_random()`) for vector data, also used by
#' `batchkmeans.default()`.
#'
#' @param data a matrix or data frame of observations.
#' @param nb the number of prototypes.
#' @param method the initialisation method, `"prototypes"`, `"random"` or
#'   `"cluster"` (see `compute_init()`).
#' @param weights optional weights of the observations.
#' @returns A matrix of `nb` prototypes, one per row.
#' @noRd
prototypes.random <- function(data,nb,method=c("prototypes","random","cluster"),
                              weights) {
    method <- match.arg(method)
    data <- as.matrix(data)
    nb.data <- nrow(data)
    if(method=="prototypes" || (method=="cluster" && nb>=nb.data)) {
        if(missing(weights) || is.null(weights)) {
            data[sample(nb.data,size=nb,replace=nb>nb.data),]
        } else {
            data[sample(nb.data,size=nb,replace=nb>nb.data,prob=weights),]
        }
    } else if(method=="random") {
        ## weights do not need to be taken into account here
        result <- matrix(0,ncol=ncol(data),nrow=nb)
        for(i in 1:ncol(data)) {
            therange <- range(data[,i])
            result[,i] <- runif(nb,min=therange[1],max=therange[2])
        }
        result
    } else {
        ## nb <nb.data
        result <- matrix(0,ncol=ncol(data),nrow=nb)
        if(missing(weights) || is.null(weights)) {
            clusters <- cut(sample(nb.data),nb,labels=FALSE,include.lowest=TRUE)
            for(i in 1:nb) {
                result[i,] <- colMeans(as.matrix(data[clusters==i,],ncol=ncol(data)))
            }
        } else {
            totalWeight <- sum(weights)
            subsets <- sample(nb.data)
            breaks <- seq(from=0,to=totalWeight,length.out=nb+1)
            sums <- cumsum(weights[subsets])
            for(i in 1:nb) {
                the.subset <- subsets[sums>breaks[i] & sums<=breaks[i+1]]
                result[i,] <- apply(sweep(matrix(data[the.subset,],ncol=ncol(data)),1,weights[the.subset],"*"),2,sum)/sum(weights[the.subset])
            }
        }
        result
    }
}



#' Batch k-means clustering of vector data
#'
#' The default method of [batchkmeans()] clusters vector data (a matrix or a
#' data frame of observations) with the standard batch k-means algorithm
#' (Lloyd's algorithm).
#'
#' @inheritParams batchkmeans
#' @param data a matrix or data frame of observations.
#' @param prototypes a matrix of initial prototypes, with as many columns as
#'   `data` and `ncenters` rows. If missing, they are computed by the method
#'   given by `init`.
#' @param max.iter the maximum number of iterations (75 by default).
#' @param ... not used.
#' @returns An object of class `"batchkmeansnum"` and `"batchkmeans"`: a list
#'   with the components described in [batchkmeans()], where `prototypes` is
#'   a matrix holding the coordinates of the prototypes. When `keepdata` is
#'   `TRUE`, `weights` holds the weights of the data points, 1 for each
#'   observation when `weights` is missing.
#' @seealso [stats::kmeans()] for the implementations of the stats package.
#' @family k-means
#' @examples
#' # inspired by the examples of kmeans() in the stats package
#' X <- cbind(rnorm(200, mean = 2, sd = 0.35), rnorm(200, mean = -1, sd = 0.35))
#' Y <- cbind(runif(200, min = -1.5, max = -0.75), runif(200, min = 0, max = 0.5))
#' Z <- cbind(rnorm(200, sd = 0.15), rnorm(200, sd = 0.5))
#' M <- matrix(c(sin(pi / 4), cos(pi / 4), -cos(pi / 4), sin(pi / 4)), ncol = 2)
#' U <- scale(rbind(X, Y, Z %*% M + c(rep(0.25, 200), rep(-0.5, 200))))
#'
#' km <- batchkmeans(U, 3)
#' plot(U, col = km$classif, cex = 0.5)
#' points(km$prototypes, col = 1:3, pch = 20, cex = 2)
#' @export
batchkmeans.default <- function(data,ncenters,
                                init=c("prototypes","random","cluster"),
                                prototypes,weights,max.iter=75,
                                verbose=FALSE,keepdata=TRUE,...) {
    check_count(ncenters)
    check_count(max.iter)
    check_flag(verbose)
    check_flag(keepdata)
    if(!missing(weights)) {
        check_weights(weights,nrow(data))
    }
    if(missing(prototypes)) {
        prototypes <- prototypes.random(data,ncenters,init,weights)
    } else {
        check_dimension(prototypes,ncol(data),"one column per variable of {.arg data}",
                        rows=FALSE)
        check_dimension(prototypes,ncenters,"{.arg ncenters} rows")
    }
    if(missing(weights)) {
        weights <- rep(1,nrow(data))
    }
    classif <- rep(NA,nrow(data))
    tr <- trace_recorder()
    errors <- rep(NA,max.iter)
    for(i in 1:max.iter) {
        bmus <- bmu(prototypes,data,weights)
        nclassif <- bmus$clusters
        noChange <- identical(classif,nclassif)
        classif <- nclassif
        errors[i] <- bmus$error
        tr$add(1,NA,i,errors[i],noChange)
        if(noChange) {
            break;
        }
        ## prototypes update (this is slow)
        for(i in 1:ncenters) {
            theclass <- classif==i
            prototypes[i,] <- apply(sweep(data[theclass,],1,weights[theclass],"*"),2,sum)/sum(weights[theclass])
        }
    }
    if(!noChange) {
        bmus <- bmu(prototypes,data,weights)
        classif <- bmus$clusters
        errors <- c(errors,bmus$errors)
        warn_kmeans_not_stable(max.iter)
        tr$add(1,NA,NA,bmus$error,FALSE)
    } else {
        errors <- errors[!is.na(errors)]
    }
    if(verbose) {
        report_kmeans(tr$get(),noChange)
    }
    res <- list(prototypes=prototypes,classif=classif,errors=errors)
    if(keepdata) {
        res$data  <- data
        res$weights <- weights
    }
    class(res) <- c("batchkmeansnum","batchkmeans")
    res

}

#' @rdname quantisation_error
#' @export
quantisation_error.batchkmeans <- function(object,new_data=NULL,...) {
    if(!is.null(new_data)) {
        cli::cli_abort(
            "{.fn quantisation_error} cannot use new data with a k-means
             clustering",
            class = "yasomi_error_unsupported")
    }
    rlang::check_dots_empty()
    object$errors[length(object$errors)]
}

#' Random initial prototypes as convex combinations of the observations
#'
#' Implements the random initialisations (see `som_init_random()`) for dissimilarity and kernel
#' data, also used by `batchkmeans.kernelmatrix()`.
#'
#' @param data a dissimilarity or kernel matrix.
#' @inheritParams prototypes.random
#' @returns A matrix of `nb` rows, the coefficients of the prototypes over
#'   the observations (each row sums to one).
#' @noRd
convex.prototypes.random <- function(data,nb,
                                     method=c("prototypes","random","cluster"),
                                     weights) {
    method <- match.arg(method)
    nb.data <- nrow(data)
    if(method=="prototypes" || (method=="cluster" && nb>=nb.data)) {
        protos <- matrix(0,ncol=nb.data,nrow=nb)
        if(missing(weights) || is.null(weights)) {
            protos[cbind(1:nb,sample(nb.data,size=nb,replace=nb>nb.data))] <- 1
        } else {
            protos[cbind(1:nb,sample(nb.data,size=nb,replace=nb>nb.data,prob=weights))] <- 1
        }
    } else if(method=="random") {
        if(missing(weights) || is.null(weights)) {
            protos <- matrix(runif(nb.data*nb),ncol=nb.data,nrow=nb)
        } else {
            protos <- matrix(runif(nb.data*nb,max=rep(weights,each=nb)),ncol=nb.data,nrow=nb)
        }
        protos <- sweep(protos,1,rowSums(protos),"/")
    } else {
        ## nb <nb.data
        protos <- matrix(0,ncol=nb.data,nrow=nb)
        if(missing(weights) || is.null(weights)) {
            clusters <- cut(sample(nb.data),nb,labels=FALSE,include.lowest=TRUE)
            protos[cbind(clusters,1:nb.data)] <- 1
            protos <- sweep(protos,1,rowSums(protos),"/")
        } else {
            totalWeight <- sum(weights)
            subsets <- sample(nb.data)
            breaks <- seq(from=0,to=totalWeight,length.out=nb+1)
            sums <- cumsum(weights[subsets])
            for(i in 1:nb) {
                the.subset <- subsets[sums>breaks[i] & sums<=breaks[i+1]]
                protos[i,the.subset] <- weights[the.subset]
            }
            protos <- sweep(protos,1,rowSums(protos),"/")
        }
    }
    protos
}

#' Best matching units of the next kernel k-means prototypes
#'
#' The k-means version of `fastKernelsombmu()`: the prototypes are the
#' centres of mass of the clusters in the feature space.
#' `weightedFastKernelKmeansbmu()` weights the observations.
#'
#' @param cluster the current cluster of each observation.
#' @param nclust the number of clusters.
#' @param K the kernel matrix.
#' @param weights the weights of the observations.
#' @returns As `fastKernelsombmu()`.
#' @noRd
fastKernelKmeansbmu <- function(cluster,nclust,K) {
###FIXME: could be faster (e.g., only diag(ps$bips) is needed)
    ps <- partialSums(cluster,nclust,K)
    csize <- table(factor(cluster,levels=1:nclust))
    Kp <- sweep(ps$ps,1,csize,"/")
    pnorms <- diag(ps$bips)/(csize^2)
    predistances <- sweep(-2*Kp,1,pnorms,"+")
    bmu <- apply(predistances,2,which.min)
    error <- mean(predistances[cbind(bmu,1:length(bmu))]+diag(K))
    list(clusters=bmu,error=error,Kp=t(Kp),pnorms=pnorms)
}

#' @rdname fastKernelKmeansbmu
#' @noRd
weightedFastKernelKmeansbmu <- function(cluster,nclust,K,weights) {
###FIXME: could be faster (e.g., only diag(ps$bips) is needed)
    ps <- weightedPartialSums(cluster,nclust,K,weights)
    csize <- tapply(weights,factor(cluster,levels=1:nclust),sum)
    Kp <- sweep(ps$ps,1,csize,"/")
    pnorms <- diag(ps$bips)/(csize^2)
    predistances <- sweep(-2*Kp,1,pnorms,"+")
    bmu <- apply(predistances,2,which.min)
    error <- sum(weights*(predistances[cbind(bmu,1:length(bmu))]+diag(K)))/sum(weights)
    list(clusters=bmu,error=error,Kp=t(Kp),pnorms=pnorms)
}



#' Batch kernel k-means clustering
#'
#' The `"kernelmatrix"` method of [batchkmeans()] implements the kernel
#' k-means: the observations are (implicitly) mapped to the feature space
#' induced by the kernel, in which a batch k-means is applied.
#'
#' @inheritParams batchkmeans
#' @param data a kernel matrix, an object of class `"kernelmatrix"` (see
#'   [as.kernelmatrix()]).
#' @param prototypes a matrix of initial prototypes, with `ncenters` rows and
#'   one column per observation: each row holds the coefficients of the
#'   prototype as a linear combination of the images of the observations in
#'   the feature space. If missing, they are computed by the method given by
#'   `init`.
#' @param max.iter the maximum number of iterations (75 by default).
#' @param ... not used.
#' @returns An object of class `"kernelbatchkmeans"` and `"batchkmeans"`: a
#'   list with the components described in [batchkmeans()], where
#'   `prototypes` is a matrix holding the coefficients of the prototypes over
#'   the observations (each row sums to one).
#' @seealso [fit()] for the kernel self-organising map,
#'   which provides both a clustering and a visualisation.
#' @family k-means
#' @examples
#' # inspired by the examples of kmeans() in the stats package
#' X <- cbind(rnorm(200, mean = 2, sd = 0.35), rnorm(200, mean = -1, sd = 0.35))
#' Y <- cbind(runif(200, min = -1.5, max = -0.75), runif(200, min = 0, max = 0.5))
#' Z <- cbind(rnorm(200, sd = 0.15), rnorm(200, sd = 0.5))
#' M <- matrix(c(sin(pi / 4), cos(pi / 4), -cos(pi / 4), sin(pi / 4)), ncol = 2)
#' U <- scale(rbind(X, Y, Z %*% M + c(rep(0.25, 200), rep(-0.5, 200))))
#'
#' km <- batchkmeans(as.kernelmatrix(tcrossprod(U)), 3)
#' plot(U, col = km$classif, cex = 0.5)
#'
#' # the prototypes in the original space
#' points(km$prototypes %*% U, col = 1:3, pch = 20, cex = 2)
#' @export
batchkmeans.kernelmatrix <- function(data,ncenters,
                                     init=c("prototypes","random","cluster"),
                                     prototypes,weights,max.iter=75,
                                     verbose=FALSE,keepdata=TRUE,...) {
    check_count(ncenters)
    check_count(max.iter)
    check_flag(verbose)
    check_flag(keepdata)
    if(!missing(weights)) {
        check_weights(weights,nrow(data))
    }
    if(missing(prototypes)) {
        prototypes <- convex.prototypes.random(data,ncenters,init,weights)
    } else {
        check_dimension(prototypes,ncol(data),"one column per observation of {.arg data}",
                        rows=FALSE)
        check_dimension(prototypes,ncenters,"{.arg ncenters} rows")
    }
    if(missing(weights)) {
        weights <- NULL
    }
    classif <- rep(NA,nrow(data))
    tr <- trace_recorder()
    errors <- rep(NA,max.iter)
    ## initialisation round
    bmus <- kernelsombmu(prototypes,data,weights)
    classif <- bmus$clusters
    errors[1] <- bmus$error
    tr$add(1,NA,1,bmus$error,FALSE)
    for(i in 2:max.iter) {
        if(is.null(weights)) {
            bmus <- fastKernelKmeansbmu(classif,ncenters,data)
        } else {
            bmus <- weightedFastKernelKmeansbmu(classif,ncenters,data,weights)
        }
        nclassif <- bmus$clusters
        noChange <- identical(classif,nclassif)
        classif <- nclassif
        errors[i] <- bmus$error
        tr$add(1,NA,i,errors[i],noChange)
        if(noChange) {
            break;
        }
    }
    ## for latter use
    if(is.null(weights)) {
        csize <- table(factor(classif,levels=1:ncenters))
        for(i in 1:ncenters) {
            prototypes[i,] <- (classif==i)/csize[i]
        }
    } else {
        csize <- tapply(weights,factor(classif,levels=1:ncenters),sum)
        for(i in 1:ncenters) {
            mask <- classif==i
            prototypes[i,mask] <- weights[mask]/csize[i]
            prototypes[i,!mask] <- 0
        }
    }
###FIXME: this is slow
    Kp <- tcrossprod(data,prototypes)
    pnorms <- double(nrow(prototypes))
    for(i in 1:length(pnorms)) {
        pnorms[i] <- c(prototypes[i,]%*%Kp[,i])
    }
    if(!noChange) {
        if(is.null(weights)) {
            bmus <- fastKernelKmeansbmu(classif,ncenters,data)
        } else {
            bmus <- weightedFastKernelKmeansbmu(classif,ncenters,data,weights)
        }
        classif <- bmus$clusters
        errors <- c(errors,bmus$errors)
        warn_kmeans_not_stable(max.iter)
        tr$add(1,NA,NA,bmus$error,FALSE)
    } else {
        errors <- errors[!is.na(errors)]
    }
    if(verbose) {
        report_kmeans(tr$get(),noChange)
    }
    res <- list(prototypes=prototypes,classif=classif,errors=errors,Kp=Kp,pnorms=pnorms)
    if(keepdata) {
        res$data  <- data
        res$weights <- weights
    }
    class(res) <- c("kernelbatchkmeans","batchkmeans")
    res
}


#' Warn that a batch k-means did not reach a stable partition
#'
#' @param max.iter the maximal number of iterations.
#' @param call the environment of the call, for the warning message.
#' @returns `NULL`, invisibly.
#' @noRd
warn_kmeans_not_stable <- function(max.iter,call=rlang::caller_env()) {
    cli::cli_warn(c("The clustering did not reach a stable partition",
                    "i" = "The partition still changed after {max.iter}
                           iteration{?s}: increase {.arg max.iter}."),
                  class="yasomi_warning_not_stable",call=call)
    invisible(NULL)
}

#' Describe a batch k-means clustering
#'
#' Print method for the results of [batchkmeans()]: the number of clusters
#' and of observations, the number of iterations and the final quantisation
#' error.
#'
#' @param x the result of [batchkmeans()], an object of class
#'   `"batchkmeans"`.
#' @param ... not used.
#' @returns `print()` returns `x` invisibly and `format()` a character vector.
#' @family k-means
#' @examples
#' km <- batchkmeans(scale(iris[1:4]), 3)
#' km
#' @export
format.batchkmeans <- function(x,...) {
    kind <- if(inherits(x,"kernelbatchkmeans")) "Kernel batch" else "Batch"
    cli::cli_format_method({
        cli::cli_h2("{kind} k-means clustering")
        cli::cli_ul()
        cli::cli_li("{.val {nrow(x$prototypes)}} clusters of {.val
                     {length(x$classif)}} observations.")
        cli::cli_li("Quantisation error: {.val {signif(x$errors[length(x$errors)],
                     6)}}, after {.val {length(x$errors)}} iteration{?s}.")
        cli::cli_end()
    })
}

#' @rdname format.batchkmeans
#' @export
print.batchkmeans <- function(x,...) {
    cat(format(x,...),sep="\n")
    invisible(x)
}
