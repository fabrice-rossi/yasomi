#' Specify a batch k-means clustering
#'
#' `kmeans_model()` specifies a batch k-means clustering, which [fit()] then
#' applies to data. The batch k-means (Lloyd's algorithm) alternates the
#' assignment of the observations to their closest prototype and the
#' replacement of each prototype by the centre of mass of its cluster, until
#' the partition is stable.
#'
#' [fit()] implements the batch k-means for two data representations:
#'
#' - a matrix or a data frame of observations, for the standard k-means;
#' - a kernel matrix (a `"kernel_matrix"` object, see [as_kernel_matrix()]), for
#'   the kernel k-means, which (implicitly) clusters the data in the feature
#'   space induced by the kernel. The prototypes are then represented by
#'   their coefficients over the observations.
#'
#' The initial prototypes are chosen at random by default
#' ([som_init_random()], random observations), or given as a matrix (one
#' row per cluster) or with [som_init_given()]. The `"partition"` and
#' `"uniform"` random methods of [som_init_random()] are also available; the
#' PCA initialisation, which needs a prior structure, is not.
#'
#' @param k the number of clusters.
#' @param init the initialisation of the prototypes: an object created by
#'   [som_init_random()] or [som_init_given()], or a matrix of initial
#'   prototypes (see Details).
#' @param max_iter the maximum number of iterations.
#' @returns An object of class `"kmeans_model"`, a list with components `k`,
#'   `init` and `max_iter`.
#' @seealso [som_model()] for self-organising maps, which provide both a
#'   clustering and a visualisation; [stats::kmeans()] for the
#'   implementations of the stats package.
#' @family k-means
#' @examples
#' # inspired by the examples of kmeans() in the stats package
#' X <- cbind(rnorm(200, mean = 2, sd = 0.35), rnorm(200, mean = -1, sd = 0.35))
#' Y <- cbind(runif(200, min = -1.5, max = -0.75), runif(200, min = 0, max = 0.5))
#' Z <- cbind(rnorm(200, sd = 0.15), rnorm(200, sd = 0.5))
#' M <- matrix(c(sin(pi / 4), cos(pi / 4), -cos(pi / 4), sin(pi / 4)), ncol = 2)
#' U <- scale(rbind(X, Y, Z %*% M + c(rep(0.25, 200), rep(-0.5, 200))))
#'
#' model <- kmeans_model(3)
#' model
#' km <- fit(model, U)
#' km
#' plot(U, col = km$cluster, cex = 0.5)
#' points(km$prototypes, col = 1:3, pch = 20, cex = 2)
#'
#' # the kernel k-means, with the linear kernel
#' kkm <- fit(model, as_kernel_matrix(tcrossprod(U)))
#' plot(U, col = kkm$cluster, cex = 0.5)
#' # the prototypes in the original space
#' points(kkm$prototypes %*% U, col = 1:3, pch = 20, cex = 2)
#' @export
kmeans_model <- function(k, init = som_init_random(), max_iter = 75) {
  check_count(k)
  check_count(max_iter)
  init <- as_som_init(init)
  if (inherits(init, "som_init_pca")) {
    cli::cli_abort(
      c("The k-means cannot use the PCA initialisation",
        "i" = "It needs a prior structure: use {.fn som_init_random} or
          give the initial prototypes."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  if (inherits(init, "som_init_given")) {
    check_dimension(init$prototypes, k, "one row per cluster",
      arg = "init"
    )
  }
  structure(list(k = k, init = init, max_iter = max_iter),
    class = "kmeans_model"
  )
}

#' Fit a batch k-means clustering to data
#'
#' The [fit()] method for the specifications created by [kmeans_model()]:
#' clusters `data` with the batch k-means or, for a kernel matrix, with the
#' kernel k-means.
#'
#' A warning of class `"yasomi_warning_not_stable"` is given when the
#' partition is not stable after `max_iter` iterations: the final partition
#' is then the assignment of the observations to the last prototypes.
#'
#' @param object a k-means specification, created by [kmeans_model()].
#' @param data the data to cluster: a numeric matrix or data frame of
#'   observations, or a kernel matrix (see [kmeans_model()]).
#' @param ... not used.
#' @param weights optional weights of the observations, which act as
#'   replication counts.
#' @param keep_data whether the data (and their weights) are kept in the
#'   result.
#' @param verbose whether to report the quantisation error of each iteration
#'   at the end of the clustering, in a message of class
#'   `"yasomi_message_training"`.
#' @returns An object of class `"kmeans_fit"` and `"kmeans_numeric"` or
#'   `"kmeans_kernel"`: a list with components
#'
#'   - `model`: the specification;
#'   - `prototypes`: the prototypes, one per row (coefficients over the
#'     observations for the kernel k-means);
#'   - `cluster`: the cluster of each observation, an integer vector;
#'   - `trace`: the training trace, a data frame with one row per
#'     assignment of the observations, whose `error` column holds the
#'     quantisation error (see [quantisation_error()]);
#'   - `data`, `weights`: the data and the weights (`NULL` without weights),
#'     when `keep_data` is `TRUE`;
#'   - `cache`: for the kernel k-means, intermediate results (`Kp`, the
#'     kernel products between the observations and the prototypes, and
#'     `pnorms`, the squared norms of the prototypes).
#' @family k-means
#' @examples
#' km <- fit(kmeans_model(3), scale(iris[1:4]))
#' km
#' table(km$cluster, iris$Species)
#' @export
fit.kmeans_model <- function(object, data, ..., weights = NULL,
                             keep_data = TRUE, verbose = FALSE) {
  rlang::check_dots_empty()
  if (!inherits(object, "kmeans_model")) {
    cli::cli_abort(
      c("{.arg object} must be a k-means specification created by
        {.fn kmeans_model}",
        "x" = "{.arg object} is {.obj_type_friendly {object}}."
      )
    )
  }
  check_flag(keep_data)
  check_flag(verbose)
  data <- prepare_data(data)
  if (inherits(data, "dist")) {
    cli::cli_abort(
      c("The k-means cannot cluster dissimilarity data",
        "i" = "Turn the dissimilarities into a kernel with
          {.fn as_kernel_matrix} for the kernel k-means."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  if (!is.null(weights)) {
    check_weights(weights, data_size(data))
  }
  kernel <- inherits(data, "kernel_matrix")
  prototypes <- kmeans_init(object, data, weights)
  loop <- if (kernel) kmeans_kernel_lowlevel else kmeans_numeric_lowlevel
  result <- loop(data, prototypes, weights, object$max_iter)
  if (verbose) {
    report_kmeans(result$trace, result$stable)
  }
  structure(
    list(
      model = object, prototypes = result$prototypes,
      cluster = as.integer(result$cluster), trace = result$trace,
      data = if (keep_data) data, weights = if (keep_data) weights,
      cache = result$cache
    ),
    class = c(if (kernel) "kmeans_kernel" else "kmeans_numeric", "kmeans_fit")
  )
}

#' Initial prototypes of a k-means
#'
#' @param model a k-means specification.
#' @param data the data, a numeric matrix or a kernel matrix.
#' @param weights the weights of the observations, or `NULL`.
#' @param call the environment of the call, for the error messages.
#' @returns The matrix of the initial prototypes.
#' @noRd
kmeans_init <- function(model, data, weights, call = rlang::caller_env()) {
  init <- model$init
  kernel <- inherits(data, "kernel_matrix")
  if (inherits(init, "som_init_random")) {
    method <- switch(init$method,
      observations = "prototypes",
      partition = "cluster",
      uniform = "random"
    )
    if (kernel) {
      convex.prototypes.random(data, model$k, method, weights)
    } else {
      prototypes.random(data, model$k, method, weights)
    }
  } else {
    type <- data_type(data)
    if (!is.null(init$type) && init$type != type) {
      cli::cli_abort(
        c("The initial prototypes must come from a map fitted to the same
          type of data",
          "x" = "They come from a map fitted to {type_description(init$type)},
          but {.arg data} holds {type_description(type)}."
        ),
        class = "yasomi_error_unsupported",
        call = call
      )
    }
    if (kernel) {
      check_dimension(init$prototypes, data_size(data),
        "one column per observation of {.arg data}",
        rows = FALSE, arg = "init", call = call
      )
    } else {
      check_dimension(init$prototypes, ncol(data),
        "one column per variable of {.arg data}",
        rows = FALSE, arg = "init", call = call
      )
    }
    init$prototypes
  }
}

#' Describe a batch k-means specification or clustering
#'
#' Print methods for the specifications created by [kmeans_model()] and the
#' clusterings returned by [fit()][fit.kmeans_model()]: the number of
#' clusters and, for a clustering, of observations, the number of iterations
#' and the final quantisation error.
#'
#' @param x a k-means specification (class `"kmeans_model"`) or clustering
#'   (class `"kmeans_fit"`).
#' @param ... not used.
#' @returns `print()` returns `x` invisibly and `format()` a character vector.
#' @family k-means
#' @examples
#' model <- kmeans_model(3)
#' model
#' fit(model, scale(iris[1:4]))
#' @export
format.kmeans_model <- function(x, ...) {
  cli::cli_format_method({
    cli::cli_h2("Batch k-means specification")
    cli::cli_ul()
    cli::cli_li("{.val {x$k}} clusters, at most {.val {x$max_iter}}
      iteration{?s}.")
    cli::cli_li("Initialisation: {init_description(x$init)}.")
    cli::cli_end()
  })
}

#' @rdname format.kmeans_model
#' @export
print.kmeans_model <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' @rdname format.kmeans_model
#' @export
format.kmeans_fit <- function(x, ...) {
  kind <- if (inherits(x, "kmeans_kernel")) "Kernel batch" else "Batch"
  n_iter <- nrow(x$trace)
  cli::cli_format_method({
    cli::cli_h2("{kind} k-means clustering")
    cli::cli_ul()
    cli::cli_li("{.val {nrow(x$prototypes)}} clusters of {.val
      {length(x$cluster)}} observations.")
    cli::cli_li("Quantisation error: {.val {signif(quantisation_error(x),
      6)}}, after {.val {n_iter}} iteration{?s}.")
    cli::cli_end()
  })
}

#' @rdname format.kmeans_model
#' @export
print.kmeans_fit <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Random initial prototypes for vector data
#'
#' Implements the random initialisations (see `som_init_random()`) for vector data, also used by
#' the k-means.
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



#' Batch k-means loops
#'
#' `kmeans_numeric_lowlevel()` runs the batch k-means (Lloyd's algorithm) on
#' vector data, `kmeans_kernel_lowlevel()` the kernel k-means.
#'
#' @param data a numeric matrix of observations, or a kernel matrix.
#' @param prototypes the initial prototypes, one per row (coefficients over
#'   the observations for the kernel k-means).
#' @param weights the weights of the observations, or `NULL`.
#' @param max_iter the maximum number of iterations.
#' @param call the environment of the call, for the warning.
#' @returns A list with components `prototypes`, `cluster` (the cluster of
#'   each observation), `trace` (the training trace, one row per
#'   assignment), `stable` (whether the partition is stable) and `cache`
#'   (`NULL`, or `Kp` and `pnorms` for the kernel k-means).
#' @noRd
kmeans_numeric_lowlevel <- function(data,prototypes,weights,max_iter,
                                    call=rlang::caller_env()) {
    ncenters <- nrow(prototypes)
    if(is.null(weights)) {
        weights <- rep(1,nrow(data))
    }
    classif <- rep(NA,nrow(data))
    tr <- trace_recorder()
    for(i in 1:max_iter) {
        bmus <- bmu(prototypes,data,weights)
        nclassif <- bmus$clusters
        noChange <- identical(classif,nclassif)
        classif <- nclassif
        tr$add(1,NA,i,bmus$error,noChange)
        if(noChange) {
            break;
        }
        ## prototypes update (this is slow)
        for(j in 1:ncenters) {
            theclass <- classif==j
            prototypes[j,] <- apply(sweep(data[theclass,],1,weights[theclass],"*"),2,sum)/sum(weights[theclass])
        }
    }
    if(!noChange) {
        bmus <- bmu(prototypes,data,weights)
        classif <- bmus$clusters
        warn_kmeans_not_stable(max_iter,call=call)
        tr$add(1,NA,NA,bmus$error,FALSE)
    }
    list(prototypes=prototypes,cluster=classif,trace=tr$get(),
         stable=noChange,cache=NULL)
}

#' @rdname quantisation_error
#' @export
quantisation_error.kmeans_fit <- function(object,new_data=NULL,...) {
    if(!is.null(new_data)) {
        cli::cli_abort(
            "{.fn quantisation_error} cannot use new data with a k-means
             clustering",
            class = "yasomi_error_unsupported")
    }
    rlang::check_dots_empty()
    object$trace$error[nrow(object$trace)]
}

#' Random initial prototypes as convex combinations of the observations
#'
#' Implements the random initialisations (see `som_init_random()`) for dissimilarity and kernel
#' data, also used by the kernel k-means.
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
    nb.data <- data_size(data)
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



#' @rdname kmeans_numeric_lowlevel
#' @noRd
kmeans_kernel_lowlevel <- function(data,prototypes,weights,max_iter,
                                   call=rlang::caller_env()) {
    ncenters <- nrow(prototypes)
    classif <- rep(NA,nrow(data))
    tr <- trace_recorder()
    ## initialisation round
    bmus <- kernelsombmu(prototypes,data,weights)
    classif <- bmus$clusters
    tr$add(1,NA,1,bmus$error,FALSE)
    noChange <- FALSE
    for(i in seq_len(max_iter - 1L) + 1L) {
        if(is.null(weights)) {
            bmus <- fastKernelKmeansbmu(classif,ncenters,data)
        } else {
            bmus <- weightedFastKernelKmeansbmu(classif,ncenters,data,weights)
        }
        nclassif <- bmus$clusters
        noChange <- identical(classif,nclassif)
        classif <- nclassif
        tr$add(1,NA,i,bmus$error,noChange)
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
        warn_kmeans_not_stable(max_iter,call=call)
        tr$add(1,NA,NA,bmus$error,FALSE)
    }
    list(prototypes=prototypes,cluster=classif,trace=tr$get(),
         stable=noChange,cache=list(Kp=Kp,pnorms=pnorms))
}

#' Warn that a batch k-means did not reach a stable partition
#'
#' @param max_iter the maximal number of iterations.
#' @param call the environment of the call, for the warning message.
#' @returns `NULL`, invisibly.
#' @noRd
warn_kmeans_not_stable <- function(max_iter,call=rlang::caller_env()) {
    cli::cli_warn(c("The clustering did not reach a stable partition",
                    "i" = "The partition still changed after {max_iter}
                           iteration{?s}: increase {.arg max_iter} in
                           {.fn kmeans_model}."),
                  class="yasomi_warning_not_stable",call=call)
    invisible(NULL)
}

