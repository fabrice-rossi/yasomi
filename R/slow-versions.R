#' Neighbourhood influences between the units of a prior structure
#'
#' R reference version of `neighborhood()` in `src/neighborhood.cpp`.
#'
#' @param somgrid the prior structure, with its `dist` component.
#' @param R the radius.
#' @param kernel the neighbourhood kernel, one of `kernel.gaussian()`,
#'   `kernel.linear()` and `kernel.zeroone()`.
#' @param normalised whether each row is divided by its sum.
#' @returns The square matrix of the influences between the units (see the
#'   section "Neighbourhood kernels" of `batchsom()`).
#' @noRd
neighborhood <- function(somgrid,R,kernel,normalised=TRUE) {
    raw <- kernel(R,somgrid$dist)
    if(normalised) {
        sweep(raw,1,rowSums(raw),"/")
    } else {
        raw
    }
}

#' Neighbourhood kernels
#'
#' R reference versions of the neighbourhood kernels of `src/neighborhood.cpp`
#' (see the section "Neighbourhood kernels" of `batchsom()`).
#'
#' @param R the radius.
#' @param x distances in the prior structure.
#' @returns The influences, with the shape of `x`.
#' @noRd
kernel.gaussian <- function(R,x) {
    exp(-4.605170185988090914009*(x/(R+1))^2)
}

#' @rdname kernel.gaussian
#' @noRd
kernel.linear <- function(R,x) {
    pre <- ifelse(x<R+1,1-x/(R+1),0)
    if(is.matrix(x)) {
        matrix(pre,ncol=ncol(x),nrow=nrow(x))
    } else {
        pre
    }
}

#' @rdname kernel.gaussian
#' @noRd
kernel.zeroone <- function(R,x) {
    ifelse(x<=R,1,0)
}

#' Best matching units of vector data (R version)
#'
#' R reference version of `bmu()`.
#'
#' @inheritParams bmu
#' @returns As `bmu()`.
#' @noRd
bmu.R <- function(prototypes,data,weights) {
    distances <- dist(prototypes,data)
    clusters <- apply(distances,2,which.min)
    if(missing(weights)|| is.null(weights)) {
        error <- mean(distances[cbind(clusters,1:length(clusters))]^2)
    } else {
        error <- sum(weights*distances[cbind(clusters,1:length(clusters))]^2)/sum(weights)
    }
    list(clusters=clusters,error=error)
}

#' Best matching units with Heskes' rule (R version)
#'
#' R reference version of `bmu.heskes()`.
#'
#' @inheritParams bmu.heskes
#' @returns As `bmu.heskes()`.
#' @noRd
bmu.heskes.R <- function(prototypes,data,nv,weights) {
    distances <- dist(prototypes,data)
    dnv <- nv%*%(distances^2)
    clusters <- apply(dnv,2,which.min)
    if(missing(weights) || is.null(weights)) {
        error <- mean(distances[cbind(clusters,1:length(clusters))]^2)
    } else {
        error <- sum(weights*distances[cbind(clusters,1:length(clusters))]^2)/sum(weights)
    }
    list(clusters=clusters,error=error)
}

#' Batch SOM for vector data (R version)
#'
#' R reference version of `batchsom.default()`, in the `"stepwise"`
#' annealing mode only.
#'
#' @inheritParams batchsom.default
#' @returns As `batchsom.default()`, except that `weights` is `NULL` when
#'   missing.
#' @noRd
batchsom_R <- function(data,somgrid,init=c("pca","random"),prototypes,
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
    if(control$mode=="continuous") {
        cli::cli_abort("The {.val continuous} annealing mode is not implemented
                        in {.fn batchsom_R}",
                       class = "yasomi_error_unsupported")
    }
    control$kernel.fun <- switch(control$kernel,"gaussian"=kernel.gaussian,"linear"=kernel.linear,"zeroone"=kernel.zeroone)

    if(!missing(weights)) {
        check_weights(weights,nrow(data))
    } else {
        weights=NULL
    }
    if(missing(prototypes)) {
        ## initialisation based on the value of init
        init <- match.arg(init)
        args <- list(...)
        params <- c(list(data=data,somgrid=somgrid),args)
        prototypes <- switch(init,
                             "pca"=do.call("sominit.pca",params)$prototypes,
                             "random"=do.call("sominit.random",params))
    } else {
        check_dimension(prototypes,ncol(data),
                        "one column per variable of {.arg data}",rows=FALSE)
    }
    ## distances?
    if(is.null(somgrid$dist)) {
        somgrid$dist <- as.matrix(dist(somgrid$pts,method="Euclidean"),diag=0)
    }
    pre <- batchsom_lowlevel_R(somgrid,data,prototypes,
                               weights,control,verbose)
    pre$control <- control
    if(keepdata) {
        pre$data  <- data
        pre$weights <- weights
   }
    pre
}

#' Batch SOM training loop for vector data (R version)
#'
#' R reference version of `batchsom_lowlevel()`. As the compiled code, it moves to
#' the next radius when the assignments no longer change or after
#' `control$max.iter` epochs.
#'
#' @inheritParams batchsom_lowlevel
#' @param control the training parameters given by `batchsom_control()`,
#'   with the kernel function (`kernel.fun`, see `kernel.gaussian()`).
#' @param verbose whether to report the progress of the training.
#' @returns As `batchsom_lowlevel()`.
#' @noRd
batchsom_lowlevel_R <- function(somgrid,data,prototypes,weights,control,
                                verbose) {
    data <- as.matrix(data)
    classif <- rep(NA,nrow(data))
    errors <- vector("list",length(control$radii))
    nv <- neighborhood(somgrid,control$radii[1],control$kernel.fun,normalised=control$normalised)
    for(i in 1:length(control$radii)) {
        for(j in 1:control$max.iter) {
            if(control$assignment == "single") {
                bmus <- bmu.R(prototypes,data,weights)
            } else {
                bmus <- bmu.heskes.R(prototypes,data,nv,weights)
            }
            nclassif <- bmus$clusters
            noChange <- identical(classif,nclassif)
            classif <- nclassif
            error <- bmus$error
            if(verbose) {
                print(paste(i,j,error))
            }
            errors[[i]] <- c(errors[[i]],error)
            ## prepare next iteration when the partition is stable or when
            ## the last iteration is reached (as in the compiled code)
            if(noChange || j == control$max.iter) {
                if(verbose && noChange) {
                    print(paste("radius:",control$radii[i],"iteration",j,"is stable, decreasing radius"))
                }
                ## update the weights
                if(i<length(control$radii)) {
                    nv <- neighborhood(somgrid,control$radii[i+1],control$kernel.fun,normalised=control$normalised)
                } else {
                    break;
                }
            }
            if(is.null(weights)) {
                nvcl <- nv[,classif]
            } else {
                nvcl <- sweep(nv[,classif],2,weights,"*")
            }
            normed <- rowSums(nvcl)
            mask <- (1:length(normed))[normed>control$cut]
            prototypes[mask,] <- sweep(nvcl%*%data,1,normed,"/")[mask,]
            if(noChange) {
                break;
            }
        }
        if(!noChange && verbose) {
            print(paste("warning: can't reach a stable configuration with radius",i))
        }
    }
    if(!noChange) {
        ## final assignment (always in standard mode)
        bmus <- bmu.R(prototypes,data,weights)
        classif <- bmus$clusters
        errors[[length(control$radii)]] <- c(errors[[length(control$radii)]],bmus$error)
    }
    res <- list(somgrid=somgrid,prototypes=prototypes,classif=classif,
                errors=unlist(errors))
    class(res) <- c("somnum","som")
    res
}

