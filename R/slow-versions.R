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
#'   section "Neighbourhood kernels" of `som_model()`).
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
#' (see the section "Neighbourhood kernels" of `som_model()`).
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
    distances <- cross_distances(prototypes,data)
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
    distances <- cross_distances(prototypes,data)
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
#' R reference version of `fit()` for vector data, in the `"stepwise"`
#' annealing mode only.
#'
#' @inheritParams fit.som_model
#' @returns As `fit()`.
#' @noRd
fit_som_R <- function(object,data,weights=NULL,keep_data=TRUE,
                      verbose=FALSE) {
    validate_som_model(object)
    check_flag(keep_data)
    check_flag(verbose)
    if(object$algorithm$annealing=="continuous") {
        cli::cli_abort("The {.val continuous} annealing mode is not implemented
                        in {.fn fit_som_R}",
                       class = "yasomi_error_unsupported")
    }
    data <- prepare_data(data)
    if(!is.null(weights)) {
        check_weights(weights,nrow(data))
    }
    prototypes <- compute_init(object$init,data,object$grid,weights)$prototypes
    result <- batchsom_lowlevel_R(object$grid,data,prototypes,weights,
                                  model_control(object))
    if(verbose) {
        report_training(result$trace,object)
    }
    new_som_fit(object,result$prototypes,result$unit,result$trace,
                data=if(keep_data) data,weights=if(keep_data) weights,
                class="som_numeric")
}

#' Batch SOM training loop for vector data (R version)
#'
#' R reference version of `batchsom_lowlevel()`. As the compiled code, it moves to
#' the next radius when the assignments no longer change or after
#' `control$max.iter` epochs.
#'
#' @inheritParams batchsom_lowlevel
#' @param control the training parameters given by `model_control()`.
#' @returns As `batchsom_lowlevel()`.
#' @noRd
batchsom_lowlevel_R <- function(somgrid,data,prototypes,weights,control) {
    data <- as.matrix(data)
    classif <- rep(NA,nrow(data))
    tr <- trace_recorder()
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
            tr$add(i,control$radii[i],j,error,noChange)
            ## prepare next iteration when the partition is stable or when
            ## the last iteration is reached (as in the compiled code)
            if(noChange || j == control$max.iter) {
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
    }
    if(!noChange) {
        ## final assignment (always in standard mode)
        bmus <- bmu.R(prototypes,data,weights)
        classif <- bmus$clusters
        tr$add(length(control$radii),control$radii[length(control$radii)],NA,bmus$error,FALSE)
    }
    list(prototypes=prototypes,unit=classif,trace=tr$get())
}

