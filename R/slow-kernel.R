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
