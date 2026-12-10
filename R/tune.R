#' Parameters of the tuning of a self-organising map
#'
#' `som.tunecontrol()` gathers the candidate values of the parameters
#' explored by [som.tune()] and its error criterion.
#'
#' `init`, `assignment`, `annealing` and `kernel` can hold several values,
#' and `radii` gives a range of initial radii: [som.tune()] compares all the
#' combinations. For instance, with the default values except
#' `kernel = c("gaussian", "linear")`, [som.tune()] fits 10 maps with the
#' Gaussian kernel and 10 maps with the linear kernel (one for each of the
#' 10 initial radii) and selects the best one.
#'
#' The error criterion is a function that takes a fitted map, as returned by
#' [batchsom()], and returns a number: [som.tune()] selects the map with the
#' lowest value. The criterion must not need new data, e.g.
#' [error.quantisation()] (default) or [error.kaskilagus()].
#'
#' @param somgrid the prior structure of the map, an object of class
#'   `"som_grid"` (see [som_grid()]).
#' @param init the initialisation methods of the prototypes, among `"pca"`
#'   (see [sominit.pca()]) and `"random"` (random observations, see
#'   [sominit.random()]).
#' @param ninit the number of random initialisations (relevant only with
#'   `init = "random"`).
#' @param assignment the assignment rules, among `"single"` and `"heskes"`
#'   (see [batchsom()]). They are currently ignored by [som.tune()], which
#'   always uses the `"single"` rule (see
#'   <https://github.com/fabrice-rossi/yasomi/issues/30>).
#' @param radii the range of the initial radii to explore, a vector of two
#'   values, from 2 (an almost purely local, k-means-like optimisation) to
#'   two thirds of the diameter of the prior structure by default.
#' @param nradii the number of initial radii, evenly spaced in the range
#'   given by `radii`.
#' @param innernradii the number of radii of the annealing of each fit (the
#'   `steps` argument of [batchsom()]).
#' @param maxiter the maximum number of epochs for each radius (the
#'   `max.iter` argument of [batchsom()]; without effect, as the fits use the
#'   `"continuous"` annealing mode).
#' @param annealing the formulas that generate the radii of the annealing,
#'   among `"power"` and `"linear"` (the `decrease` argument of
#'   [batchsom()]).
#' @param kernel the neighbourhood kernels, among `"gaussian"`, `"linear"`
#'   and `"zeroone"` (see [batchsom()]).
#' @param criterion the error criterion (see Details).
#' @returns A list with the arguments, except that `radii` holds the `nradii`
#'   initial radii to explore rather than their range.
#' @note This function is modelled after `tune.control()` of the e1071
#'   package.
#' @family SOM fitting
#' @examples
#' sg <- som_grid(xdim = 6, ydim = 6, topology = "hex")
#' control <- som.tunecontrol(sg, kernel = c("gaussian", "linear"), nradii = 5)
#' control$radii
#' @export
som.tunecontrol <- function(somgrid,init="pca",ninit=1,
                            assignment="single",
                            radii=c(2,2/3*somgrid$diam),nradii=10,
                            innernradii=30,maxiter=75,
                            annealing="power",
                            kernel="gaussian",criterion=error.quantisation) {
    if(init=="pca" && ninit>1) {
        cli::cli_warn(
            c("The PCA initialisation is deterministic: {.arg ninit} is
               ignored",
              "i" = "Use {.code init = \"random\"} for several random
                     initialisations."))
    }
    list(init=match.arg(init,c("pca","random"),several.ok = TRUE),
         ninit=ninit,
         assignment=match.arg(assignment,c("single","heskes"),several.ok = TRUE),
         radii=seq(from=min(radii),to=max(radii),length.out=nradii),
         innernradii=innernradii,
         maxiter=maxiter,
         annealing=match.arg(annealing,c("power","linear"),several.ok = TRUE),
         kernel=match.arg(kernel,c("gaussian","linear", "zeroone"),
         several.ok = TRUE),
         criterion=criterion)
}




#' Tune the parameters of a self-organising map
#'
#' `som.tune()` selects the parameters of a self-organising map that
#' minimise an error criterion, with a grid search: it fits a map for each
#' combination of the parameters given by `control` (see
#' [som.tunecontrol()]) and keeps the best one.
#'
#' The prior structure is not tuned, as most quantisation-related error
#' measures decrease with the size of the grid. Each fit uses the
#' `"continuous"` annealing mode of [batchsom()], from the candidate initial
#' radius to 0.
#'
#' @param data the data to which the maps will be fitted, as for
#'   [batchsom()]: e.g. a matrix or data frame of observations (which should
#'   be scaled), or a dissimilarity matrix.
#' @param somgrid the prior structure of the map, an object of class
#'   `"som_grid"` (see [som_grid()]).
#' @param control the candidate parameters and the error criterion, as
#'   returned by [som.tunecontrol()].
#' @param weights optional weights of the data points.
#' @param verbose whether to show a progress bar during the tuning and to
#'   report the best configuration at its end.
#' @param internalVerbose whether each call to [batchsom()] reports its
#'   progress.
#' @param x an object of class `"somtune"`.
#' @param ... not used.
#' @returns `som.tune()` returns an object of class `"somtune"`, a list with
#'   components
#'
#'   - `best.som`: the best map according to the error criterion;
#'   - `errors`: the value of the criterion for each configuration;
#'   - `quantisation`: the quantisation error of each configuration;
#'   - `isquant`: `TRUE` when the criterion is the quantisation error;
#'   - `control`: the `control` argument;
#'   - `dimensions`: the names of the parameters that vary between the
#'     configurations;
#'   - `init`, `assignement`, `radii`, `annealing`, `kernel`: the parameters
#'     of each configuration;
#'   - `best.index`: the index of the configuration of the best map.
#'
#'   `print()` returns `x` invisibly and `format()` a character vector.
#' @note This function is modelled after `tune()` of the e1071 package.
#' @seealso [plot.somtune()] to display the results.
#' @family SOM fitting
#' @examples
#' X <- scale(iris[1:4])
#' sg <- som_grid(xdim = 8, ydim = 8, topology = "hex")
#'
#' # choose a good SOM with Kaski and Lagus' error measure
#' tune <- som.tune(X, sg, som.tunecontrol(sg, criterion = error.kaskilagus))
#' tune
#' umatrix(tune$best.som)
#'
#' # give more weight to the first species (setosa)
#' tune <- som.tune(X, sg,
#'   som.tunecontrol(sg, criterion = error.kaskilagus),
#'   weights = c(rep(3, 50), rep(1, 100))
#' )
#' tune
#' @export
som.tune <- function(data,somgrid,control=som.tunecontrol(somgrid),weights,
                     verbose=FALSE,internalVerbose=FALSE) {
    nbconf <- length(control$init)*control$ninit*length(control$assignment)*length(control$radii)*length(control$annealing)*length(control$kernel)
    dimensions <- character()
    if(length(control$init)>1) {
        dimensions <- c(dimensions,"Initialisation method")
    }
    if(control$ninit>1) {
        dimensions <- c(dimensions,"Initialisation")
    }
    if(length(control$assignment)>1) {
        dimensions <- c(dimensions,"Assignment method")
    }
    if(length(control$radii)>1) {
        dimensions <- c(dimensions,"Initial radius")
    }
    if(length(control$annealing)>1) {
        dimensions <- c(dimensions,"Annealing method")
    }
    if(length(control$kernel)>1) {
        dimensions <- c(dimensions,"Kernel")
    }
    bestSOM <- NULL
    performances <- rep(NA,nbconf)
    betsIndex <- NA
    comp.init <- rep("",nbconf)
    comp.assign <- rep("",nbconf)
    comp.radii <- rep(NA,nbconf)
    comp.anneal <- rep("",nbconf)
    comp.kernel <- rep("",nbconf)
    if(!identical(control$criterion,error.quantisation)) {
        quantisation <- rep(NA,nbconf)
        isquant <- FALSE
    } else {
        quantisation <- NULL
        isquant <- TRUE
    }
    bestPerfSoFar <- Inf
    confIndex <- 1
    ## compute distances if they are missing
    if(is.null(somgrid$dist)) {
        somgrid$dist <- as.matrix(dist(somgrid$pts,method="Euclidean"),diag=0)
    }
    ## compute PCA based initialisation if needed
    if("pca" %in% control$init) {
        pcainit <- sominit.pca(data,somgrid)
    }
    ## initialization method
    ## the PCA initialisation is deterministic and fitted only once
    nbfits <- (sum(control$init=="pca")+
               sum(control$init=="random")*control$ninit)*
        length(control$assignment)*length(control$radii)*
        length(control$annealing)*length(control$kernel)
    progress_env <- environment()
    if(verbose) {
        cli::cli_progress_bar("Fitting the maps",total=nbfits,
                              .envir=progress_env)
    }
    for(init in control$init) {
        ## assignment
        for(assignment in control$assignment) {
            ## kernel
            for(kernel in control$kernel) {
                ## annealing
                for(annealing in control$annealing) {
                    ## initializations
                    if(init=="pca") {
                        ## deterministic
                        localninit=1
                    } else {
                        localninit=control$ninit
                    }
                    for(i in 1:localninit) {
                        if(init=="pca") {
                            prototypes=pcainit$prototypes
                        } else {
                            prototypes=sominit.random(data,somgrid)
                        }
                        ## radii
                        for(radius in control$radii) {
                            ## will always save the data
                            if(missing(weights)) {
                                som <- batchsom(data,somgrid,
                                                prototypes=prototypes,
                                                assignement=assignment,
                                                max.radius=radius,
                                                steps=control$innernradii,
                                                max.iter=control$maxiter,
                                                kernel=kernel,
                                                decrease=annealing,
                                                verbose=internalVerbose)
                            } else {
                                som <- batchsom(data,somgrid,
                                                prototypes=prototypes,
                                                assignement=assignment,
                                                max.radius=radius,
                                                steps=control$innernradii,
                                                max.iter=control$maxiter,
                                                decrease=annealing,
                                                weights=weights,
                                                kernel=kernel,
                                                verbose=internalVerbose)
                            }
                            ## the criterion must use only the som structure
                            performances[confIndex] <- control$criterion(som)
                            comp.init[confIndex] <- init
                            comp.assign[confIndex] <- assignment
                            comp.radii[confIndex] <- radius
                            comp.anneal[confIndex] <- annealing
                            comp.kernel[confIndex] <- kernel
                            if(performances[confIndex]<bestPerfSoFar) {
                                bestSOM <- som
                                bestPerfSoFar <- performances[confIndex]
                                bestIndex <- confIndex
                            }
                            if(!isquant) {
                                quantisation[confIndex] <- error.quantisation(som)
                            }
                            confIndex <- confIndex + 1
                            if(verbose) {
                                cli::cli_progress_update(.envir=progress_env)
                            }
                        }
                    }
                }
            }
        }
    }
    if(verbose) {
        cli::cli_progress_done(.envir=progress_env)
        cli::cli_inform(c("v" = "Best of {nbfits} configuration{?s}:
                                 configuration {bestIndex}, with error
                                 {format(bestPerfSoFar, digits = 6)}."),
                        class="yasomi_message_training")
    }
    if(is.null(quantisation)) {
        quantisation <- performances
    }
    res <- list(best.som=bestSOM,quantisation=quantisation,errors=performances,
                isquant=isquant,control=control,dimensions=dimensions,
                init=comp.init,assignement=comp.assign,radii=comp.radii,
                annealing=comp.anneal,kernel=comp.kernel,best.index=bestIndex)
    class(res) <- "somtune"
    res
}



#' Plot the results of the tuning of a self-organising map
#'
#' Displays the results of [som.tune()] as a bar plot of the quantisation
#' errors of the tested maps, with a second bar for each map giving the
#' value of the error criterion when it is not the quantisation error. Most
#' arguments have reasonable default values computed from `x`; the legend is
#' placed so as to avoid the bars.
#'
#' The function works only when [som.tune()] varied a single parameter: in
#' particular, not when several random initialisations are combined with
#' another parameter. With the quantisation error as the criterion, it
#' currently fails (see
#' <https://github.com/fabrice-rossi/yasomi/issues/32>).
#'
#' @param x an object of class `"somtune"`.
#' @param relative whether the lowest value of the criterion is used as the
#'   baseline of the bars (default) or not.
#' @param sqrt.quant whether the bars give the square root of the
#'   quantisation errors rather than the errors themselves; by default, the
#'   errors are shown when they are the criterion of [som.tune()], their
#'   square roots otherwise.
#' @param best.color the colour of the border of the bar of the best
#'   configuration; `NA` gives the same border as the other bars.
#' @param xlab,ylab the labels of the axes (see [graphics::barplot()]).
#' @param yaxs the style of the interval of the y axis
#'   (see [graphics::par()]).
#' @param legend.text the text of the legend (see [graphics::barplot()]).
#' @param ... not used.
#' @returns The midpoints of the bars, as returned by [graphics::barplot()].
#' @family graphical tools
#' @examples
#' X <- scale(iris[1:4])
#' sg <- som_grid(xdim = 8, ydim = 8, topology = "hex")
#' tune <- som.tune(X, sg, som.tunecontrol(sg, criterion = error.kaskilagus))
#' plot(tune)
#' @export
plot.somtune <- function(x,relative=TRUE,sqrt.quant=!x$isquant,best.color="red",xlab,ylab,yaxs,legend.text,...) {
    if(length(x$dimensions)==1) {
        if(missing(xlab)) {
            xlab <- x$dimensions[1]
        }
        if(missing(ylab)) {
            if(x$isquant) {
                if(sqrt.quant) {
                    ylab <- "Square root of quantisation error"
                } else {
                    ylab <- "Quantisation error"
                }
            } else {
                ylab <- "Error measures"
            }
        }
        if(missing(yaxs)) {
            yaxs <- "r"
        }
        if(x$isquant) {
            xlim <- c(0.5,1.2*length(x$quantisation)+0.5)
            if(sqrt.quant) {
                values <- sqrt(x$quantisation)
            } else {
                values <- x$quantisation
            }
            beside <- FALSE
        } else {
            xlim <- c(0.5,3*length(x$quantisation)+0.5)
            if(sqrt.quant) {
                values <- rbind(sqrt(x$quantisation),x$errors)
            } else {
                values <- rbind(x$quantisation,x$errors)
            }
            beside <- TRUE
            if(missing(legend.text)) {
                if(sqrt.quant) {
                    legend.text <- c("Sqrt quantisation","Error")
                } else {
                    legend.text <- c("Quantisation","Error")
                }
            }
        }
        ylim <- c(0,max(values))
        offset <- 0
        if(relative) {
            baseline <- 0.9*min(values)
            values <- values-baseline
            offset <- baseline
            ylim[1] <- baseline
        }
        border <- rep(par("fg"),length(values))
        if(!is.na(best.color)) {
            if(x$isquant) {
                border[x$best.index] <- best.color
            } else {
                border[2*x$best.index] <- best.color
            }
        } 
        config.names <- switch(x$dimensions[1],
                               "Initialisation method"=x$init,
                               "Initialisation"=1:length(x$quantisation),
                               "Assignment method"=x$assignement,
                               "Initial radius"=round(x$radii,digits=2),
                               "Annealing method"=x$annealing,
                               "Kernel"=x$kernel)
        plot.new()
        if(!x$isquant) {
            the.range <- par()$"pin"[2]
            the.height <- 6*strheight(legend.text,units="inches")[1]
            ylim[2] <- ylim[2]+1.08*ylim[2]*the.height/the.range
        }
        plot.window(xlim=xlim,ylim=ylim,yaxs=yaxs)
        barplot(height=values,names.arg=config.names,axis.lty=1,add=TRUE,xlab=xlab,ylab=ylab,legend.text=legend.text,beside=beside,offset=offset,border=border)
    } else {
        cli::cli_abort(
            c("Cannot plot a tuning in which several parameters vary",
              "x" = "{.arg x} varies {.field {x$dimensions}}."),
            class = "yasomi_error_unsupported")
    }
}

#' @rdname som.tune
#' @export
format.somtune <- function(x,...) {
    best <- x$best.index
    cli::cli_format_method({
        cli::cli_h2("Tuning of a self-organising map")
        cli::cli_ul()
        if(length(x$dimensions)>0) {
            cli::cli_li("{.val {length(x$quantisation)}} configurations,
                         varying: {tolower(x$dimensions)}.")
        } else {
            cli::cli_li("{.val {length(x$quantisation)}} configuration{?s}.")
        }
        if(x$isquant) {
            cli::cli_li("Best configuration: {.val {best}}, with quantisation
                         error {.val {signif(x$quantisation[best], 6)}}.")
        } else {
            cli::cli_li("Best configuration: {.val {best}}, with error
                         {.val {signif(x$errors[best], 6)}} and quantisation
                         error {.val {signif(x$quantisation[best], 6)}}.")
        }
        cli::cli_end()
        cli::cli_text("Best map:")
        cli::cli_ul()
        som_cli_items(x$best.som$somgrid,x$best.som$control)
        cli::cli_end()
    })
}

#' @rdname som.tune
#' @export
print.somtune <- function(x,...) {
    cat(format(x,...),sep="\n")
    invisible(x)
}
