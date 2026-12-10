#' Control parameters for the som.tune function
#' 
#' Creates a list of parameters for the [som.tune()] function.
#' 
#' The parameters `init`, `assignment`, `annealing` and
#' `kernel` can contain a list of values rather than a single value. In
#' this case, all combinations are compared in [som.tune()]. For
#' instance, if all parameters have default values expect for
#' `kernel=c("gaussian","linear")` then [som.tune()] will fit 10
#' SOM with a gaussian kernel as well as 10 SOM with a linear kernel and select
#' the best one.
#' 
#' The error criterion is a function which takes a object returned by the
#' appropriate [batchsom()] method (e.g. a `"somnum"` object for
#' standard vector data and a `"relationalsom"` object for dissimilarity
#' data) and returns a numerical value. `som.tune` optimises for small
#' values of this criterion.
#' 
#' @param somgrid an object of class `"som_grid"`
#' @param init prototypes initialization method. Valid values are `"pca"`
#' and `"random"`. The former corresponds to principal component based
#' initialization (see [sominit.pca()]), while the latter uses
#' randomly selected observations as initial values for the prototypes (see
#' [sominit.random()])
#' @param ninit number of initial prototype values to test (only relevant for
#' `init="random"`)
#' @param assignment assignment method with valid values `"single"` and
#' `"heskes"` (see [batchsom()])
#' @param radii the range of radii to explore, i.e., a vector of length two
#' containing a minimal and a maximal value of radii. The default minimum
#' radius is 2 (almost purely local k-means like optimization) while the
#' maximum is equal to two third of the diameter of the prior struture
#' @param nradii number of radii to generate from the range specified in
#' `radii`
#' @param innernradii number of radii to use in the annealing scheme during the
#' SOM fitting (see [batchsom()])
#' @param maxiter maximal number of iteration for each radius during fitting
#' (see [batchsom()])
#' @param annealing annealing scheme with valid values `"power"`
#' (exponential like annealing) and `"linear"` (linear scheme)
#' @param kernel kernel chosen between `"gaussian"`, `"linear"` and
#' `"zeroone"`
#' @param criterion an error criterion, i.e., a function that evaluate the
#' quality of a fitted som on a dataset
#' @return a list containing all the above parameters with one exception:
#' 'radii' contains a vector of radii to test rather than the bounds specified
#' in the function call.
#' @note this function is modelled after David Mayer's
#' [tune.control][e1071::tune.control] function.
#' @author Fabrice Rossi
#' @seealso [som.tune()]
#' @keywords cluster
#' @export
som.tunecontrol <- function(somgrid,init="pca",ninit=1,
                            assignment="single",
                            radii=c(2,2/3*somgrid$diam),nradii=10,
                            innernradii=30,maxiter=75,
                            annealing="power",
                            kernel="gaussian",criterion=error.quantisation) {
    if(init=="pca" && ninit>1) {
        warning("PCA based initialization is deterministic")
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




#' Parameter tuning for Self-Organising Maps
#' 
#' This function tunes some parameters of a Self-Organising Map by optimising a
#' specified error measure. The prior structure is not optimised by this
#' function.
#' 
#' The optimisation is done via a simple grid search that fit a Self-Organising
#' Map for each possible combination of the parameters to tune. The prior
#' structure itself is excluded from the optimisation as most quantisation
#' related error measures decrease with the size of the grid.
#' 
#' @param data the data to which the SOM will be fitted. This can be, e.g., a
#' matrix or data frame of observations (which should be scaled), or a distance
#' matrix
#' @param somgrid an object of class `"som_grid"`
#' @param control a control object which specifies the parameter to optimize
#' @param weights optional weights for the data points
#' @param verbose switch for tracing the tuning process
#' @param internalVerbose switch for tracing each call to
#' [batchsom()]
#' @param x an object of class `"somtune"`
#' @param \dots not used
#' @return An object of class `"somtune"`, a list with components
#' \item{best.som}{the best SOM according to the chosen error criterion}
#' \item{errors}{the error for each configuration} \item{quantisation}{the
#' quantisation error for each configuration} \item{isquant}{`TRUE` if the
#' best SOM was chosen according to the quantisation error} \item{control}{the
#' control object used by this call} \item{dimensions}{a list of strings with
#' the names of the parameters that were varied by the function}
#' \item{init,assignement,radii,annealing,kernel}{5 vectors containing the
#' parameters used by each tested configuration} \item{best.index}{the index of
#' the configuration used by the best SOM}
#' @note this function is modelled after David Mayer's [tune][e1071::tune]
#' function.
#' @author Fabrice Rossi
#' @seealso [som.tunecontrol()] and [plot.somtune()]
#' @keywords cluster
#' @examples
#' 
#' data(iris)
#' # scaling
#' data <- scale(iris[1:4])
#' 
#' # a medium hexagonal grid
#' sg <- somgrid(xdim=15,ydim=15,topo="hex")
#' 
#' # choose a good SOM via Kaski and Lagus' error measure
#' tune.results <- som.tune(data,sg,
#'                          som.tunecontrol(sg,criterion=error.kaskilagus))
#' 
#' # print the results
#' print(tune.results)
#' 
#' # umatrix of the best SOM
#' umatrix(tune.results$best.som)
#' 
#' # give more weight to the first specie (i.e. setosa)
#' tune.results <-  som.tune(data,sg,
#'                           som.tunecontrol(sg,criterion=error.kaskilagus),
#'                           weights=c(rep(3,50),rep(1,100)))
#' 
#' # print the results
#' print(tune.results)
#' 
#' # umatrix of the best SOM
#' umatrix(tune.results$best.som)
#' 
#' 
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
                            if(verbose) {
                                print(paste("Configuration ",confIndex,"/",nbconf,sep=""))
                            }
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
                                if(verbose) {
                                    print(paste("Best configuration so far",confIndex,"with error",bestPerfSoFar))
                                }
                            }
                            if(!isquant) {
                                quantisation[confIndex] <- error.quantisation(som)
                            }
                            confIndex <- confIndex + 1
                        }
                    }
                }
            }
        }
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



#' Plot SOM parameter tuning results
#' 
#' Visualise the results of parameter tuning for the SOM
#' 
#' This function produces a barplot with the quantisation error of all the
#' tested SOMs as well as an additional bar for an another error criterion if
#' the quantisation error was not used to choose the best SOM. Most of the
#' parameters have reasonable default values computed from the `somtune`
#' object. The function tries to avoid superposition of the legend with the
#' bars.
#' 
#' @param x an object of class `somtune`
#' @param relative specifies whether the best (i.e., lowest) value of the
#' criterion should be used as a baseline in the display (the default
#' behaviour) or not
#' @param sqrt.quant specifies whether the plot should display the quantisation
#' error or its square root. When [som.tune()] has been used with the
#' quantisation error as the quality measure, the default is to show it
#' directly, while is square root is used in other cases
#' @param best.color gives the colour of the border of bar associated to the
#' best configuration. Use `NA` to suppress this effect
#' @param xlab a label for the x axis (see [barplot()])
#' @param ylab a label for the y axis (see [barplot()])
#' @param yaxs the style of axis interval calculation to be used for the y-axis
#' (see [par()])
#' @param legend.text a vector of text used to construct a legend for the plot
#' (see [barplot()])
#' @param \dots not used
#' @section Warning: This function works only when one parameter is tuned by
#' [som.tune()]. It will not work in particular if random
#' initialisation is used several times together with a parameter tuning.
#' @author Fabrice Rossi
#' @seealso [som.tune()] and [som.tunecontrol()]
#' @keywords hplot cluster
#' @examples
#' 
#' data(iris)
#' # scaling
#' data <- scale(iris[1:4])
#' 
#' # a medium hexagonal grid
#' sg <- somgrid(xdim=15,ydim=15,topo="hex")
#' 
#' # choose a good SOM via Kaski and Lagus' error measure
#' tune.results <-
#'   som.tune(data,sg,som.tunecontrol(sg,criterion=error.kaskilagus))
#' 
#' # plot errors
#' plot(tune.results)
#' 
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
        stop("cannot plot an object of class 'somtune' with more than one dimension")
    }
}

#' @rdname som.tune
#' @export
print.somtune <- function(x,...) {
    cat("\nSelf-Organising Map Tuning Result\n\n")
    cat(length(x$quantisation),"configurations tested\n")
    cat("\nBest SOM:\n")
    if(!x$isquant) {
        cat("      Error measure:",x$errors[x$best.index],"\n")
    }
    cat(" Quantisation Error:",x$quantisation[x$best.index],"\n")
    print.som(x$best.som)
}
