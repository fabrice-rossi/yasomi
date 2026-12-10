#' Initialise the prototypes of a SOM with PCA
#' 
#' Initialise the prototypes of a Self-Organising Map with Principal Component
#' Analysis. The prototypes are regulary positioned (according to the prior
#' structure) in the subspace spanned by the two first principal components.
#' 
#' When the optional `weights` are specified, the weighted covariance of
#' the data is computed via [cov.wt()]. Then [princomp()]
#' is used to find the two first principal components of the data. When
#' `weights` are missing, the PCA is conducted via [prcomp()],
#' expect is the function is told to use [princomp()] via the
#' `with.princomp` parameter. As a consequence, if
#' `with.princomp=FALSE`, the results of the function applied to
#' unweighted data points are likely to differ from the ones obtained on the
#' same data points with uniform weights.
#' 
#' @param data the data to which the SOM will be fitted, a matrix or data frame
#' of observations (which should be scaled)
#' @param somgrid a `somgrid` object
#' @param weights optional weights for the data points
#' @param with.princomp switch specifying whether the [princomp()]
#' should be used instead of the [prcomp()] method for computing the
#' principal components when no weights are given (see details)
#' @param \dots not used
#' @return A list with the following components \item{prototype}{a matrix
#' containing appropriate initial prototypes} \item{data.pca}{the results of
#' the PCA conducted on the data via a call to [prcomp()] or
#' [princomp()]}
#' @author Fabrice Rossi
#' @seealso [somgrid()] for specifying the prior structure and
#' [sominit.random()] for random based initialisations.
#' @keywords cluster
#' @examples
#' 
#' X <- cbind(rnorm(500),rnorm(500))
#' 
#' sg <- somgrid(xdim=7,ydim=7,topo="rect")
#' 
#' proto <- sominit.pca(X,sg)$prototypes
#' 
#' plot(X,pch="+",col="red",xlim=range(X[,1],proto[,1]),
#'      ylim=range(X[,2],proto[,2]))
#' points(proto,pch=20)
#' 
#' 
#' @export
sominit.pca.default <- function(data,somgrid,weights,with.princomp=FALSE,...) {
### FIXME: data weights support
    ## we don't scale the data
    if(missing(weights) || is.null(weights)) {
        if(with.princomp) {
            data.pca <- princomp(covmat=cov.wt(data))
        } else {
            data.pca <- prcomp(data)
        }
    } else {
        data.pca <- princomp(covmat=cov.wt(data,weights))
    }
    ## the more detailled axis is assigned to the first eigenvector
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
        x <- seq(from=-2*data.pca$sdev[x.ev],by=4*data.pca$sdev[x.ev]/xspan,length.out=somgrid$xdim)
    } else {
        x <- seq(from=-2*data.pca$sdev[x.ev],to=2*data.pca$sdev[x.ev],length.out=somgrid$xdim)
    }
    y <- seq(from=2*data.pca$sdev[y.ev],to=-2*data.pca$sdev[y.ev],length.out=somgrid$ydim)
    base <- as.matrix(expand.grid(x = x, y = y))
    ## correction for hexagonal grids
    if(somgrid$topo=="hexagonal") {
        base[,1] <- base[,1]+rep(c(0,2*data.pca$sdev[x.ev]/xspan),each=somgrid$xdim,length.out=nrow(base))
    }
    ## map back the grid to the original space
    if(inherits(data.pca,"prcomp")) {
        mapped <- tcrossprod(base,data.pca$rotation[,c(x.ev,y.ev)])
    } else {
        mapped <- tcrossprod(base,data.pca$loadings[,c(x.ev,y.ev)])
    }
    ## decentering
    prototypes <- sweep(mapped,2,data.pca$center,"+")
    list(prototypes=prototypes,data.pca=data.pca)
}

#' @rdname sominit.random
#' @export
sominit.random.default <- function(data,somgrid,
                                   method=c("prototypes","random","cluster"),
                                   weights,...) {
    method <- match.arg(method)
    if(missing(weights)) {
        weights <- NULL
    }
    prototypes.random(data,somgrid$size,method,weights)
}

bmu <- function(prototypes,data,weights) {
    if(ncol(prototypes)!=ncol(data)) {
        stop("'prototypes' and 'data' have different dimensions")
    }
    if(missing(weights)) {
        weights <- rep(1,nrow(data))
    } else if(length(weights)!=nrow(data)) {
        stop("'weights' and 'data' have different dimensions")
    }
    result <- .C("bmu",
                 as.double(prototypes),
                 as.integer(nrow(prototypes)),
                 as.double(data),
                 as.integer(nrow(data)),
                 as.integer(ncol(prototypes)),
                 as.double(weights),
                 clusters=integer(nrow(data)),
                 error=as.double(0),
                 PACKAGE="yasomi")
    list(clusters=result$clusters+1,error=result$error)
}

secondBmu <- function(prototypes,data) {
    if(ncol(prototypes)!=ncol(data)) {
        stop("'prototypes' and 'data' have different dimensions")
    }
    matrix(.C("second_bmu",
              as.double(prototypes),
              as.integer(nrow(prototypes)),
              as.double(data),
              as.integer(nrow(data)),
              as.integer(ncol(prototypes)),
              clusters=integer(2*nrow(data)),
              PACKAGE="yasomi")$clusters,ncol=2)
}

bmu.heskes <- function(prototypes,data,nv,weights) {
    if(ncol(prototypes)!=ncol(data)) {
        stop("'prototypes' and 'data' have different dimensions")
    }
    if(ncol(nv)!=nrow(nv)) {
        stop("'nv' is not a square matrix")
    }
    if(ncol(nv)!=nrow(prototypes)) {
        stop("'nv' and 'prototypes' have different dimensions")
    }
    if(missing(weights)) {
        weights <- rep(1,nrow(data))
    } else if(length(weights)!=nrow(data)) {
        stop("'weights' and 'data' have different dimensions")
    }
    ## nv must be in row major mode if normalised
    result <- .C("bmu_heskes",
                 as.double(prototypes),
                 as.double(t(nv)),
                 as.integer(nrow(prototypes)),
                 as.double(data),
                 as.integer(nrow(data)),
                 as.integer(ncol(prototypes)),
                 as.double(weights),
                 clusters=integer(nrow(data)),
                 error=as.double(0),
                 PACKAGE="yasomi")
    list(clusters=result$clusters+1,error=result$error)
}



#' Fit a Self-Organising Map to vector data
#' 
#' `batchsom.default` is used to fit a Self-Organising Map to vector data,
#' using a batch algorithm.
#' 
#' This methods implements the standard batch algorithm for Self-Organising
#' Map. It applies to a matrix or a data frame of observations. It is
#' recommended to use the `"single"` assignment method which seems to
#' perform better in general. If the initial value of `prototypes` is not
#' provided, it is obtained by a call to a function specified by the
#' `init` parameter. If its value is `"pca"` proprototypes are
#' obtained by a call to [sominit.pca.default()] (this is also the
#' case when `init` is not specified), while
#' [sominit.random.default()] is called when `init` is
#' `"random"`. In both case, the additional parameters submitted to the
#' method are transmitted to the initialisation method.
#' 
#' @param data the data to which the SOM will be fitted. This can be, a matrix
#' or data frame of observations (which should be scaled)
#' @param somgrid an object of class `"som_grid"` that specifies the prior
#' structure of the Self-Organising Map: see [somgrid()]
#' @param init the initialisation method (defaults to `"pca"`, see
#' details)
#' @param prototypes a matrix of initial values for the prototypes (it must
#' have the same number of columns as `data` and its row number must be
#' equal to the size of the prior structure). If missing, initial prototypes
#' are chosen via the method specified by the `init` parameter (see
#' details)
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
#' @return An object of class `"som"`, a list with components including
#' \item{somgrid}{as in the arguments to `batchsom`} \item{prototypes}{a
#' matrix containing the coordinates of the prototypes (also called the code
#' book vectors)} \item{classif}{a vector of integer indicating to which unit
#' each observation has been assigned} \item{errors}{a vector containing the
#' evolution of the quantisation error during the fitting process}
#' \item{control}{a list containing all the parameters used to fit the SOM}
#' \item{data}{the original data if the function is called with `keepdata
#' = TRUE`} \item{weights}{the weights of the data points if the function is
#' called with `keepdata = TRUE` (if no weight where specified a uniform
#' weight of 1 is assigned to each observation)} The object is also of class
#' `"somnum"`.
#' @author Fabrice Rossi
#' @seealso See [sominit.pca.default()] and
#' [sominit.random.default()] for some control on the initial
#' configuration of the prototypes [som.tune()] for the optimisation
#' of some magic parameters (such as the radii), [umatrix()] and
#' [distance.grid()] for visual analysis of the distances between the
#' prototypes.
#' @keywords cluster
#' @examples
#' 
#' data(iris)
#' # scaling
#' data <- scale(iris[1:4])
#' 
#' # a small hexagonal grid
#' sg <- somgrid(xdim=7,ydim=7,topo="hex")
#' 
#' # fit the SOM with random initial prototypes
#' som <- batchsom(data,sg,init="random")
#' 
#' # and display the prototypes
#' plot(som)
#' 
#' @export
batchsom.default <- function(data,somgrid,init=c("pca","random"),prototypes,
                             weights,
                             mode = c("continuous","stepwise"),
                             min.radius, max.radius, steps,
                             decrease = c("power", "linear"), max.iter,
                             kernel = c("gaussian", "linear", "zeroone"),
                             normalised,
                             assignment = c("single", "heskes"),
                             cut = 1e-07,
                             verbose=FALSE,keepdata=TRUE,...) {
    if(!inherits(somgrid,"som_grid")) {
        stop("'somgrid' is not of som_grid class")
    }
    the.call <- match.call()
    if(verbose) {
        print(the.call)
    }
    the.call[[1]] <- batchsom_control
    control <- eval(the.call,envir = parent.frame())
    control$assignment.int <- switch(control$assignment,"single"=0,"heskes"=1)
    control$kernel.int <- switch(control$kernel,"gaussian"=0,"linear"=1,"zeroone"=2)
    if(!missing(weights)) {
        if(length(weights)!=nrow(data)) {
            stop("'weights' and 'data' have different dimensions")
        }
    } else {
        ## keep weights to NULL for now to avoid princomp initialization
        weights <- NULL
    }
    if(missing(prototypes)) {
        ## initialisation based on the value of init
        init <- match.arg(init)
        args <- list(...)
        params <- c(list(data=data,somgrid=somgrid,weights=weights),args)
        prototypes <- switch(init,
                             "pca"=do.call("sominit.pca",params)$prototypes,
                             "random"=do.call("sominit.random",params))
    } else {
        if(ncol(prototypes)!=ncol(data)) {
            stop("'prototypes' and 'data' have different dimensions")
        }
        if(nrow(prototypes)!=somgrid$size) {
            stop("'prototypes' and 'somgrid' are not compatible")
        }
    }
    if(is.null(weights)) {
        weights <- rep(1,nrow(data))
    }
    ## distances?
    if(is.null(somgrid$dist)) {
        somgrid$dist <- as.matrix(dist(somgrid$pts,method="Euclidean"),diag=0)
    }
    pre <- switch(control$mode,
                  "stepwise"=batchsom_lowlevel(somgrid,data,prototypes,weights,
                  control,verbose),
                  "continuous"=batchsom_lowlevel_continuous(somgrid,data,
                  prototypes,weights,control,verbose))
    pre$control <- control
    if(keepdata) {
        pre$data  <- data
        pre$weights <- weights
    }
    pre
}

batchsom_lowlevel <- function(somgrid,data,prototypes,weights,control,verbose) {
    result <- .C("batch_som_optim",
                 proto=as.double(prototypes),
                 as.integer(somgrid$size),
                 as.double(data),
                 as.integer(nrow(data)),
                 as.integer(ncol(data)),
                 as.double(weights),
                 as.integer(control$assignment.int),
                 as.double(somgrid$dist),
                 as.double(control$radii),
                 as.integer(length(control$radii)),
                 as.integer(control$max.iter),
                 as.integer(control$kernel.int),
                 as.integer(control$normalised),
                 as.double(control$cut),
                 as.integer(verbose),
                 clusters=integer(nrow(data)),
                 errors=as.double(rep(-1,1+length(control$radii)*control$max.iter)),
                 PACKAGE="yasomi")
    prototypes <- matrix(result$proto,ncol=ncol(prototypes),
                         dimnames=list(NULL,dimnames(data)[[2]]))
    res <- list(somgrid=somgrid,
                prototypes=prototypes,
                classif=result$cluster+1,
                errors=result$errors[result$errors>=0])
    class(res) <- c("somnum","som")
    res
}

batchsom_lowlevel_continuous <- function(somgrid,data,prototypes,weights,
                                        control,verbose) {
    result <- .C("batch_som_optim_continuous",
                 proto=as.double(prototypes),
                 as.integer(somgrid$size),
                 as.double(data),
                 as.integer(nrow(data)),
                 as.integer(ncol(data)),
                 as.double(weights),
                 as.integer(control$assignment.int),
                 as.double(somgrid$dist),
                 as.double(control$radii),
                 as.integer(length(control$radii)),
                 as.integer(control$kernel.int),
                 as.integer(control$normalised),
                 as.double(control$cut),
                 as.integer(verbose),
                 clusters=integer(nrow(data)),
                 errors=as.double(rep(-1,1+length(control$radii))),
                 PACKAGE="yasomi")
    prototypes <- matrix(result$proto,ncol=ncol(prototypes),
                         dimnames=list(NULL,dimnames(data)[[2]]))
    res <- list(somgrid=somgrid,
                prototypes=prototypes,
                classif=result$cluster+1,
                errors=result$errors[result$errors>=0])
    class(res) <- c("somnum","som")
    res
}




#' Data coloring via a Self-Organising Map
#' 
#' `colorcode` maps observations to integers in an organised way: close
#' observations should be assigned close integers (and vice versa). The coding
#' is done by fitting a one dimensional Self-Organising Map to the data.  The
#' main use of this method is to provide color based linking between views.
#' 
#' 
#' @param data a matrix or a data frame of observations
#' @param nbcolor the number of colors in the resulting mapping (i.e., the
#' output will be an integer between 1 and `nbcolor`)
#' @author Fabrice Rossi
#' @references Vesanto, J. (2002) *Data Exploration Process Based on the
#' Self--Organizing Map*, PhD thesis, Helsinki University of Technology, Espoo
#' (Finland), Acta Polytechnica Scandinavica, Mathematics and Computing Series
#' No.  115.
#' @keywords cluster dplot
#' @examples
#' 
#' data(iris)
#' # scaling
#' data <- scale(iris[1:4])
#' 
#' # code calculation
#' code <- colorCode(data,50)
#' 
#' # display the result
#' pairs(data,bg=rainbow(50)[code],pch=21)
#' 
#' 
#' @export
colorCode <- function(data,nbcolor) {
    onedimgrid <- somgrid(xdim=nbcolor,ydim=1,topo="rectangular")
    colorsom <- batchsom(data,onedimgrid,steps=20)
    colorsom$classif
}



#' Map additional data to a Self-Organising Map
#' 
#' `mapToUnit` is used to map additional data to a fitted Self-Organising
#' Map.  The main use case is the mapping of variables that were not used
#' during the fitting (e.g., factors).
#' 
#' The goal of this function is not to assign new observations to a fitted SOM
#' but rather to map additional variables (see [predict.somnum()] for
#' new observations assignment).  The mapping is based only on the clustering
#' result of the SOM: if observation number k was assigned to unit l at the end
#' of the fitting process, then `values[k,]` is mapped to the l-th
#' component of the resulting list.
#' 
#' @param som an object of class `"som"`
#' @param values a matrix or a data frame of observations to map on to the
#' SOM's unit.  The number of observations must be equal to the number of
#' observations used to fit the SOM
#' @return a list of length the number of units in the SOM. Each component
#' contains the subset of `values` that is mapped to the corresponding
#' unit.
#' @author Fabrice Rossi
#' @seealso [predict.somnum()] for new observations assignment
#' @keywords cluster
#' @examples
#' 
#' data(iris)
#' # scaling
#' data <- scale(iris[1:4])
#' 
#' # a small hexagonal grid
#' sg <- somgrid(xdim=7,ydim=7,topo="hex")
#' 
#' # fit the SOM
#' som <- batchsom(data,sg)
#' 
#' # map the class information and print the content of each cell
#' print(mapToUnit(som,iris[[5]]))
#' 
#' @export
mapToUnit <- function(som,values) {
    if(is.null(nrow(values))) {
        if(length(values)!=length(som$classif)) {
            stop("'values' is not of the same size as the data used to fit the 'som'")
        }
    } else {
        if(nrow(values)!=length(som$classif)) {
            stop("'values' is not of the same size as the data used to fit the 'som'")
        }
    }
    result <- vector("list",nrow(som$prototypes))
    if(is.null(dim(values))) {
        for(i in 1:length(result)) {
            result[[i]] <- values[som$classif==i]
        }
    } else {
        for(i in 1:length(result)) {
            result[[i]] <- values[som$classif==i,]
        }
    }
    result
}

mapFactorToUnit <- function(som,values) {
    if(!is.factor(values)) {
        stop("'values' is not a factor")
    }
    if(length(values)!=length(som$classif)) {
        stop("'values' is not of the same size as data use to fit the 'som'")
    }
    lv <- levels(values)
    result <- matrix(0,nrow=nrow(som$prototypes),ncol=length(lv),
                     dimnames=list(c(),lv))
    coded <- unclass(values)
    for(i in 1:length(som$classif)) {
        result[som$classif[i],coded[i]] <- result[som$classif[i],coded[i]] + 1
    }
    result
}




#' Map new data to a fitted Self-Organising Map for vector data
#' 
#' Map new vector data to a fitted Self-Organising Map, i.e., compute the best
#' matching unit for each given observation.
#' 
#' 
#' @param object an object of class `"somnum"`
#' @param newdata a matrix or a data frame of data compatible with the data
#' used to fit the `object` Self-Organising Map (that is with identical
#' dimension)
#' @param \dots not used
#' @return A list with components \item{classif}{a vector of integer indicating
#' to which unit each observation has been assigned} \item{error}{the
#' quantisation error of the observations by the prototypes of this
#' Self-Organising Map}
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
#' 
#' # a small hexagonal grid
#' sg <- somgrid(xdim=5,ydim=5,topo="hex")
#' 
#' # fit the SOM
#' som <- batchsom(data,sg)
#' 
#' # map remaining data
#' results <- predict(som,data[-train,])
#' print(paste("Quantisation error:",results$error))
#' 
#' @export
predict.somnum <- function(object,newdata,...) {
    som <- object
    newdata <- as.matrix(newdata)
    if(ncol(newdata)!=ncol(som$prototypes)) {
        stop("'newdata' and 'object$prototypes' have different dimensions")
    }
    pre <- bmu(som$prototypes,newdata)
    list(classif=pre$clusters,error=pre$error)
}



#' Describe a fitted Self-Organising Map
#' 
#' Print and summary methods for Self-Organising Maps. Gives some information
#' on the prior structure of the SOM and the way it was fitted to a dataset.
#' 
#' 
#' @param x,object an object of class `"som"`
#' @param \dots not used
#' @author Fabrice Rossi
#' @seealso [batchsom()] for fitting a SOM to some data,
#' [plot.som()] for a graphical representation.
#' @keywords cluster
#' @examples
#' 
#' data(iris)
#' # scaling
#' data <- scale(iris[1:4])
#' 
#' # a small hexagonal grid
#' sg <- somgrid(xdim=5,ydim=5,topo="hex")
#' 
#' # fit the SOM
#' som <- batchsom(data,sg)
#' 
#' # summary
#' print(som)
#' 
#' @export
print.som <- function(x,...)
{
    cat("Parameters:\n")
    cat("       grid: ",x$somgrid$topo," grid of size ",x$somgrid$xdim,"x",
        x$somgrid$ydim," with diameter ",x$somgrid$diam,"\n",sep="")
    cat("     kernel: ",x$kernel,
        if(!x$control$normalised) {" not normalised"} else {" normalised"},"\n",sep="")
    cat(" assignment:",x$control$assignment,"\n")
    if(length(x$control$radii)<6) {
        cat("      radii:",x$control$radii,"\n")
    } else {
        cat("      radii:",length(x$control$radii),"values from",max(x$control$radii),
            "down to",min(x$control$radii),"\n")
    }
    cat("  annealing:",x$control$mode,"\n")
    cat("\n")
    invisible(x)
}

#' @rdname print.som
#' @export
print.somnum <- function(x,...)
{
    cat("\nSelf-Organising Map\n\n")
    NextMethod()
}


#' @rdname print.som
#' @export
summary.som <- function(object,...)
{
    cat("Quantisation error: ",object$errors[length(object$errors)],"\n\n",
        sep="")
    cat("Parameters:\n")
    cat("       grid: ",object$somgrid$topo," grid of size ",
        object$somgrid$xdim,"x",object$somgrid$ydim," with diameter ",
        object$somgrid$diam,"\n",sep="")
    cat("     kernel:",object$control$kernel,
        if(!object$control$normalised) {" not normalised"} else {" normalised"},
        "\n",sep="")
    cat(" assignment:",object$control$assignment,"\n")
    cat("      radii:",object$control$radii,"\n")
    cat("  annealing:",object$control$mode,"\n")
    invisible()
}

#' @rdname print.som
#' @export
summary.somnum <- function(object,...)
{
    cat("\nSelf-Organising Map\n\n")
    NextMethod()
}



#' Compute all the distances between prototypes in a fitted Self-Organising Map
#' 
#' Computes all the pairwaise distances between the prototypes of a fitted
#' Self-Organising Map (SOM).
#' 
#' Contrarily to the [prototype.distances()] function, those methods
#' compute all the pairwise distances between the prototypes of the SOM in the
#' original space. This is useful in order to display those prototypes via a
#' nonlinear projection method such the Sammon mapping
#' ([MASS::sammon()]).
#' 
#' @param x an object of class `"somnum"`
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
#' data <- scale(iris[1:4])
#' 
#' # a small hexagonal grid
#' sg <- somgrid(xdim=8,ydim=8,topo="hex")
#' 
#' # fit the SOM
#' som <- batchsom(data,sg)
#' 
#' # display the prototypes via sammon mapping
#' library(MASS)
#' proto.sam <- sammon(as.dist(som))
#' plot(proto.sam$points)
#' 
#' # overlay the prior structure
#' lines(grid2lines(som,proto.sam$points))
#' 
#' @method as.dist somnum
#' @export
as.dist.somnum <- function(x,FUN=NULL) {
    ## the default Euclidean distance is what we want
    dist(x$prototypes)
}

#' @rdname as.dist.somnum
#' @export
as.matrix.somnum <- function(x, ...) {
    ## the default Euclidean distance is what we want
    as.matrix(dist(x$prototypes),diag=0)
}
