#' Initialise the prototypes of a SOM for vector data with a PCA
#'
#' Initialises the prototypes of a self-organising map for vector data with
#' a principal component analysis: the prototypes are regularly positioned,
#' according to the prior structure, in the plane spanned by the first two
#' principal components.
#'
#' When `weights` are given, the weighted covariance matrix of the data is
#' computed with [stats::cov.wt()], then [stats::princomp()] computes its
#' principal components. Without weights, the principal components are
#' computed by [stats::prcomp()], or by [stats::princomp()] when
#' `with.princomp` is `TRUE`. As a consequence, unless `with.princomp` is
#' `TRUE`, the initialisation of unweighted data may differ from the one of
#' the same data with uniform weights.
#'
#' @inheritParams sominit.pca
#' @param data a matrix or data frame of observations (which should be
#'   scaled).
#' @param weights optional weights of the data points.
#' @param with.princomp whether [stats::princomp()] rather than
#'   [stats::prcomp()] computes the principal components when there are no
#'   weights (see Details).
#' @param ... not used.
#' @returns A list with components
#'
#'   - `prototypes`: a matrix of initial prototypes, one row per unit;
#'   - `data.pca`: the result of [stats::prcomp()] or [stats::princomp()].
#' @family initialisation methods
#' @examples
#' X <- cbind(rnorm(500), rnorm(500))
#' sg <- somgrid(xdim = 7, ydim = 7, topo = "rect")
#' proto <- sominit.pca(X, sg)$prototypes
#' plot(X,
#'   pch = "+", col = "red", xlim = range(X[, 1], proto[, 1]),
#'   ylim = range(X[, 2], proto[, 2])
#' )
#' points(proto, pch = 20)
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

#' Best matching units of vector data
#'
#' Calls the C routine `bmu` (`src/bmu.c`); `bmu.R()` is the R reference
#' version.
#'
#' @param prototypes a matrix of prototypes, one per row.
#' @param data a matrix of observations, with the same columns.
#' @param weights optional weights of the observations (1 by default).
#' @returns A list with components `clusters`, the index of the closest
#'   prototype of each observation, and `error`, the weighted mean of the
#'   squared distances between the observations and their closest
#'   prototypes.
#' @noRd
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

#' Best and second best matching units of vector data
#'
#' Calls the C routine `second_bmu` (`src/bmu.c`).
#'
#' @inheritParams bmu
#' @returns A two column matrix with the indices of the closest and second
#'   closest prototypes of each observation (indices starting at 1).
#' @noRd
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

#' Best matching units of vector data with Heskes' rule
#'
#' Calls the C routine `bmu_heskes` (`src/bmu.c`); `bmu.heskes.R()` is the R
#' reference version.
#'
#' @inheritParams bmu
#' @param nv the square matrix of the neighbourhood influences between the
#'   units (see `neighborhood()`).
#' @returns A list with components `clusters`, the best matching unit of each
#'   observation according to Heskes' rule (see `batchsom()`), and `error`,
#'   the weighted mean of the squared distances between the observations and
#'   the prototypes of their best matching units.
#' @noRd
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



#' Fit a self-organising map to vector data
#'
#' The default method of [batchsom()] fits a self-organising map to vector
#' data (a matrix or a data frame of observations) with the standard batch
#' algorithm. The `"single"` assignment rule generally performs better than
#' Heskes' rule.
#'
#' When `prototypes` is missing, they are computed by
#' [sominit.pca.default()] when `init` is `"pca"` (default) and by
#' [sominit.random()] when `init` is `"random"`; the additional arguments
#' `...` are passed to these functions. See [batchsom()] for the annealing
#' schedule, the neighbourhood kernels and the assignment rules.
#'
#' @inheritParams batchsom
#' @param data a matrix or data frame of observations (which should be
#'   scaled).
#' @param prototypes a matrix of initial prototypes, with as many columns as
#'   `data` and one row per unit of the prior structure. If missing, they are
#'   computed by the method given by `init`.
#' @param ... additional arguments passed to the initialisation method.
#' @returns A fitted map, an object of class `"somnum"` and `"som"`: a list
#'   with the components described in [batchsom()], where `prototypes` is a
#'   matrix holding the coordinates of the prototypes (the code book
#'   vectors), one row per unit. When `keepdata` is `TRUE`, `weights` holds
#'   the weights of the data points, 1 for each observation when `weights`
#'   is missing.
#' @family SOM fitting
#' @examples
#' X <- scale(iris[1:4])
#'
#' # a small hexagonal grid
#' sg <- somgrid(xdim = 7, ydim = 7, topo = "hex")
#'
#' # fit the SOM with random initial prototypes
#' som <- batchsom(X, sg, init = "random")
#'
#' # and display the prototypes
#' plot(som)
#'
#' # the radii used during the training
#' som$control$radii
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

#' Batch SOM training loops for vector data
#'
#' `batchsom_lowlevel()` runs the `"stepwise"` annealing mode (C routine
#' `batch_som_optim`), `batchsom_lowlevel_continuous()` the `"continuous"`
#' mode (C routine `batch_som_optim_continuous`), both in `src/som.c`;
#' `batchsom_lowlevel_R()` is the R reference version of the former.
#'
#' @param somgrid the prior structure, with its `dist` component.
#' @param data a matrix of observations.
#' @param prototypes the matrix of initial prototypes.
#' @param weights the weights of the observations.
#' @param control the training parameters given by `batchsom_control()`,
#'   with the integer codes of the kernel (`kernel.int`) and of the
#'   assignment rule (`assignment.int`) used by the C code.
#' @param verbose whether the C code reports its progress.
#' @returns A fitted map of class `"somnum"` and `"som"` with components
#'   `somgrid`, `prototypes`, `classif` and `errors` (the other components
#'   are added by `batchsom.default()`).
#' @noRd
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

#' @rdname batchsom_lowlevel
#' @noRd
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




#' Colour coding of data with a self-organising map
#'
#' `colorCode()` maps observations to integers in an organised way: close
#' observations should be assigned close integers, and conversely. The
#' coding is obtained by fitting a one dimensional self-organising map (a
#' chain of `nbcolor` units) to the data: the code of an observation is the
#' index of its best matching unit. Its main use is a colour based linking
#' between views of the data (Vesanto, 2002).
#'
#' @param data a matrix or a data frame of observations.
#' @param nbcolor the number of colours, i.e. of units of the map.
#' @returns An integer vector with the code, between 1 and `nbcolor`, of each
#'   observation.
#' @references Vesanto, J. (2002) *Data Exploration Process Based on the
#'   Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
#'   Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
#'   Computing Series No. 115.
#' @family graphical tools
#' @examples
#' X <- scale(iris[1:4])
#' code <- colorCode(X, 50)
#' pairs(X, bg = rainbow(50)[code], pch = 21)
#' @export
colorCode <- function(data,nbcolor) {
    onedimgrid <- somgrid(xdim=nbcolor,ydim=1,topo="rectangular")
    colorsom <- batchsom(data,onedimgrid,steps=20)
    colorsom$classif
}



#' Map additional variables to the units of a self-organising map
#'
#' `mapToUnit()` maps additional variables, typically variables that were
#' not used to fit the map (e.g. factors), to the units of a fitted
#' self-organising map.
#'
#' The mapping relies only on the assignment of the training observations to
#' the units: if observation `k` was assigned to unit `l`, then `values[k, ]`
#' goes to the `l`-th element of the result. To assign new observations to
#' the units of a fitted map, use [predict()] (e.g. [predict.somnum()]).
#'
#' @param som a fitted map, an object of class `"som"`.
#' @param values a vector, a factor, a matrix or a data frame with one
#'   element or row per observation used to fit the map.
#' @returns A list with one element per unit of the map, holding the subset
#'   of `values` mapped to this unit.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' sg <- somgrid(xdim = 7, ydim = 7, topo = "hex")
#' som <- batchsom(X, sg)
#'
#' # the species in each unit
#' species <- mapToUnit(som, iris$Species)
#' species[1:3]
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

#' Counts of the levels of a factor in the units of a map
#'
#' Currently unused (but tested).
#'
#' @param som a fitted map.
#' @param values a factor with one value per observation used to fit `som`.
#' @returns A matrix with one row per unit and one column per level, giving
#'   the number of observations of each level assigned to each unit.
#' @noRd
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




#' Map new data to a fitted self-organising map for vector data
#'
#' Computes the best matching unit of new observations in a self-organising
#' map fitted to vector data.
#'
#' @param object a fitted map, an object of class `"somnum"`.
#' @param newdata a matrix or a data frame of observations with the same
#'   variables as the data used to fit the map.
#' @param ... not used.
#' @returns A list with components
#'
#'   - `classif`: the index of the best matching unit of each observation;
#'   - `error`: the quantisation error of the map on the new observations.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#'
#' # fit the SOM on part of the data
#' train <- sample(nrow(X), 100)
#' sg <- somgrid(xdim = 5, ydim = 5, topo = "hex")
#' som <- batchsom(X[train, ], sg)
#'
#' # map the remaining data
#' results <- predict(som, X[-train, ])
#' results$error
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



#' Describe a fitted self-organising map
#'
#' Print and summary methods for fitted self-organising maps: they describe
#' the prior structure of the map and the parameters of the training;
#' `summary()` also gives the final quantisation error and the radii.
#'
#' @param x,object a fitted map, an object of class `"som"`.
#' @param ... not used.
#' @returns `print()` returns `x` invisibly, `summary()` returns `NULL`
#'   invisibly.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' sg <- somgrid(xdim = 5, ydim = 5, topo = "hex")
#' som <- batchsom(X, sg)
#' som
#' summary(som)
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



#' Distances between all the prototypes of a self-organising map
#'
#' Computes all the pairwise distances between the prototypes of a fitted
#' self-organising map, in the data space. This is useful to display the
#' prototypes with a nonlinear projection method such as Sammon's mapping
#' ([MASS::sammon()]). In contrast, [prototype.distances()] computes the
#' distances between the prototypes of neighbouring units only.
#'
#' For a relational SOM, the distances are obtained by the relational
#' formula, which can give negative squared distances: they are replaced by
#' zero, with a warning. For a kernel SOM, the distances are computed in the
#' feature space of the kernel; negative squared distances, which can appear
#' when the kernel is not positive semi-definite, are replaced by `NA`.
#'
#' @param x a fitted map, an object of class `"somnum"`, `"relationalsom"`
#'   or `"kernelsom"`.
#' @param FUN not used.
#' @param ... not used.
#' @returns `as.matrix()` returns a square matrix and `as.dist()` an object
#'   of class `"dist"`.
#' @family fitted map tools
#' @examplesIf requireNamespace("MASS", quietly = TRUE)
#' X <- scale(iris[1:4])
#' sg <- somgrid(xdim = 8, ydim = 8, topo = "hex")
#' som <- batchsom(X, sg)
#'
#' # display the prototypes with Sammon's mapping
#' proto.sam <- MASS::sammon(as.dist(som))
#' plot(proto.sam$points)
#'
#' # overlay the prior structure
#' lines(grid2lines(som, proto.sam$points))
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
