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
#' `TRUE`, the initialisation of unweighted data may differ from that of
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
#' sg <- som_grid(xdim = 7, ydim = 7, topology = "rect")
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
    if(somgrid$topology=="hexagonal") {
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
    if(somgrid$topology=="hexagonal") {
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
#' Calls the compiled `cpp_bmu()` (`src/bmu.cpp`); `bmu.R()` is the R
#' reference version.
#'
#' @param prototypes a matrix of prototypes, one per row.
#' @param data a matrix of observations, with the same columns.
#' @param weights optional weights of the observations (1 by default).
#' @returns A list with components `clusters`, the index of the closest
#'   prototype of each observation, and `error`, the weighted mean of the
#'   squared distances between the observations and their closest
#'   prototypes.
#' @noRd
bmu <- function(prototypes,data,weights,call=rlang::caller_env()) {
    check_dimension(data,ncol(prototypes),"one column per variable of the map",
                    rows=FALSE,call=call)
    if(missing(weights)) {
        weights <- rep(1,nrow(data))
    } else {
        check_weights(weights,nrow(data),call=call)
    }
    cpp_bmu(as.matrix(prototypes),as.matrix(data),as.double(weights))
}

#' Best and second best matching units of vector data
#'
#' Calls the compiled `cpp_second_bmu()` (`src/bmu.cpp`).
#'
#' @inheritParams bmu
#' @returns A two-column matrix with the indices of the closest and second
#'   closest prototypes of each observation (indices starting at 1).
#' @noRd
secondBmu <- function(prototypes,data,call=rlang::caller_env()) {
    check_dimension(data,ncol(prototypes),"one column per variable of the map",
                    rows=FALSE,call=call)
    cpp_second_bmu(as.matrix(prototypes),as.matrix(data))
}

#' Best matching units of vector data with Heskes' rule
#'
#' Calls the compiled `cpp_bmu_heskes()` (`src/bmu.cpp`); `bmu.heskes.R()` is
#' the R reference version.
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
    check_dimension(data,ncol(prototypes),"one column per variable of the map",
                    rows=FALSE)
    check_dimension(nv,nrow(prototypes),"one row per prototype")
    check_dimension(nv,nrow(prototypes),"one column per prototype",rows=FALSE)
    if(missing(weights)) {
        weights <- rep(1,nrow(data))
    } else {
        check_weights(weights,nrow(data))
    }
    ## the compiled code reads the influences on a unit in a column
    cpp_bmu_heskes(as.matrix(prototypes),t(nv),as.matrix(data),
                   as.double(weights))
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
#'   matrix holding the coordinates of the prototypes (the codebook
#'   vectors), one row per unit. When `keepdata` is `TRUE`, `weights` holds
#'   the weights of the data points, 1 for each observation when `weights`
#'   is missing.
#' @family SOM fitting
#' @examples
#' X <- scale(iris[1:4])
#'
#' # a small hexagonal grid
#' sg <- som_grid(xdim = 7, ydim = 7, topology = "hex")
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
    check_som_grid(somgrid)
    check_flag(verbose)
    check_flag(keepdata)
    the.call <- match.call()
    the.call[[1]] <- batchsom_control
    the.call$error_call <- environment()
    control <- eval(the.call,envir = parent.frame())
    control$assignment.int <- switch(control$assignment,"single"=0,"heskes"=1)
    control$kernel.int <- switch(control$kernel,"gaussian"=0,"linear"=1,"zeroone"=2)
    if(!missing(weights)) {
        check_weights(weights,nrow(data))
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
        check_prototypes(prototypes,somgrid,ncol(data),
                         "one column per variable of {.arg data}")
    }
    if(is.null(weights)) {
        weights <- rep(1,nrow(data))
    }
    ## distances?
    if(is.null(somgrid$dist)) {
        somgrid$dist <- as.matrix(dist(somgrid$pts,method="Euclidean"),diag=0)
    }
    pre <- batchsom_lowlevel(somgrid,data,prototypes,weights,control,
                             verbose)
    pre$control <- control
    if(keepdata) {
        pre$data  <- data
        pre$weights <- weights
    }
    pre
}

#' Batch SOM training loop for vector data
#'
#' Calls the compiled `cpp_batch_som()` (`src/som.cpp`), in the annealing
#' mode given by `control$mode`; `batchsom_lowlevel_R()` is the R reference
#' version of the `"stepwise"` mode.
#'
#' @param somgrid the prior structure, with its `dist` component.
#' @param data a matrix of observations.
#' @param prototypes the matrix of initial prototypes.
#' @param weights the weights of the observations.
#' @param control the training parameters given by `batchsom_control()`,
#'   with the integer codes of the kernel (`kernel.int`) and of the
#'   assignment rule (`assignment.int`) used by the compiled code.
#' @param verbose whether to report the progress of the training (see
#'   `report_training()`).
#' @returns A fitted map of class `"somnum"` and `"som"` with components
#'   `somgrid`, `prototypes`, `classif` and `errors` (the other components
#'   are added by `batchsom.default()`).
#' @noRd
batchsom_lowlevel <- function(somgrid,data,prototypes,weights,control,verbose) {
    data <- as.matrix(data)
    result <- cpp_batch_som(as.matrix(prototypes),data,as.double(weights),
                            as.integer(control$assignment.int),
                            somgrid$dist,as.double(control$radii),
                            as.integer(control$max.iter),
                            as.integer(control$kernel.int),
                            as.logical(control$normalised),
                            as.double(control$cut),
                            control$mode=="continuous")
    if(verbose) {
        report_training(result$trace,control)
    }
    prototypes <- result$prototypes
    dimnames(prototypes) <- list(NULL,dimnames(data)[[2]])
    res <- list(somgrid=somgrid,
                prototypes=prototypes,
                classif=result$classif,
                errors=result$errors)
    class(res) <- c("somnum","som")
    res
}

#' Record the trace of a training loop
#'
#' Creates a recorder for the trace of the R training loops, in the format of
#' the trace returned by `cpp_batch_som()`.
#'
#' @returns A list of two functions: `add(step, radius, iteration, error,
#'   stable, oscillating = FALSE)` records one assignment of the observations
#'   (`iteration` is `NA` for the final assignment) and `get()` returns the
#'   trace, a data frame with one row per assignment.
#' @noRd
trace_recorder <- function() {
    rows <- list()
    list(add = function(step, radius, iteration, error, stable,
                        oscillating = FALSE) {
             rows[[length(rows) + 1L]] <<- data.frame(
                 step = step, radius = radius, iteration = iteration,
                 error = error, stable = stable, oscillating = oscillating)
             invisible(NULL)
         },
         get = function() do.call(rbind, rows))
}

#' Report the progress of the training of a SOM
#'
#' Reports the trace of a training (see `cpp_batch_som()` and
#' `trace_recorder()`) with cli messages, after the training: one line per
#' radius, then the final quantisation error.
#'
#' @param trace the training trace, a data frame with columns `step`,
#'   `radius`, `iteration`, `error`, `stable` and optionally `oscillating`.
#' @param control the training parameters given by `batchsom_control()`.
#' @returns `NULL`, invisibly.
#' @noRd
report_training <- function(trace,control) {
    if(is.null(trace$oscillating)) {
        trace$oscillating <- FALSE
    }
    epochs <- trace[!is.na(trace$iteration),]
    lines <- vapply(split(epochs,epochs$step),function(step) {
        last <- nrow(step)
        epochs <- sprintf("%d epoch%s",last,if(last>1) "s" else "")
        status <- if(control$mode=="continuous") {
            ""
        } else if(step$stable[last]) {
            paste0(" after ",epochs," (stable)")
        } else if(step$oscillating[last]) {
            paste0(" after ",epochs," (oscillating)")
        } else {
            paste0(" after ",epochs," (not stable)")
        }
        paste0("Radius ",format(step$radius[1],digits=4),": error ",
               format(step$error[last],digits=6),status)
    },character(1))
    mode <- if(control$mode=="continuous") "Continuous" else "Stepwise"
    kernel <- paste0(control$kernel,
                     if(control$normalised) " (normalised)" else "")
    final_error <- trace$error[nrow(trace)]
    cli::cli_inform(c(
        "i" = "{mode} annealing over {length(control$radii)} radi{?us/i},
               {kernel} kernel, {control$assignment} assignment rule.",
        rlang::set_names(lines,rep("*",length(lines))),
        "v" = "Final quantisation error: {format(final_error, digits = 6)}."),
        class = "yasomi_message_training")
    invisible(NULL)
}

#' Report the progress of a batch k-means
#'
#' @param trace the trace of the clustering, recorded by `trace_recorder()`
#'   with one step and one row per iteration.
#' @param converged whether the clustering reached a stable partition.
#' @returns `NULL`, invisibly.
#' @noRd
report_kmeans <- function(trace,converged) {
    epochs <- trace[!is.na(trace$iteration),]
    lines <- paste0("Iteration ",epochs$iteration,": error ",
                    vapply(epochs$error,format,character(1),digits=6))
    cli::cli_inform(c(
        "i" = "Batch k-means, {nrow(epochs)} iteration{?s}{if (converged)
               \" (stable)\" else \" (not stable)\"}.",
        rlang::set_names(lines,rep("*",length(lines))),
        "v" = "Final quantisation error:
               {format(trace$error[nrow(trace)], digits = 6)}."),
        class = "yasomi_message_training")
    invisible(NULL)
}

#' Colour coding of data with a self-organising map
#'
#' `colorCode()` maps observations to integers in an organised way: close
#' observations should be assigned close integers, and conversely. The
#' coding is obtained by fitting a one-dimensional self-organising map (a
#' chain of `nbcolor` units) to the data: the code of an observation is the
#' index of its best matching unit. Its main use is a colour-based linking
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
    onedimgrid <- som_grid(xdim=nbcolor,ydim=1,topology="rectangular")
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
#' sg <- som_grid(xdim = 7, ydim = 7, topology = "hex")
#' som <- batchsom(X, sg)
#'
#' # the species in each unit
#' species <- mapToUnit(som, iris$Species)
#' species[1:3]
#' @export
mapToUnit <- function(som,values) {
    if(is.null(nrow(values))) {
        if(length(values)!=length(som$classif)) {
            cli::cli_abort(
                c("{.arg values} must have one element per observation used
                   to fit {.arg som}",
                  "x" = "{.arg values} has length {.val {length(values)}},
                         expected {.val {length(som$classif)}}."),
                class = "yasomi_error_dimension")
        }
    } else {
        check_dimension(values,length(som$classif),
                        "one row per observation used to fit {.arg som}")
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
        cli::cli_abort(c("{.arg values} must be a factor",
                         "x" = "{.arg values} is {.obj_type_friendly {values}}."))
    }
    if(length(values)!=length(som$classif)) {
        cli::cli_abort(
            c("{.arg values} must have one element per observation used to
               fit {.arg som}",
              "x" = "{.arg values} has length {.val {length(values)}},
                     expected {.val {length(som$classif)}}."),
            class = "yasomi_error_dimension")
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
#' sg <- som_grid(xdim = 5, ydim = 5, topology = "hex")
#' som <- batchsom(X[train, ], sg)
#'
#' # map the remaining data
#' results <- predict(som, X[-train, ])
#' results$error
#' @export
predict.somnum <- function(object,newdata,...) {
    som <- object
    newdata <- as.matrix(newdata)
    check_dimension(newdata,ncol(som$prototypes),
                    "one column per variable of the map",rows=FALSE)
    pre <- bmu(som$prototypes,newdata)
    list(classif=pre$clusters,error=pre$error)
}



#' Describe a fitted self-organising map
#'
#' Print and summary methods for fitted self-organising maps. `print()`
#' describes the map: the type of data, the prior structure and the
#' parameters of the training. `summary()` adds the final quantisation error,
#' the number of observations and of empty units, and all the radii of the
#' annealing schedule.
#'
#' @param x,object a fitted map, an object of class `"som"`, or for
#'   `format.summary_som()` and `print.summary_som()` its summary, an object
#'   of class `"summary_som"`.
#' @param ... not used.
#' @returns `print()` returns `x` invisibly and `format()` a character vector.
#'   `summary()` returns an object of class `"summary_som"`, a list with
#'   components:
#'   * `type`: the type of data, `"numerical"`, `"relational"` or `"kernel"`;
#'   * `somgrid`: the prior structure;
#'   * `control`: the training parameters (see [batchsom()]);
#'   * `error`: the final quantisation error;
#'   * `n`: the number of observations;
#'   * `empty`: the number of units with no observation.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' sg <- som_grid(xdim = 5, ydim = 5, topology = "hex")
#' som <- batchsom(X, sg)
#' som
#' summary(som)
#' @export
format.som <- function(x,...) {
    cli::cli_format_method({
        cli::cli_h2(som_title(som_type(x)))
        cli::cli_ul()
        som_cli_items(x$somgrid,x$control)
        cli::cli_end()
    })
}

#' @rdname format.som
#' @export
print.som <- function(x,...) {
    cat(format(x,...),sep="\n")
    invisible(x)
}

#' @rdname format.som
#' @export
summary.som <- function(object,...) {
    structure(list(type=som_type(object),somgrid=object$somgrid,
                   control=object$control,
                   error=object$errors[length(object$errors)],
                   n=length(object$classif),
                   empty=object$somgrid$size-
                       length(unique(object$classif))),
              class="summary_som")
}

#' @rdname format.som
#' @export
format.summary_som <- function(x,...) {
    cli::cli_format_method({
        cli::cli_h2(som_title(x$type))
        cli::cli_ul()
        cli::cli_li("Quantisation error: {.val {signif(x$error, 6)}}.")
        cli::cli_li("{.val {x$n}} observation{?s}, {.val {x$empty}} empty
                     unit{?s}.")
        som_cli_items(x$somgrid,x$control,all_radii=TRUE)
        cli::cli_end()
    })
}

#' @rdname format.som
#' @export
print.summary_som <- function(x,...) {
    cat(format(x,...),sep="\n")
    invisible(x)
}

#' Type of data of a fitted map
#'
#' @param som a fitted map.
#' @returns `"numerical"`, `"relational"` or `"kernel"`.
#' @noRd
som_type <- function(som) {
    if(inherits(som,"relationalsom")) {
        "relational"
    } else if(inherits(som,"kernelsom")) {
        "kernel"
    } else {
        "numerical"
    }
}

#' Title of the description of a fitted map
#'
#' @param type the type of data, as given by `som_type()`.
#' @returns A character string.
#' @noRd
som_title <- function(type) {
    switch(type,
           numerical="Self-organising map",
           relational="Relational self-organising map (dissimilarity data)",
           kernel="Kernel self-organising map")
}

#' Describe the grid and the training parameters of a map with cli
#'
#' Emits cli list items, in a `cli::cli_format_method()` context.
#'
#' @param somgrid the prior structure of the map.
#' @param control the training parameters given by `batchsom_control()`.
#' @param all_radii whether to list all the radii, or only the first and the
#'   last ones when there are more than five.
#' @returns The value of the last cli call, used for its side effect.
#' @noRd
som_cli_items <- function(somgrid,control,all_radii=FALSE) {
    cli::cli_li("Grid: {grid_description(somgrid)}.")
    radii <- signif(control$radii,4)
    n_radii <- length(radii)
    if(all_radii || n_radii<6) {
        cli::cli_li("Training: {control$mode} annealing with
                     {if (n_radii == 1) \"radius\" else \"radii\"}
                     {.val {radii}}.")
    } else {
        cli::cli_li("Training: {control$mode} annealing with {n_radii} radii
                     from {.val {radii[1]}} down to {.val {radii[n_radii]}}.")
    }
    cli::cli_li("Neighbourhood: {control$kernel} kernel, {if
                 (control$normalised) \"normalised\" else \"not normalised\"},
                 {control$assignment} assignment rule.")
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
#' sg <- som_grid(xdim = 8, ydim = 8, topology = "hex")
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
