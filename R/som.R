#' PCA initialisation of vector data
#'
#' Without weights, the principal components are computed by
#' [stats::prcomp()]; with weights, [stats::princomp()] computes them from
#' the weighted covariance matrix given by [stats::cov.wt()].
#'
#' @inheritParams init_pca
#' @returns A list with components `prototypes` and `data_pca`, the result
#'   of [stats::prcomp()] or [stats::princomp()].
#' @noRd
#' @export
init_pca.default <- function(data,grid,weights) {
    ## we don't scale the data
    if(is.null(weights)) {
        data.pca <- prcomp(data)
    } else {
        data.pca <- princomp(covmat=cov.wt(data,weights))
    }
    ## the more detailled axis is assigned to the first eigenvector
    if (grid$xdim>=grid$ydim) {
        x.ev <- 1
        y.ev <- 2
    } else {
        x.ev <- 2
        y.ev <- 1
    }
    if(grid$topology=="hexagonal") {
        xspan <- grid$xdim - 1
        if(grid$ydim>1) {
            xspan <- xspan+0.5
        }
        x <- seq(from=-2*data.pca$sdev[x.ev],by=4*data.pca$sdev[x.ev]/xspan,length.out=grid$xdim)
    } else {
        x <- seq(from=-2*data.pca$sdev[x.ev],to=2*data.pca$sdev[x.ev],length.out=grid$xdim)
    }
    y <- seq(from=2*data.pca$sdev[y.ev],to=-2*data.pca$sdev[y.ev],length.out=grid$ydim)
    base <- as.matrix(expand.grid(x = x, y = y))
    ## correction for hexagonal grids
    if(grid$topology=="hexagonal") {
        base[,1] <- base[,1]+rep(c(0,2*data.pca$sdev[x.ev]/xspan),each=grid$xdim,length.out=nrow(base))
    }
    ## map back the grid to the original space
    if(inherits(data.pca,"prcomp")) {
        mapped <- tcrossprod(base,data.pca$rotation[,c(x.ev,y.ev)])
    } else {
        mapped <- tcrossprod(base,data.pca$loadings[,c(x.ev,y.ev)])
    }
    ## decentering
    prototypes <- sweep(mapped,2,data.pca$center,"+")
    list(prototypes=prototypes,data_pca=data.pca)
}

#' @rdname init_pca.default
#' @noRd
#' @export
init_random.default <- function(data,grid,method,weights) {
    prototypes.random(data,grid$size,method,weights)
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
#'   observation according to Heskes' rule (see `som_model()`), and `error`,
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



#' @rdname fit_som
#' @noRd
#' @export
fit_som.default <- function(data,model,weights,keep_data,verbose,call) {
    control <- model_control(model)
    prototypes <- compute_init(model$init,data,model$grid,weights,
                               call=call)$prototypes
    result <- batchsom_lowlevel(model$grid,data,prototypes,
                                if(is.null(weights)) rep(1,nrow(data)) else weights,
                                control)
    if(verbose) {
        report_training(result$trace,model)
    }
    new_som_fit(model,result$prototypes,result$unit,result$trace,
                data=if(keep_data) data,weights=if(keep_data) weights,
                class="som_numeric")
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
#' @param control the training parameters given by `model_control()`.
#' @returns A list with components `prototypes`, `unit` (the best matching
#'   units) and `trace` (the training trace, see `fit.som_model()`).
#' @noRd
batchsom_lowlevel <- function(somgrid,data,prototypes,weights,control) {
    data <- as.matrix(data)
    result <- cpp_batch_som(as.matrix(prototypes),data,as.double(weights),
                            as.integer(control$assignment.int),
                            somgrid$dist,as.double(control$radii),
                            as.integer(control$max.iter),
                            as.integer(control$kernel.int),
                            as.logical(control$normalised),
                            as.double(control$cut),
                            control$mode=="continuous")
    prototypes <- result$prototypes
    dimnames(prototypes) <- list(NULL,dimnames(data)[[2]])
    list(prototypes=prototypes,unit=result$classif,trace=result$trace)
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
    colorsom <- fit(som_model(onedimgrid,steps=20),data)
    colorsom$unit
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
#' the units of a fitted map, use [predict()] (e.g. [predict.som_numeric()]).
#'
#' @param som a fitted map, an object of class `"som_fit"`.
#' @param values a vector, a factor, a matrix or a data frame with one
#'   element or row per observation used to fit the map.
#' @returns A list with one element per unit of the map, holding the subset
#'   of `values` mapped to this unit.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' sg <- som_grid(xdim = 7, ydim = 7, topology = "hex")
#' som <- fit(som_model(sg), X)
#'
#' # the species in each unit
#' species <- mapToUnit(som, iris$Species)
#' species[1:3]
#' @export
mapToUnit <- function(som,values) {
    if(is.null(nrow(values))) {
        if(length(values)!=length(som$unit)) {
            cli::cli_abort(
                c("{.arg values} must have one element per observation used
                   to fit {.arg som}",
                  "x" = "{.arg values} has length {.val {length(values)}},
                         expected {.val {length(som$unit)}}."),
                class = "yasomi_error_dimension")
        }
    } else {
        check_dimension(values,length(som$unit),
                        "one row per observation used to fit {.arg som}")
    }
    result <- vector("list",nrow(som$prototypes))
    if(is.null(dim(values))) {
        for(i in 1:length(result)) {
            result[[i]] <- values[som$unit==i]
        }
    } else {
        for(i in 1:length(result)) {
            result[[i]] <- values[som$unit==i,]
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
    if(length(values)!=length(som$unit)) {
        cli::cli_abort(
            c("{.arg values} must have one element per observation used to
               fit {.arg som}",
              "x" = "{.arg values} has length {.val {length(values)}},
                     expected {.val {length(som$unit)}}."),
            class = "yasomi_error_dimension")
    }
    lv <- levels(values)
    result <- matrix(0,nrow=nrow(som$prototypes),ncol=length(lv),
                     dimnames=list(c(),lv))
    coded <- unclass(values)
    for(i in 1:length(som$unit)) {
        result[som$unit[i],coded[i]] <- result[som$unit[i],coded[i]] + 1
    }
    result
}




#' Map new data to a fitted self-organising map for vector data
#'
#' Computes the best matching unit of new observations in a self-organising
#' map fitted to vector data.
#'
#' @param object a fitted map, an object of class `"som_numeric"`.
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
#' som <- fit(som_model(sg), X[train, ])
#'
#' # map the remaining data
#' results <- predict(som, X[-train, ])
#' results$error
#' @export
predict.som_numeric <- function(object,newdata,...) {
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
#' @param x,object a fitted map, an object of class `"som_fit"`, or for
#'   `format.summary_som_fit()` and `print.summary_som_fit()` its summary, an
#'   object of class `"summary_som_fit"`.
#' @param ... not used.
#' @returns `print()` returns `x` invisibly and `format()` a character vector.
#'   `summary()` returns an object of class `"summary_som_fit"`, a list with
#'   components:
#'   * `type`: the type of data, `"numerical"`, `"relational"` or `"kernel"`;
#'   * `model`: the specification of the map (see [som_model()]);
#'   * `error`: the final quantisation error;
#'   * `n`: the number of observations;
#'   * `empty`: the number of units with no observation.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' sg <- som_grid(xdim = 5, ydim = 5, topology = "hex")
#' som <- fit(som_model(sg), X)
#' som
#' summary(som)
#' @export
format.som_fit <- function(x,...) {
    cli::cli_format_method({
        cli::cli_h2(som_title(som_type(x)))
        cli::cli_ul()
        som_cli_items(x$model)
        cli::cli_end()
    })
}

#' @rdname format.som_fit
#' @export
print.som_fit <- function(x,...) {
    cat(format(x,...),sep="\n")
    invisible(x)
}

#' @rdname format.som_fit
#' @export
summary.som_fit <- function(object,...) {
    structure(list(type=som_type(object),model=object$model,
                   error=object$trace$error[nrow(object$trace)],
                   n=length(object$unit),
                   empty=object$model$grid$size-
                       length(unique(object$unit))),
              class="summary_som_fit")
}

#' @rdname format.som_fit
#' @export
format.summary_som_fit <- function(x,...) {
    cli::cli_format_method({
        cli::cli_h2(som_title(x$type))
        cli::cli_ul()
        cli::cli_li("Quantisation error: {.val {signif(x$error, 6)}}.")
        cli::cli_li("{.val {x$n}} observation{?s}, {.val {x$empty}} empty
                     unit{?s}.")
        som_cli_items(x$model,all_radii=TRUE)
        cli::cli_end()
    })
}

#' @rdname format.som_fit
#' @export
print.summary_som_fit <- function(x,...) {
    cat(format(x,...),sep="\n")
    invisible(x)
}

#' Type of data of a fitted map
#'
#' @param som a fitted map.
#' @returns `"numerical"`, `"relational"` or `"kernel"`.
#' @noRd
som_type <- function(som) {
    if(inherits(som,"som_relational")) {
        "relational"
    } else if(inherits(som,"som_kernel")) {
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
#' @param model the specification of the map (see `som_model()`).
#' @param all_radii whether to list all the radii, or only the first and the
#'   last ones when there are more than five.
#' @returns The value of the last cli call, used for its side effect.
#' @noRd
som_cli_items <- function(model,all_radii=FALSE) {
    cli::cli_li("Grid: {grid_description(model$grid)}.")
    radii <- signif(model$radii,4)
    n_radii <- length(radii)
    annealing <- model$algorithm$annealing
    if(all_radii || n_radii<6) {
        cli::cli_li("Training: batch algorithm, {annealing} annealing with
                     {if (n_radii == 1) \"radius\" else \"radii\"}
                     {.val {radii}}.")
    } else {
        cli::cli_li("Training: batch algorithm, {annealing} annealing with
                     {n_radii} radii from {.val {radii[1]}} down to
                     {.val {radii[n_radii]}}.")
    }
    cli::cli_li("Neighbourhood: {model$neighbourhood} kernel, {if
                 (model$normalised) \"normalised\" else \"not normalised\"},
                 {model$assignment} assignment rule.")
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
#' @param x a fitted map, an object of class `"som_numeric"`, `"som_relational"`
#'   or `"som_kernel"`.
#' @param FUN not used.
#' @param ... not used.
#' @returns `as.matrix()` returns a square matrix and `as.dist()` an object
#'   of class `"dist"`.
#' @family fitted map tools
#' @examplesIf requireNamespace("MASS", quietly = TRUE)
#' X <- scale(iris[1:4])
#' sg <- som_grid(xdim = 8, ydim = 8, topology = "hex")
#' som <- fit(som_model(sg), X)
#'
#' # display the prototypes with Sammon's mapping
#' proto.sam <- MASS::sammon(as.dist(som))
#' plot(proto.sam$points)
#'
#' # overlay the prior structure
#' lines(grid2lines(som, proto.sam$points))
#' @method as.dist som_numeric
#' @export
as.dist.som_numeric <- function(x,FUN=NULL) {
    ## the default Euclidean distance is what we want
    dist(x$prototypes)
}

#' @rdname as.dist.som_numeric
#' @export
as.matrix.som_numeric <- function(x, ...) {
    ## the default Euclidean distance is what we want
    as.matrix(dist(x$prototypes),diag=0)
}
