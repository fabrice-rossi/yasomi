#' Split arguments on a name prefix
#'
#' @param prefix the prefix, without its trailing underscore.
#' @param args a named list of arguments.
#' @returns A list with components `with.prefix`, the arguments whose names
#'   start with `prefix_`, renamed without the prefix (`NULL` if there are
#'   none), and `others`, the other arguments.
#' @noRd
split_on_prefix <- function(prefix,args) {
    locate.pattern <- paste0("^",prefix,"_")
    with.prefix <- grep(locate.pattern,names(args))
    if(length(with.prefix)>0) {
        new.names <-
            sub(paste(locate.pattern,"(.*)",sep=""),"\\1",names(args)[with.prefix])
        wp <- list()
        wp[new.names] <- args[with.prefix]
        list(with.prefix=wp,others=args[-with.prefix])
    } else {
        list(with.prefix=NULL,others=args)
    }
}

#' Scale the columns of a matrix to a target interval
#'
#' @param X a numerical matrix.
#' @param targets the bounds of the target interval.
#' @param global whether all the columns share the same scaling (`TRUE`) or
#'   each column is scaled separately (`FALSE`).
#' @returns The scaled matrix, whose minimum and maximum (globally or per
#'   column) are mapped to `targets`; `NA` values are ignored.
#' @noRd
flex.scale <- function(X,targets,global=FALSE) {
    if(global) {
        X.range <- range(X,na.rm=TRUE)
        (X-X.range[1])/diff(X.range)*diff(targets)+targets[1]
    } else {
        apply(X,2,function(x) {x.range <- range(x,na.rm=TRUE); (x-x.range[1])/diff(x.range)*diff(targets)+targets[1]})
    }
}

#' Scale a list of matrices to a target interval
#'
#' The list version of `flex.scale()`, with scaling factors computed over all
#' the (non empty) matrices of the list. Currently unused.
#'
#' @param l a list of numerical matrices with the same columns.
#' @inheritParams flex.scale
#' @returns The list of scaled matrices.
#' @noRd
flex.scale.list <- function(l,targets,global=FALSE) {
    if(global) {
        l.range <- c(min(unlist(sapply(l,function(x) if(nrow(x)>0) min(x,na.rm=TRUE)))),
                     max(unlist(sapply(l,function(x) if(nrow(x)>0) max(x,na.rm=TRUE)))))
        l.scale <- diff(targets)/diff(l.range)
        lapply(l,function(x) (x-l.range[1])*l.scale + targets[1])
    } else {
        l.ranges <- lapply(l,function(x) if (nrow(x)>0) apply(x,2,range,na.rm=TRUE))
        l.mins <- apply(sapply(l.ranges,function(x) if(is.null(x)) rep(Inf,ncol(l[[1]])) else x[1,]),1,min)
        l.maxs <- apply(sapply(l.ranges,function(x) if(is.null(x)) rep(-Inf,ncol(l[[1]])) else x[2,]),1,max)
        l.scales <- diff(targets)/(l.maxs - l.mins)
        lapply(l,function(x) if(nrow(x)>0) sweep(sweep(x,2,l.mins,"-"),2,l.scales,"*")+targets[1] )
    }
}

#' Stack the elements of a list of data
#'
#' Used by `plot.som()` in the `"data"` mode.
#'
#' @param l a list whose elements are all matrices or data frames with the
#'   same columns, or all factors with the same levels.
#' @returns For matrices and data frames, a list with components `m`, the
#'   rows of all the elements stacked in a matrix, and `classif`, the index of
#'   the element of each row. For factors, a list with components `m`, a
#'   matrix with one row per element giving the counts of the levels,
#'   `classif`, the indices of the elements, and `levels`, the levels.
#' @noRd
to.matrix <- function(l) {
    if(is.matrix(l[[1]]) || is.data.frame(l[[1]])) {
        nbrows <- sum(sapply(l,function(x) nrow(x)))
        nbcols <- ncol(l[[1]])
        res <- matrix(NA,ncol=nbcols,nrow=nbrows,dimnames=list(as.character(1:nbrows),colnames(l[[1]])))
        classif <- rep(NA,nbrows)
        pos <- 1
        for(i in seq_along(l)) {
            if(!is.null(l[[i]]) && nrow(l[[i]])>0) {
                res[pos:(pos+nrow(l[[i]])-1),] <- as.matrix(l[[i]])
                classif[pos:(pos+nrow(l[[i]])-1)] <- i
                pos <- pos+nrow(l[[i]])
            }
        }
        list(m=res,classif=classif)
    } else if(is.factor(l[[1]])) {
        res <- t(sapply(l,function(x) tabulate(x,nbins=length(levels(l[[1]])))))
        colnames(res) <- levels(l[[1]])
        classif <- seq_along(l)
        list(m=res,classif=classif,levels=levels(l[[1]]))
    } else {
        cli::cli_abort(
            c("{.arg y} must be a list of matrices, data frames or factors",
              "x" = "Its first element is {.obj_type_friendly {l[[1]]}}."),
            call = rlang::caller_env())
    }
}

#' Give default values to missing arguments
#'
#' Currently unused.
#'
#' @param args a named list of arguments.
#' @param replace whether the values given in `...` replace the existing
#'   ones.
#' @param ... named default values, unevaluated.
#' @returns `args`, with the (unevaluated) values of `...` added for the
#'   arguments that are missing, or for all of them if `replace` is `TRUE`.
#' @noRd
default.args <- function(args,replace=FALSE,...) {
    call <- match.call(expand.dots=FALSE)
    for(arg in names(call$...)) {
        if(is.null(args[[arg]]) | replace) {
            args[[arg]] <- call$...[[arg]]
        } 
    }
    args
}


#' Euclidean distances between two sets of points
#'
#' The differences are computed directly, not from the norms and the inner
#' products, as the two-argument form of `proxy::dist()` (used up to yasomi
#' 0.3) did.
#'
#' @param x,y numeric matrices (or objects coercible to matrices) with the
#'   same number of columns, one point per row.
#' @returns A matrix with one row per point of `x` and one column per point
#'   of `y`, holding the Euclidean distances between them.
#' @noRd
cross_distances <- function(x, y) {
  x <- as.matrix(x)
  y <- as.matrix(y)
  squared <- matrix(0, nrow(x), nrow(y))
  for (k in seq_len(ncol(x))) {
    squared <- squared + outer(x[, k], y[, k], "-")^2
  }
  sqrt(squared)
}
