#' Distances between the prototypes of a self-organising map
#'
#' `prototype_distances()` computes the distances between all the prototypes
#' of a fitted self-organising map, in the data space. They are the basis of
#' the u-matrix ([u_matrix()], [distance_surface()]) and of Kaski and Lagus'
#' error measure ([kaski_lagus_error()]), and can be used to display the
#' prototypes with a nonlinear projection method such as Sammon's mapping
#' ([MASS::sammon()]) or to cluster them ([stats::hclust()]).
#'
#' The distances are Euclidean distances for a map fitted to vector data.
#' For a relational map, they are given by the relational formula, which can
#' give negative squared distances when the dissimilarities are not
#' Euclidean; for a kernel map, they are computed in the feature space of the
#' kernel, where negative squared distances can appear when the kernel is not
#' positive semi-definite. Negative squared distances are replaced by zero,
#' with a warning.
#'
#' The result is a `"dist"` object, which also holds the prior structure of
#' the map. With `path = TRUE`, its `as.matrix()` method gives instead the
#' distances along the prior structure: the length of the shortest path
#' between two units in the graph whose nodes are the units, whose edges link
#' direct neighbours in the prior structure and whose edge lengths are the
#' distances between their prototypes (the distance used by
#' [kaski_lagus_error()]).
#'
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @param ... not used.
#' @returns `prototype_distances()` returns an object of class
#'   `c("som_prototype_dist", "dist")`, with the prior structure of the map in
#'   its `"grid"` attribute. `as.matrix()` returns a square matrix.
#' @references Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps,
#'   in: C. von der Malsburg, W. von Seelen, J. Vorbrüggen and B. Sendhoff
#'   (eds.), *Proceedings of the International Conference on Artificial Neural
#'   Networks (ICANN'96, Bochum, Germany)*, vol. 1112 of Lecture Notes in
#'   Computer Science, Springer, pp. 809--814.
#' @seealso [u_matrix()] and [distance_surface()] for the distances between
#'   neighbouring units, and [autoplot()][autoplot.som_prototype_dist()] to
#'   display them.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(8, 8, topology = "hexagonal")), X)
#' pd <- prototype_distances(map)
#'
#' # a hierarchical clustering of the prototypes
#' plot(hclust(pd, method = "ward.D2"))
#'
#' # the distances along the prior structure
#' image(as.matrix(pd, path = TRUE))
#' @examplesIf requireNamespace("MASS", quietly = TRUE)
#' # display the prototypes with Sammon's mapping
#' proto_sam <- MASS::sammon(pd, trace = FALSE)
#' plot(proto_sam$points, asp = 1)
#'
#' # overlay the prior structure
#' edges <- grid_edges(map, positions = proto_sam$points)
#' segments(edges$x, edges$y, edges$xend, edges$yend)
#' @export
prototype_distances <- function(object, ...) {
  rlang::check_dots_empty()
  check_som_fit(object)
  prototypes <- object$prototypes
  if (inherits(object, "som_relational")) {
    squared <- prototypes %*% object$cache$Dalpha
    squared <- sweep(sweep(squared, 1, object$cache$nf, "-"),
      2, object$cache$nf, "-")
  } else if (inherits(object, "som_kernel")) {
    pnorms <- object$cache$pnorms
    squared <- outer(pnorms, pnorms, "+") -
      2 * prototypes %*% object$cache$Kp
  } else {
    squared <- NULL
  }
  if (is.null(squared)) {
    distances <- c(stats::dist(prototypes))
  } else {
    ## the distance between units i < j is computed from row i, as the
    ## distances between neighbouring units of yasomi 0.3
    distances <- relational.sqrt(t(squared)[lower.tri(squared)])
  }
  new_som_prototype_dist(distances, object$model$grid)
}

#' Build a `"som_prototype_dist"` object
#'
#' @param distances the distances between the prototypes, in the order of a
#'   `"dist"` object.
#' @param grid the prior structure of the map.
#' @returns An object of class `c("som_prototype_dist", "dist")`.
#' @noRd
new_som_prototype_dist <- function(distances, grid) {
  structure(distances,
    Size = grid$size, Diag = FALSE, Upper = FALSE, grid = grid,
    class = c("som_prototype_dist", "dist")
  )
}

#' Distances between the prototypes of neighbouring units
#'
#' @param x an object of class `"som_prototype_dist"`.
#' @returns A matrix with one row per unit and one column per possible
#'   neighbour (8 for a rectangular grid, 6 for a hexagonal one), holding the
#'   distances between the prototype of the unit and the prototypes of its
#'   neighbours (`NA` for the missing neighbours of units on the border of
#'   the grid): the representation of yasomi 0.3, used by the u-matrix.
#' @noRd
neighbour_distances <- function(x) {
  sg <- attr(x, "grid")
  full <- matrix(0, sg$size, sg$size)
  full[lower.tri(full)] <- unclass(x)
  full <- full + t(full)
  pd <- function(i, j, k, l) {
    full[i + (j - 1) * sg$xdim, k + (l - 1) * sg$xdim]
  }
  if (sg$topology == "rectangular") {
    ## column major
    distances <- matrix(NA, nrow = sg$size, ncol = 8)
    pos <- 1
    for (j in 1:sg$ydim) {
      for (i in 1:sg$xdim) {
        ## right
        if (i < sg$xdim) {
          distances[pos, 1] <- pd(i, j, i + 1, j)
        }
        ## lower right
        if (j < sg$ydim && i < sg$xdim) {
          distances[pos, 2] <- pd(i, j, i + 1, j + 1)
        }
        ## below neighbor
        if (j < sg$ydim) {
          distances[pos, 3] <- pd(i, j, i, j + 1)
        }
        ## lower left
        if (j < sg$ydim && i > 1) {
          distances[pos, 4] <- pd(i, j, i - 1, j + 1)
        }
        ## left
        if (i > 1) {
          distances[pos, 5] <- distances[pos - 1, 1]
        }
        ## upper left
        if (i > 1 && j > 1) {
          distances[pos, 6] <- distances[pos - 1 - sg$xdim, 2]
        }
        ## above
        if (j > 1) {
          distances[pos, 7] <- distances[pos - sg$xdim, 3]
        }
        ## upper right
        if (j > 1 && i < sg$xdim) {
          distances[pos, 8] <- distances[pos + 1 - sg$xdim, 4]
        }
        pos <- pos + 1
      }
    }
  } else {
    ## column major
    distances <- matrix(NA, nrow = sg$size, ncol = 6)
    pos <- 1
    for (j in 1:sg$ydim) {
      for (i in 1:sg$xdim) {
        ## right
        if (i < sg$xdim) {
          distances[pos, 1] <- pd(i, j, i + 1, j)
        }
        if (j %% 2 == 1) {
          if (j < sg$ydim) {
            ## below right
            distances[pos, 2] <- pd(i, j, i, j + 1)
            ## below left
            if (i > 1) {
              distances[pos, 3] <- pd(i, j, i - 1, j + 1)
            }
          }
          if (j > 1) {
            ## upper right
            distances[pos, 6] <- distances[pos - sg$xdim, 3]
            ## upper left
            if (i > 1) {
              distances[pos, 5] <- distances[pos - sg$xdim - 1, 2]
            }
          }
        } else {
          if (j < sg$ydim) {
            ## below left
            distances[pos, 3] <- pd(i, j, i, j + 1)
            ## below right
            if (i < sg$xdim) {
              distances[pos, 2] <- pd(i, j, i + 1, j + 1)
            }
          }
          if (j > 1) {
            ## upper left
            distances[pos, 5] <- distances[pos - sg$xdim, 2]
            ## upper right
            if (i < sg$xdim) {
              distances[pos, 6] <- distances[pos - sg$xdim + 1, 3]
            }
          }
        }
        ## left
        if (i > 1) {
          distances[pos, 4] <- distances[pos - 1, 1]
        }
        pos <- pos + 1
      }
    }
  }
  distances
}

#' @rdname prototype_distances
#' @param x an object of class `"som_prototype_dist"`.
#' @param path whether to give the distances along the prior structure,
#'   the lengths of shortest paths between the units (see Details).
#' @export
as.matrix.som_prototype_dist <- function(x, ..., path = FALSE) {
    check_flag(path)
    if(!path) {
        return(NextMethod())
    }
    sg <- attr(x, "grid")
    pdist <- neighbour_distances(x)
    result <- matrix(NA,ncol=sg$size,nrow=sg$size)
    diag(result) <- 0
    if(sg$topology=="rectangular") {
        delta <- c(1,sg$xdim+1,sg$xdim,sg$xdim-1)
        delta <- c(delta,-delta)
        baseindex <- 1:sg$size
        for(d in 1:8) {
            tofill <- !is.na(pdist[,d])
            index <- baseindex[tofill]
            result[cbind(index,index+delta[d])]=pdist[tofill,d]
        }
    } else {
        delta <- c(1,sg$xdim,sg$xdim-1,-1,-sg$xdim-1,-sg$xdim)
        baseindex <- 1:sg$size
        ## easy part
        for(d in c(1,4)) {
            tofill <- !is.na(pdist[,d])
            index <- baseindex[tofill]
            result[cbind(index,index+delta[d])]=pdist[tofill,d]
        }
        ## slightly more complex
        for(d in c(2,3,5,6)) {
            dec <- rep(delta[d],sg$size)+rep(rep(c(0,1),each=sg$xdim),length.out=sg$size)
            tofill <- !is.na(pdist[,d])
            index <- baseindex[tofill]
            result[cbind(index,index+dec[index])]=pdist[tofill,d]
        }
    }
    cpp_shortest_paths(result)
}
