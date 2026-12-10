#' Distances between the prototypes of a self-organising map
#'
#' `prototype_distances()` computes the distances between all the prototypes
#' of a fitted self-organising map, in the data space. They are the basis of
#' the u-matrix ([u_matrix()], [distance.grid()]) and of Kaski and Lagus'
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
#' @seealso [distance.grid()] to turn the distances between neighbouring
#'   units into a regularly sampled surface, [plot.som_prototype_dist()] and
#'   [u_matrix()] to display them.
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
#' proto_sam <- MASS::sammon(pd)
#' plot(proto_sam$points)
#'
#' # overlay the prior structure
#' lines(grid2lines(map, proto_sam$points))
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

#' Subdivision depth of the interpolation of a surface
#'
#' @param size the number of points to interpolate.
#' @returns The depth used by `terrainInterp()`, 1 up to 40 points, then
#'   about \eqn{\log_4(size / 10)}{log4(size / 10)}, so that the boxes hold
#'   about ten points each.
#' @noRd
choose.depth <- function(size) {
    if(size>40) {
        ceiling(log(size/10,base=4))
    } else {
        1
    }
}



#' Surface of the distances between the prototypes of a self-organising map
#'
#' `distance.grid()` builds a regularly sampled surface representing the
#' distances between the prototypes of neighbouring units of a fitted
#' self-organising map, following the u-matrix principle (Ultsch and Siemon,
#' 1990).
#'
#' In the `"mean"` mode, the value associated with the position of each unit
#' in the prior structure is the mean distance between its prototype and the
#' prototypes of its neighbours. In the `"full"` mode, the distance between
#' the prototypes of two neighbouring units is associated with the middle of
#' the segment joining the two units.
#'
#' In a rectangular grid, the units that are not on the border have eight
#' neighbours: the segments joining diagonal neighbours cross in their
#' middle, which is therefore shared by two pairs of units and gets the mean
#' of their distances (only horizontal and vertical neighbours have exact
#' distances on the surface). Hexagonal grids are not regular grids: the
#' surface is interpolated to evaluate it on a regular grid.
#'
#' When `nxo` or `nyo` is given, the surface is interpolated on a regular
#' grid with `nxo` vertical lines and `nyo` horizontal lines (the missing
#' one is derived from the prior structure). The interpolation uses radial
#' basis functions on a decomposition of the set of points, which avoids
#' solving large linear systems: this is a simplified version of the
#' algorithm of Pouderoux et al. (2004).
#'
#' The result follows the conventions of the surface plotting functions such
#' as [graphics::persp()], [graphics::contour()] and
#' [graphics::filled.contour()].
#'
#' @param x the distances between the prototypes, an object of class
#'   `"som_prototype_dist"` returned by [prototype_distances()].
#' @param mode the distances used to build the surface, `"mean"` or `"full"`
#'   (see Details).
#' @param nxo,nyo the horizontal and vertical resolutions of the
#'   interpolated surface (see Details).
#' @param outer whether the surface is slightly extended outside the
#'   boundaries of the prior structure by extrapolation (default `FALSE`).
#' @returns A list with components
#'
#'   - `x`: the positions of the vertical lines of the grid;
#'   - `y`: the positions of the horizontal lines of the grid;
#'   - `z`: the values of the surface at the nodes of the grid.
#' @references Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing
#'   feature maps for exploratory data analysis, in: *Proceedings of the
#'   International Neural Network Conference (INNC'90)*.
#'
#'   Pouderoux, J., Tobor, I., Gonzato, J.-C. and Guitton, P. (2004) Adaptive
#'   hierarchical RBF interpolation for creating smooth digital elevation
#'   models, in: *Proceedings of the Twelfth ACM International Symposium on
#'   Advances in Geographical Information Systems 2004*, pp. 232--240.
#' @seealso [plot.som_prototype_dist()] and [u_matrix()] for simpler displays of the
#'   same distances.
#' @family graphical tools
#' @examples
#' X <- scale(iris[1:4])
#' som <- fit(som_model(som_grid(xdim = 10, ydim = 10, topology = "hex")), X)
#' pdist <- prototype_distances(som)
#'
#' # interpolate the surface and draw its contour lines
#' pdist.grid <- distance.grid(pdist, mode = "mean", nxo = 30, nyo = 30)
#' filled.contour(pdist.grid)
#' @export
distance.grid <- function(x,mode=c("mean","full"),nxo,nyo,outer=FALSE) {
    check_prototype_dist(x)
    pdist <- neighbour_distances(x)
    sg <- attr(x, "grid")
    mode <- match.arg(mode)
    means <- rowMeans(pdist,na.rm=T)
    if(sg$topology=="rectangular") {
        if(mode=="mean") {
            reorder <-
                rep(1:sg$xdim,sg$ydim)+rep((sg$ydim-1):0,each=sg$xdim)*sg$xdim
            distances <- matrix(means[reorder],ncol=sg$ydim)
            x <- seq(from=1,by=1,length.out=sg$xdim)
            y <- seq(from=1,by=1,length.out=sg$ydim)
            radius <- 1.1
        } else {
            distances <- rep(NA,(2*sg$xdim-1)*(2*sg$ydim-1))
            pindex <- 1:sg$size
            ## first fill mean values
            vshift <- rep(seq(from=(2*sg$xdim-1)*(2*sg$ydim-2),
                              by=-2*(2*sg$xdim-1),length.out=sg$ydim),
                          each=sg$xdim)
            index.means <-
                rep(seq(1,by=2,length.out=sg$xdim),sg$ydim) + vshift
            distances[index.means] <- means
            ## then horizontal values
            vshift <- rep(seq(from=(2*sg$xdim-1)*(2*sg$ydim-2),
                              by=-2*(2*sg$xdim-1),length.out=sg$ydim),
                          each=sg$xdim-1)
            index.h <- rep(seq(2,by=2,length.out=sg$xdim-1),sg$ydim) + vshift
            distances[index.h] <-
                pdist[pindex[-seq(sg$xdim,by=sg$xdim,length.out=sg$ydim)],1]
            ## then vertical values
            vshift <- rep(seq(from=(2*sg$xdim-1)*(2*sg$ydim-3),
                              by=-2*(2*sg$xdim-1),length.out=sg$ydim-1),
                          each=sg$xdim)
            index.v <- rep(seq(1,by=2,length.out=sg$xdim),sg$ydim-1) + vshift
            distances[index.v] <- pdist[1:(sg$xdim*(sg$ydim-1)),3]
            ## then diagonal values
            vshift <- rep(seq(from=(2*sg$xdim-1)*(2*sg$ydim-3),
                              by=-2*(2*sg$xdim-1),length.out=sg$ydim-1),
                          each=sg$xdim-1)
            index.d <- rep(seq(2,by=2,length.out=sg$xdim-1),sg$ydim-1) + vshift
            pindex <- 1:(sg$xdim*(sg$ydim-1))
            distances[index.d] <- 0.5*(
                pdist[pindex[-seq(sg$xdim,by=sg$xdim,length.out=sg$ydim-1)],2]+
                    pdist[pindex[-seq(1,by=sg$xdim,length.out=sg$ydim-1)],4])
            distances <- matrix(distances,ncol=2*sg$ydim-1)
            x <- seq(from=1,to=sg$xdim,length.out=2*sg$xdim-1)
            y <- seq(from=1,to=sg$ydim,length.out=2*sg$ydim-1)
            radius <- 0.6
        }
        if(outer || !missing(nxo) || !missing(nyo)) {
            ## interpolation asked
            if(missing(nxo)) {
                xo <- x
            } else {
                xo <- seq(from=1,to=max(x),length.out=nxo)
            }
            if(missing(nyo)) {
                yo <- y
            } else {
                yo <- seq(from=1,to=max(y),length.out=nyo)
            }
            if(outer) {
                xo <- c(min(xo)-0.5,xo,max(xo)+0.5)
                yo <- c(min(yo)-0.5,yo,max(yo)+0.5)
            }
            depth <- choose.depth(nrow(distances))
            model <- terrainInterp(expand.grid(x,y),distances,depth,radius)
            distances <- matrix(predict(model,expand.grid(xo,yo)),
                                ncol=length(yo),nrow=length(xo))
            list(x=xo,y=yo,z=distances)
        } else {
            list(x=x,y=y,z=distances)
        }
    } else {
        ## interpolation is mandatory here
        if(mode=="mean") {
            depth <- choose.depth(sg$size)
            model <- terrainInterp(sg$pts,means,depth,1)
            if(missing(nxo)) {
                nxo <- 2*sg$xdim+1
            }
            if(missing(nyo)) {
                nyo <- 2*sg$ydim+1
            }
            distances <- means
            grid <- sg$pts
            radius <- 1.1
        } else {
            distances <- rep(NA,sg$size+(sg$xdim-1)*sg$ydim+
                             sg$xdim*(sg$ydim-1)+(sg$xdim-1)*(sg$ydim-1))
            grid <- matrix(NA,ncol=2,nrow=length(distances))
            ## first means
            grid[1:sg$size,] <- sg$pts
            distances[1:sg$size] <- means
            shift <- sg$size+1
            ## then right neighbors
            with.rn <- rep(1:(sg$xdim-1),sg$ydim)+
                rep((0:(sg$ydim-1))*sg$xdim,each=sg$xdim-1)
            indices <- shift:(shift+length(with.rn)-1)
            distances[indices] <- pdist[with.rn,1]
            grid[indices,] <- 0.5*(sg$pts[with.rn,]+sg$pts[with.rn+1,])
            shift <- max(indices)+1
            ## then vertical line (fixed x)
            thelines <- seq(from=1,by=sg$xdim,length.out=sg$ydim-1)+
                rep(0:(sg$xdim-1),each=sg$ydim-1)
            component <- rep(rep(2:3,length=sg$ydim-1),sg$xdim)
            indices <- shift:(shift+length(thelines)-1)
            distances[indices] <- pdist[cbind(thelines,component)]
            grid[indices,] <- 0.5*(sg$pts[thelines,]+sg$pts[thelines+sg$xdim,])
            shift <- max(indices)+1
            ## then remaining vertical lines (jagged x)
            otherlines <- (thelines+rep(1:0,length=length(thelines)))[1:(length(thelines)-sg$ydim+1)]
            component <- rep(rep(3:2,length=sg$ydim-1),sg$xdim-1)
            indices <- shift:(shift+length(otherlines)-1)
            distances[indices] <- pdist[cbind(otherlines,component)]
            grid[indices,] <- 0.5*(sg$pts[otherlines,]+
                                   sg$pts[otherlines+sg$xdim+
                                          rep(rep(c(-1,1),length.out=sg$ydim-1),times=sg$xdim-1),])
            if(missing(nxo)) {
                nxo <- 4*sg$xdim+1
            }
            if(missing(nyo)) {
                nyo <- 4*sg$ydim+1
            }
            radius <- 0.6
        }
        depth <- choose.depth(length(distances))
        model <- terrainInterp(grid,distances,depth,radius)
        xlim <- range(sg$pts[,1])
        ylim <- range(sg$pts[,2])
        x <- seq(xlim[1],xlim[2],length.out=nxo)
        y <- seq(ylim[1],ylim[2],length.out=nyo)
        if(outer) {
            x <- c(min(x)-0.5,x,max(x)+0.5)
            y <- c(min(y)-0.5,y,max(y)+0.5)
        }
        interpDist <- matrix(predict(model,expand.grid(x,y)),ncol=length(y))
        list(x=x,y=y,z=interpDist)
    }
}



#' Plot the distances between the prototypes of a self-organising map
#'
#' Draws a u-matrix-like representation of the distances between the
#' prototypes of neighbouring units of a fitted self-organising map (Ultsch
#' and Siemon, 1990): the cells of the prior structure are coloured
#' according to these distances.
#'
#' There are two modes:
#'
#' - `"mean"` (default): the cells are those of the prior structure, each
#'   coloured according to the mean distance between the prototype of its
#'   unit and the prototypes of its neighbours.
#' - `"full"`: the grid is about four times larger than the prior structure,
#'   with additional cells between each unit and its direct neighbours. The
#'   cells of the units are coloured as in the `"mean"` mode, and the
#'   additional cells according to the distance between the prototypes of
#'   the two units they join. This is exact for hexagonal grids; in
#'   rectangular grids, only horizontal and vertical neighbours have exact
#'   distances, a diagonal cell being shared by two pairs of units and
#'   coloured according to the mean of their distances (see also
#'   [distance.grid()]).
#'
#' The additional arguments are passed to [plot.som_grid()], e.g. to change
#' the colour palette ([grDevices::heat.colors()] by default).
#'
#' @param x the distances between the prototypes, an object of class
#'   `"som_prototype_dist"` returned by [prototype_distances()].
#' @param mode how the distances are displayed, `"mean"` or `"full"` (see
#'   Details).
#' @param ... additional arguments passed to [plot.som_grid()].
#' @returns `NULL`; the function is called for the plot it draws.
#' @references Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing
#'   feature maps for exploratory data analysis, in: *Proceedings of the
#'   International Neural Network Conference (INNC'90)*.
#' @seealso [u_matrix()] for direct access to this display.
#' @family graphical tools
#' @examples
#' X <- scale(iris[1:4])
#' som <- fit(som_model(som_grid(xdim = 10, ydim = 10, topology = "hex")), X)
#' pdist <- prototype_distances(som)
#' plot(pdist)
#' plot(pdist, mode = "full")
#' @export
plot.som_prototype_dist <- function(x,mode=c("mean","full"),...) {
    args <- list(...)
    args$mode <- match.arg(mode)
    if(is.null(args$border)) {
        args$border <- NA
    }
    pdist <- neighbour_distances(x)
    sg <- attr(x, "grid")
    if(sg$topology=="rectangular") {
        basevalues <- distance.grid(x,mode=args$mode)$z
        if(args$mode=="full") {
            plotsg <- grid_layout(2*sg$xdim-1,2*sg$ydim-1,"rectangular",
                                  with_dist=FALSE)
        } else {
            plotsg <- sg
        }
        values <- basevalues[cbind(rep(1:plotsg$xdim,plotsg$ydim),
                                   rep(plotsg$ydim:1,each=plotsg$xdim))]
    } else {
        if(args$mode=="mean") {
            values <- rowMeans(pdist,na.rm=T)
            plotsg <- sg
        } else {
            values <- rep(NA,2*sg$xdim*(2*sg$ydim-1))
            pindex <- 1:sg$size
            ## first fill mean values
            vshift <- seq(1,by=4*sg$xdim,length=sg$ydim)+
                rep(c(-1,0),length=sg$ydim)
            index.means <- rep(seq(1,by=2,length=sg$xdim),sg$ydim)+
                rep(vshift,each=sg$xdim)
            values[index.means] <- rowMeans(pdist,na.rm=T)
            ## then horizontal values
            index.h <- rep(seq(1,by=2,length=sg$xdim-1),sg$ydim)+
                rep(vshift,each=sg$xdim-1)+1
            values[index.h] <-
                pdist[pindex[-seq(sg$xdim,by=sg$xdim,length.out=sg$ydim)],1]
            if(sg$ydim>1) {
                ## then below right values
                vshift <- seq(2*sg$xdim,by=4*sg$xdim,length=sg$ydim-1) +
                    rep(c(0,1),length=sg$ydim-1)
                index.br <- rep(seq(1,by=2,length=sg$xdim),sg$ydim-1) +
                    rep(vshift,each=sg$xdim)
                index.br <- index.br[-seq(2*sg$xdim,by=2*sg$xdim,length=sg$ydim%/%2)]
                values[index.br] <- pdist[!is.na(pdist[,2]),2]
                ## then below left values
                vshift <- seq(2*sg$xdim,by=4*sg$xdim,length=sg$ydim-1) +
                    rep(c(1,0),length=sg$ydim-1)
                index.bl <- rep(seq(1,by=2,length=sg$xdim),sg$ydim-1) +
                    rep(vshift,each=sg$xdim)
                index.bl <- index.bl[-seq(sg$xdim,by=2*sg$xdim,length=sg$ydim%/%2)]
                values[index.bl] <- pdist[!is.na(pdist[,3]),3]

            }
            plotsg <- grid_layout(2*sg$xdim,2*sg$ydim-1,"hexagonal",
                                  with_dist=FALSE)
        }
    }
    args$mode <- NULL
    do.call("plot",c(list(x=plotsg,colour_values=values),args))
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
