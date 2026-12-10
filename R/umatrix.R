#' @rdname protoDist
#' @noRd
#' @export
protoDist.som_numeric <- function(som,i,j,k,l,check=FALSE) {
    from <- som$prototypes[i+(j-1)*som$model$grid$xdim,]
    to <- som$prototypes[k+(l-1)*som$model$grid$xdim,]
    sqrt(sum((from-to)^2))
}

#' @rdname protoDist
#' @noRd
#' @export
protoDist.som_relational <- function(som,i,j,k,l,check=FALSE) {
    from <- i+(j-1)*som$model$grid$xdim
    to <- k+(l-1)*som$model$grid$xdim
    pre <- c(som$prototypes[from,]%*%som$cache$Dalpha[,to]-som$cache$nf[from]-som$cache$nf[to])
    if(check & pre < -sqrt(.Machine$double.eps)) {
        abort_negative_distance(pre,from,to,call=rlang::caller_env())
    } else {
        if(pre<0) {
            pre <- 0
        }
    }
    sqrt(pre)
}

#' @rdname protoDist
#' @noRd
#' @export
protoDist.som_kernel <- function(som,i,j,k,l,check=FALSE) {
    from <- i+(j-1)*som$model$grid$xdim
    to <- k+(l-1)*som$model$grid$xdim
    pre <- c(som$cache$pnorms[from]+som$cache$pnorms[to]-2*som$prototypes[from,]%*%som$cache$Kp[,to])
    if(check & pre < -sqrt(.Machine$double.eps)) {
        abort_negative_distance(pre,from,to,call=rlang::caller_env())
    } else {
        if(pre<0) {
            pre <- 0
        }
    }
    sqrt(pre)
}



#' Distances between the prototypes of neighbouring units
#'
#' `prototype.distances()` computes the distances between the prototypes of
#' the units of a fitted self-organising map that are direct neighbours in
#' the prior structure, the basis of the u-matrix ([umatrix()]) and of
#' Kaski and Lagus' error measure ([error.kaskilagus()]).
#'
#' The distances are Euclidean distances for a numerical map. For a
#' relational map, they are given by the relational formula, which can give
#' negative squared distances; for a kernel map, they are computed in the
#' feature space of the kernel, where negative squared distances can appear
#' when the kernel is not positive semi-definite. When `check` is `TRUE`, the
#' computation stops on non-negligible negative values; otherwise, they are
#' replaced by zero.
#'
#' The `as.matrix()` method turns the result into a square matrix of
#' distances between all the units. They are defined from the graph whose
#' nodes are the units, whose edges link direct neighbours and whose edge
#' lengths are the distances between their prototypes: with `extended =
#' TRUE` (default), the distance between two units is the length of the
#' shortest path between them in this graph (the distance used by
#' [error.kaskilagus()]); with `extended = FALSE`, the distances between
#' units that are not direct neighbours are `NA`. The `as.dist()` method
#' returns the extended distances as a `"dist"` object. **These are not the
#' distances between the prototypes in the data space**, which
#' [as.dist.som_numeric()] computes.
#'
#' @param som a fitted map, an object of class `"som_fit"`.
#' @param check whether the computation stops on non-negligible negative
#'   squared distances (see Details).
#' @param x an object of class `"sompdist"`.
#' @param extended whether the distances between units that are not direct
#'   neighbours are the lengths of shortest paths (`TRUE`) or `NA` (`FALSE`)
#'   (see Details).
#' @param FUN not used.
#' @param ... not used.
#' @returns `prototype.distances()` returns an object of class `"sompdist"`,
#'   a list with components
#'
#'   - `pdist`: a matrix with one row per unit and one column per possible
#'     neighbour (6 for a hexagonal grid, 8 for a rectangular one), holding
#'     the distances between the prototype of the unit and the prototypes of
#'     its neighbours (`NA` for the missing neighbours of units on the border
#'     of the grid);
#'   - `somgrid`: the prior structure of the map.
#'
#'   `as.matrix()` returns a square matrix and `as.dist()` an object of class
#'   `"dist"`.
#' @references Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps,
#'   in: C. von der Malsburg, W. von Seelen, J. Vorbrüggen and B. Sendhoff
#'   (eds.), *Proceedings of the International Conference on Artificial Neural
#'   Networks (ICANN'96, Bochum, Germany)*, vol. 1112 of Lecture Notes in
#'   Computer Science, Springer, pp. 809--814.
#' @seealso [distance.grid()] to turn the distances into a regularly sampled
#'   surface, [plot.sompdist()] and [umatrix()] to display them.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' som <- fit(som_model(som_grid(xdim = 8, ydim = 8, topology = "hex")), X)
#' pdist <- prototype.distances(som)
#'
#' # crude visualisation of the extended distances
#' image(as.matrix(pdist))
#' @export
prototype.distances <- function(som,check=FALSE) {
    sg <- som$model$grid
    if(sg$topology=="rectangular") {
        ## column major
        distances <- matrix(NA,nrow=sg$size,ncol=8)
        pos <- 1
        for(j in 1:sg$ydim) {
            for(i in 1:sg$xdim) {
                ## right
                if(i<sg$xdim) {
                    distances[pos,1] <- protoDist(som,i,j,i+1,j,check)
                }
                ## lower right
                if(j<sg$ydim & i<sg$xdim) {
                    distances[pos,2] <- protoDist(som,i,j,i+1,j+1,check)
                }
                ## below neighbor
                if(j<sg$ydim) {
                    distances[pos,3] <- protoDist(som,i,j,i,j+1,check)
                }
                ## lower left
                if(j<sg$ydim & i>1) {
                    distances[pos,4] <- protoDist(som,i,j,i-1,j+1,check)
                }
                ## left
                if(i>1) {
                    distances[pos,5] <- distances[pos-1,1]
                }
                ## upper left
                if(i>1 & j>1) {
                    distances[pos,6] <- distances[pos-1-sg$xdim,2]
                }
                ## above
                if(j>1) {
                    distances[pos,7] <- distances[pos-sg$xdim,3]
                }
                ## upper right
                if(j>1 & i<sg$xdim) {
                    distances[pos,8] <- distances[pos+1-sg$xdim,4]
                }
                pos <- pos + 1
            }
        }
    } else {
        ## column major
        distances <- matrix(NA,nrow=sg$size,ncol=6)
        pos <- 1
        for(j in 1:sg$ydim) {
            for(i in 1:sg$xdim) {
                ## right
                if(i<sg$xdim) {
                    distances[pos,1] <- protoDist(som,i,j,i+1,j,check)
                }
                if(j%%2==1) {
                    if(j<sg$ydim) {
                        ## below right
                        distances[pos,2] <- protoDist(som,i,j,i,j+1,check)
                        ## below left
                        if(i>1) {
                            distances[pos,3] <- protoDist(som,i,j,i-1,j+1,check)
                        }
                    }
                    if(j>1) {
                        ## upper right
                        distances[pos,6] <- distances[pos-sg$xdim,3]
                        ## upper left
                        if(i>1) {
                            distances[pos,5] <- distances[pos-sg$xdim-1,2]
                        }
                    }
                } else {
                    if(j<sg$ydim) {
                        ## below left
                        distances[pos,3] <- protoDist(som,i,j,i,j+1,check)
                        ## below right
                        if(i<sg$xdim) {
                            distances[pos,2] <- protoDist(som,i,j,i+1,j+1,check)
                        }
                    }
                    if(j>1) {
                        ## upper left
                        distances[pos,5] <- distances[pos-sg$xdim,2]
                        ## upper right
                        if(i<sg$xdim) {
                            distances[pos,6] <- distances[pos-sg$xdim+1,3]
                        }
                    }
                }
                ## left
                if(i>1) {
                    distances[pos,4] <- distances[pos-1,1]
                }
                pos <- pos + 1
            }
        }
    }
    res <- list(pdist=distances,somgrid=sg)
    class(res) <- "sompdist"
    res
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
#' @param sompdist the distances between the prototypes, an object of class
#'   `"sompdist"` returned by [prototype.distances()].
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
#' @seealso [plot.sompdist()] and [umatrix()] for simpler displays of the
#'   same distances.
#' @family graphical tools
#' @examples
#' X <- scale(iris[1:4])
#' som <- fit(som_model(som_grid(xdim = 10, ydim = 10, topology = "hex")), X)
#' pdist <- prototype.distances(som)
#'
#' # interpolate the surface and draw its contour lines
#' pdist.grid <- distance.grid(pdist, mode = "mean", nxo = 30, nyo = 30)
#' filled.contour(pdist.grid)
#' @export
distance.grid <- function(sompdist,mode=c("mean","full"),nxo,nyo,outer=FALSE) {
    pdist <- sompdist$pdist
    sg <- sompdist$somgrid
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
#'   `"sompdist"` returned by [prototype.distances()].
#' @param mode how the distances are displayed, `"mean"` or `"full"` (see
#'   Details).
#' @param ... additional arguments passed to [plot.som_grid()].
#' @returns `NULL`; the function is called for the plot it draws.
#' @references Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing
#'   feature maps for exploratory data analysis, in: *Proceedings of the
#'   International Neural Network Conference (INNC'90)*.
#' @seealso [umatrix()] for direct access to this display.
#' @family graphical tools
#' @examples
#' X <- scale(iris[1:4])
#' som <- fit(som_model(som_grid(xdim = 10, ydim = 10, topology = "hex")), X)
#' pdist <- prototype.distances(som)
#' plot(pdist)
#' plot(pdist, mode = "full")
#' @export
plot.sompdist <- function(x,mode=c("mean","full"),...) {
    args <- list(...)
    args$mode <- match.arg(mode)
    if(is.null(args$border)) {
        args$border <- NA
    }
    pdist <- x$pdist
    sg <- x$somgrid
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
    do.call("plot",c(list(x=plotsg,colorValues=values),args))
}

#' @rdname prototype.distances
#' @export
as.matrix.sompdist <- function(x, extended = TRUE,...) {
    sg <- x$somgrid
    pdist <- x$pdist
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
    if(extended) {
        result <- cpp_shortest_paths(result)
    }
    result
}

#' @rdname prototype.distances
#' @method as.dist sompdist
#' @export
as.dist.sompdist <- function(x,FUN=NULL) {
    as.dist(as.matrix(x,extended=TRUE))
}
