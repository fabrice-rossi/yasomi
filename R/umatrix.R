#' @export
protoDist.somnum <- function(som,i,j,k,l,check=FALSE) {
    from <- som$prototypes[i+(j-1)*som$somgrid$xdim,]
    to <- som$prototypes[k+(l-1)*som$somgrid$xdim,]
    sqrt(sum((from-to)^2))
}

#' @export
protoDist.relationalsom <- function(som,i,j,k,l,check=FALSE) {
    from <- i+(j-1)*som$somgrid$xdim
    to <- k+(l-1)*som$somgrid$xdim
    pre <- c(som$prototypes[from,]%*%som$Dalpha[,to]-som$nf[from]-som$nf[to])
    if(check & pre < -sqrt(.Machine$double.eps)) {
        stop(paste("Negative value",pre,"between prototypes",from,"and",to))
    } else {
        if(pre<0) {
            pre <- 0
        }
    }
    sqrt(pre)
}

#' @export
protoDist.kernelsom <- function(som,i,j,k,l,check=FALSE) {
    from <- i+(j-1)*som$somgrid$xdim
    to <- k+(l-1)*som$somgrid$xdim
    pre <- c(som$pnorms[from]+som$pnorms[to]-2*som$prototypes[from,]%*%som$Kp[,to])
    if(check & pre < -sqrt(.Machine$double.eps)) {
        stop(paste("Negative value",pre,"between prototypes",from,"and",to))
    } else {
        if(pre<0) {
            pre <- 0
        }
    }
    sqrt(pre)
}



#' Compute distances between neighbouring prototypes in a fitted
#' Self-Organising Map
#' 
#' Compute the distances between the prototypes of a fitted Self-Organising Map
#' (SOM) for neighbouring units in the prior structure.
#' 
#' The `as.matrix` method can be used to convert a distance matrix (an
#' object of class`"sompdist"`) into a classical distance matrix as
#' obtained via the `as.matrix` applied to objects of class `"dist"`
#' (see [stats::dist()]). **However**, the distance matrix obtained
#' this way **is not** the matrix of the Euclidean distances between the
#' prototypes of the SOM: only the distances between direct neighbours in the
#' grid are considered (see [as.dist.somnum()],
#' [as.dist.relationalsom()] and [as.dist.kernelsom()] for
#' all pairwise distances between prototypes). There are used as edge lengths
#' (or weights) for an undirected graph whose nodes are the units and which has
#' edges only between direct neighbours. If the `as.matrix` method is
#' called with `extended=TRUE` (the default value), then this graph is
#' used to define a distance between any pair of nodes in the grid as the
#' length of the shortest path between the considered node (this is the unit
#' distance used in [error.kaskilagus()]). If the method is used with
#' `extended=FALSE`, then the missing distances (i.e. between non direct
#' neighbours) are unknown (value `NA`).
#' 
#' If the `som` is a relational SOM, the "distances" between prototypes
#' are computed via the relational extension which can lead under some
#' circumstances to negative values. If the `check` parameter is set to
#' `TRUE`, the code will stop in this circumstance. This should never
#' happen in the case of the kernel SOM. However, no effort is made to verify
#' that the kernel matrix is non negative and therefore, negative values can
#' also be found in this case. As in the relational case, a `TRUE` value
#' for `check` asks to the code to stop in case of negative values.
#' 
#' The `as.dist` method can be used to convert a distance matrix (an
#' object of class `"sompdist"`) into an object of class `"dist"`.
#' The extension procedure described above is always used.
#' 
#' Visualisation of the obtained distance matrix can be done directly with the
#' [plot.sompdist()] method or indirectly via the
#' [distance.grid()] function.
#' 
#' @param som an object of class `"som"`
#' @param check logical, with default to `FALSE`. If `TRUE`, the
#' underlying prototype distance calculation function will stop if it
#' encounters non negligible negative values (see details).
#' @param x an object of class `"sompdist"`
#' @param extended logical. If `TRUE` the distance matrix or object build
#' from neighbouring prototypes is extended to cover all pairs of prototypes
#' via a graph based approach (see below for details). If `FALSE` only
#' neighbouring prototypes are considered
#' @param \dots not used
#' @param FUN not used
#' @return `prototype.distances` returns an object of
#' class`"sompdist"`, a list with components: \item{pdist}{a matrix
#' containing the distances between prototypes. It has one row for each
#' prototype and 6 or 8 columns, depending on the topology of the prior
#' structure (6 for a hexagonal grid and 8 for a rectangular one). When a
#' prototype has not the maximum number of neighbours because of its position
#' in the grid, the corresponding entries are encoded with `NA`. }
#' \item{somgrid}{an object of class `"som_grid"`, the prior structure
#' used for fitting the `som` object} `as.matrix` returns a square
#' matrix and `as.dist` an object of class `"dist"`.
#' @note This function applies to standard numerical Self-Organising Map but
#' also to relational SOM. In the first case, the distances between prototypes
#' is the standard Euclidean distance. In the second case, the distance is
#' obtained via the relational formula which can lead to negative values. When
#' such values are obtained, they are replaced by zeros and a warning is
#' generated.
#' @author Fabrice Rossi
#' @seealso See [distance.grid()] for converting the prototypes
#' distances into a grid of values that can be easily displayed,
#' [plot.sompdist()] and [umatrix()] for simple
#' visualisations of those distances and [error.kaskilagus()] for an
#' error measure based on prototypes distances. See
#' [as.dist.somnum()] for all pairwise distances between prototypes.
#' @references Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps,
#' in: C. von der Malsburg, W. von Seelen, J. Vorbrüggen, B. Sendhoff (eds.),
#' Proceedings of International Conference on Artificial Neural Networks
#' (ICANN'96, Bochum, Germany), vol. 1112 of Lecture Notes in Computer Science,
#' Springer, pp. 809--814.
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
#' # compute the distance
#' pdist <- prototype.distances(som)
#' 
#' # crude visualisation
#' image(as.matrix(pdist))
#' 
#' @export
prototype.distances <- function(som,check=FALSE) {
    sg <- som$somgrid
    if(sg$topo=="rectangular") {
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

choose.depth <- function(size) {
    if(size>40) {
        ceiling(log(size/10,base=4))
    } else {
        1
    }
}



#' Build a surface that represents prototype distances in a fitted
#' Self-Organising Map
#' 
#' Build a regularly sampled surface that represents the distances between
#' prototypes of a fitted Self-Organising Map that are direct neighbours in the
#' prior structure. The surface is generated via the U-matrix principle.
#' 
#' There are two modes for generating the surface, `"mean"` and
#' `"full"`. In the `"mean"` mode, the function first computes the
#' mean distance between each prototype and all of its neighbours in the prior
#' structure. Each value is associated to the position of the prototype in the
#' two dimensional prior structure. In the `"full"` mode, individual
#' distances between neighbouring prototypes are used. Each value is associated
#' to the middle of the segment that links the positions of corresponding
#' prototypes in the prior structure.
#' 
#' Both prior topologies need some specific rules: \describe{
#' \item{list("\"rectangular\"")}{expect for those on the border, each
#' prototype has eight neighbours. Segments linking diagonal neighbours of
#' horizontal or vertical neighbours intersect in their middle. As a
#' consequence, each corresponding intersection is used by two prototype pairs:
#' the associated value is the mean of the distances between the involved
#' prototypes. In other terms, only horizontal and vertical neighbours have
#' exact distances mapped on the surface.}
#' \item{list("\"hexagonal\"")}{hexagonal prior structures are not grids. The
#' function must therefore interpolate the exact surface to evaluate it on a
#' regular grid.} }
#' 
#' When `nxo` and/or `nyo` is specified, the function first computes
#' the original surface and then generates an interpolated surface that is
#' evaluated on a regular grid with `nxo` vertical lines and `nyo`
#' horizontal lines (when one of the value is missing, it is generated from the
#' underlying `somgrid`). The interpolation method is based on Radial
#' Basis Function and on a decomposition of the point set to avoid inverting
#' large linear system. This a simplified version of the algorithm given in the
#' Pouderoux et al. article cited in the References section.
#' 
#' The result of the function uses the conventions of standard surface plotting
#' functions such as [persp()], [contour()],
#' [filled.contour()], etc.
#' 
#' @param sompdist an object of class `"sompdist"` generated by
#' [prototype.distances()]
#' @param mode specifies what distances are taken into account to generate the
#' surface (see Details)
#' @param nxo horizontal resolution of the generated surface
#' @param nyo vertical resolution of the generated surface
#' @param outer specifies whether generated surface is slightly extended by
#' extrapolation outside of the boundaries of the prior structure or not (the
#' default case)
#' @return a list with components \item{x}{locations of vertical lines of the
#' grid} \item{y}{locations of horizontal lines of the grid} \item{z}{the value
#' of the surface at the nodes of the grid}
#' @author Fabrice Rossi
#' @seealso See [prototype.distances()] for computing the distances.
#' See [plot.sompdist()] and [umatrix()] for a simpler
#' visualisation of the same data.
#' @references Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing
#' feature maps for exploratory data analysis, in: Proceedings of International
#' Neural Network Conference (INNC'90).
#' 
#' Pouderoux, J., Tobor, I., Gonzato, J.C. and Guitton, P. (2004) Adaptive
#' hierarchical RBF interpolation for creating smooth digital elevation models,
#' in: Proceedings of the Twelfth ACM International Symposium on Advances in
#' Geographical Information System 2004, page 232--240.
#' @keywords cluster
#' @examples
#' 
#' data(iris)
#' # scaling
#' data <- scale(iris[1:4])
#' 
#' # a large hexagonal grid
#' sg <- somgrid(xdim=15,ydim=15,topo="hex")
#' 
#' # fit the SOM
#' som <- batchsom(data,sg)
#' 
#' # compute prototype distances
#' pdist <- prototype.distances(som)
#' 
#' # display them via interpolation
#' pdist.grid <- distance.grid(pdist,mode="mean",nxo=30,nyo=30)
#' 
#' # and contour lines
#' filled.contour(pdist.grid)
#' 
#' @export
distance.grid <- function(sompdist,mode=c("mean","full"),nxo,nyo,outer=FALSE) {
    pdist <- sompdist$pdist
    sg <- sompdist$somgrid
    mode <- match.arg(mode)
    means <- rowMeans(pdist,na.rm=T)
    if(sg$topo=="rectangular") {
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



#' Plot distances between prototypes of a fitted Self-Organising Map
#' 
#' Provide a u-matrix like visual representation of the distances between
#' prototypes of neighbouring units of a fitted Self-Organising Map.
#' 
#' This function provides a simple U-matrix like visualisation method for the
#' distances between prototypes of direct neighbouring units of a fitted SOM.
#' The main idea is to use colour coding of the cells of the prior structure to
#' represent those distances. There are two modes for generating the picture:
#' \describe{ \item{list("\"mean\"")}{in this mode, the visualisation grid is
#' identical to the grid used as the prior structure. Each cell (rectangular or
#' hexagonal, depending on the grid type) is filled with a colour chosen to
#' represent the average distance between the corresponding prototype and the
#' prototypes of its neighbour units in the prior structure.}
#' \item{list("\"full\"")}{in this mode, the function uses a grid approximately
#' four time as large as the original one. The visualisation is based on the
#' insertion of additional fake units between each unit and its direct
#' neighbours in the original grid. As in the `"mean"` mode, each original
#' unit displays via its colour the average of the distances between its
#' prototype and the neighbouring one. In addition, fake units display (again
#' with a colour code) the actual distance between a prototype and its
#' neighbour. In the case of an hexagonal grid, this can be done exactly. In
#' the case of a rectangular grid, only horizontal and vertical neighbours can
#' be represented exactly. Units added in diagonal are shared between two pair
#' of prototypes and represent therefore the mean of the two corresponding
#' distances (see also [distance.grid()] for a similar solution to
#' the same problem).} } The additional parameters given to the function can be
#' used to control the underlying [plot.som_grid()] function, e.g. to
#' change the default colour palette ([heat.colors()]).
#' 
#' @param x an object of class `"sompdist"` obtained via
#' [prototype.distances()]
#' @param mode specifies how distances are aggregated for display (see below
#' for details)
#' @param \dots additional parameters transmitted to the low level plot
#' function [plot.som_grid()]
#' @author Fabrice Rossi
#' @seealso See [prototype.distances()] to get the distance
#' structure, [umatrix()] for direct access to this type of display
#' and [distance.grid()] for possibly smoother plots.
#' @references Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing
#' feature maps for exploratory data analysis, in: Proceedings of International
#' Neural Network Conference (INNC'90).
#' @keywords cluster hplot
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
#' st <- som.tune(data,sg,som.tunecontrol(sg,criterion=error.kaskilagus))
#' som <- st$best.som
#' 
#' # compute the distance
#' pdist <- prototype.distances(som)
#' 
#' # simple mean based umatrix
#' plot(pdist)
#' 
#' # more complete display
#' plot(pdist,mode="full")
#' 
#' 
#' 
#' @export
plot.sompdist <- function(x,mode=c("mean","full"),...) {
    args <- list(...)
    args$mode <- match.arg(mode)
    if(is.null(args$border)) {
        args$border <- NA
    }
    pdist <- x$pdist
    sg <- x$somgrid
    if(sg$topo=="rectangular") {
        basevalues <- distance.grid(x,mode=args$mode)$z
        if(args$mode=="full") {
            plotsg <- somgrid(xdim=2*sg$xdim-1,ydim=2*sg$ydim-1,
                              topo="rectangular",with.dist=FALSE)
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
            plotsg <- somgrid(2*sg$xdim,2*sg$ydim-1,topo="hexa",
                              with.dist=FALSE)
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
    if(sg$topo=="rectangular") {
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
        paths <- allShortestPaths(result)
        result <- paths$length
    }
    result
}

#' @rdname prototype.distances
#' @method as.dist sompdist
#' @export
as.dist.sompdist <- function(x,FUN=NULL) {
    as.dist(as.matrix(x,extended=TRUE))
}
