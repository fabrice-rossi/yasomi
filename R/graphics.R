#' Self-Organising Map grid
#' 
#' Build a matrix that can be used to plot the direct neighbourhood
#' relationship in the prior structure of a Self-Organising Map.
#' 
#' `grid2lines` returns a transformed version of the coordinate matrix
#' `prototypes` (or of the prototypes of a the fitted Self-Organising Map
#' `som`).  It can be used with, e.g., [lines()] to draw edges
#' between prototypes that are direct neighbours in the prior structure
#' (`NA` values are inserted to prevent draw edges between unconnected
#' prototypes).
#' 
#' @param som an object of class `"som"`
#' @param prototypes the coordinates of the objects to link in the result
#' matrix (if missing, the coordinates of the prototypes of the `som` are
#' used).
#' @return a matrix with the same number of columns as the original dataset
#' used by the `som` object.
#' @author Fabrice Rossi
#' @keywords cluster dplot
#' @examples
#' 
#' X <- cbind(rnorm(500),rnorm(500))
#' 
#' sg <- somgrid(xdim=7,ydim=7,topo="rect")
#' 
#' som <- batchsom(X,sg)
#' 
#' # display the data, the som's prototypes and the prior structure
#' plot(X,pch="+",col="red")
#' lines(grid2lines(som),type="b",pch=20)
#' 
#' @export
grid2lines <- function(som,prototypes) {
    if(missing(prototypes)) {
        if(!inherits(som,"somnum")) {
            warning("'som' is not a standard numerical SOM, results might be meaningless")
        }
        prototypes <- som$prototypes
    } else {
        if(nrow(prototypes)!=som$somgrid$size) {
            stop("the grid size is different from the number of prototypes")
        }
    }

    if(som$somgrid$xdim==1 || som$somgrid$ydim==1) {
        result <- prototypes
    } else {
        if(som$somgrid$topo=="rectangular") {
            result=matrix(NA,
            ncol=ncol(prototypes),
            nrow=(som$somgrid$xdim+1)*(som$somgrid$ydim)+(som$somgrid$xdim)*(som$somgrid$ydim+1))
        } else {
            result=matrix(NA,
            ncol=ncol(prototypes),
            nrow=(som$somgrid$xdim+1)*(som$somgrid$ydim)+(som$somgrid$xdim)*(som$somgrid$ydim+1)+(som$somgrid$xdim-1)*(som$somgrid$ydim+1))
        }
        ## first "horizontal" lines
        shift <- (som$somgrid$xdim+1)*som$somgrid$ydim
        targetpos <- 1:(shift-1)
        targetpos <- targetpos[-(seq(from=som$somgrid$xdim+1,to=length(targetpos),by=som$somgrid$xdim+1))]
        result[targetpos,] <- prototypes
        ## then "vertical" lines
        targetpos <- (shift+2):(shift+som$somgrid$xdim*(som$somgrid$ydim+1)+1)
        shift <- targetpos[length(targetpos)]
        targetpos <- targetpos[-(seq(from=som$somgrid$ydim+1,to=length(targetpos),by=som$somgrid$ydim+1))]
        result[targetpos,] <- prototypes[seq(from=1,by=som$somgrid$xdim,length.out=som$somgrid$ydim)+rep(0:(som$somgrid$xdim-1),each=som$somgrid$ydim),]
        ## other "vertical" lines in hexagonal grids
        if(som$somgrid$topo=="hexagonal") {
            targetpos <- (shift+1):(shift+(som$somgrid$xdim-1)*(som$somgrid$ydim+1))
            targetpos <- targetpos[-(seq(from=som$somgrid$ydim+1,to=length(targetpos),by=som$somgrid$ydim+1))]
            result[targetpos,] <- prototypes[seq(from=2,by=som$somgrid$xdim,length.out=som$somgrid$ydim)+(rep(c(0,-1),length.out=som$somgrid$ydim)+rep(0:(som$somgrid$xdim-2),each=som$somgrid$ydim)),]
        }
    }
    result
}



#' Component Planes
#' 
#' Plot a component plane for a Self-Organising Map.  The prior structure is
#' represented by a regular grid of hexagons or squares which are colored
#' according to the value of the chosen coordinate of the associated prototype.
#' 
#' 
#' @param som an object of class `"somnum"`
#' @param dim the coordinate to display
#' @param \dots additional parameters transmitted to the low level plot
#' function [plot.som_grid()]
#' @author Fabrice Rossi
#' @seealso [plot.som_grid()]
#' @references Vesanto, J. (2002) *Data Exploration Process Based on the
#' Self--Organizing Map*, PhD thesis, Helsinki University of Technology, Espoo
#' (Finland), Acta Polytechnica Scandinavica, Mathematics and Computing Series
#' No.  115.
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
#' # choose a good SOM
#' som <- som.tune(data,sg)$best.som
#' 
#' # display the component planes
#' spar <- par(mfrow=c(2,2))
#' for(i in 1:ncol(data)) {
#'     componentPlane(som,i)
#' }
#' par(spar)
#' 
#' @export
componentPlane <- function(som,dim=1,...) {
    if(!inherits(som,"somnum")) {
        stop("'som' is not a standard numerical SOM")
    }
    args <- list(...)
    if(is.null(args$main)) {
        main <- as.character(dim)
        if(!is.null(colnames(som$prototypes))[1]) {
            main <- colnames(som$prototypes)[dim]
        }
        args$main <- main
    }
    do.call("plot",c(list(x=som$somgrid,colorValues=som$prototypes[,dim],border=NA),args))
}



#' Clustering Hit Map
#' 
#' Plot a hit map for the clustering performed by a Self-Organising Map. The
#' prior structure is represented by a regular grid of hexagons or squares.
#' The surface of each element is proportional to the square root of the number
#' of observations assigned to the corresponding unit in the SOM.
#' 
#' 
#' @param som an object of class `"som"`
#' @param border the color to draw the border.  The default, `NA`, omits
#' border. Use `border = NULL` to use `par("fg")`. See also
#' [polygon()] and [rect()]
#' @param with.grid logical. If `TRUE`, the hit map includes two cells for
#' each unit: an enclosing cell of standard size (see
#' [plot.som_grid()]) and an internal cell whose surface size encodes
#' the cluster size. If `FALSE`, the internal cell only is drawn
#' @param \dots additional parameters transmitted to the low level plot
#' function [plot.som_grid()]
#' @author Fabrice Rossi
#' @seealso [plot.som_grid()]
#' @references Vesanto, J. (2002) *Data Exploration Process Based on the
#' Self--Organizing Map*, PhD thesis, Helsinki University of Technology, Espoo
#' (Finland), Acta Polytechnica Scandinavica, Mathematics and Computing Series
#' No.  115.
#' @keywords cluster hplot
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
#' # display the hit map
#' hitMap(som)
#' 
#' # with another color and borders with default color
#' hitMap(som,col="blue",border=NULL)
#' 
#' 
#' @export
hitMap <- function(som,border=NA,with.grid=TRUE,...) {
    args <- list(...)
    if(is.null(args$col)) {
        args$col <- "red"
    }
    if(with.grid) {
        add <- !is.null(args$add) && args$add
        plot(som$somgrid,add=add)
        args$add <- TRUE
    }
    args$border <- border
    sizes <- table(factor(som$classif,levels=1:nrow(som$prototypes)))
    sizes <- sizes/max(sizes)
    do.call("plot",c(list(x=som$somgrid,size=sizes),args))
}



#' U-Matrix
#' 
#' Plot a U-matrix for a Self-Organising Map.
#' 
#' Many variations of Ultsch and Siemon's original U-matrix have been used in
#' scientific publications. The `umatrix` function provides one of the
#' simplest solution, based on a coloring of the glyphs used to represent the
#' prior structure of the fitted SOM. With the default parameters, the colour
#' of each cell encodes the mean distance between the corresponding prototype
#' and its direct neighbours (using [heat.colors()]). Details can be
#' found in [plot.sompdist()].
#' 
#' @param som an object of class `"som"`
#' @param \dots additional parameters transmitted to the low level plot
#' function [plot.sompdist()]
#' @return `umatrix` silently returns the object of class
#' `"sompdist"` build from the `som` parameters and used to construct
#' the graphical representation.
#' @author Fabrice Rossi
#' @seealso See [plot.sompdist()] for details,
#' [distance.grid()] for possibly smoother plots.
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
#' # display the umatrix
#' umatrix(som)
#' 
#' @export
umatrix <- function(som,...) {
    args <- list(...)
    if(is.null(args$border)) {
        args$border <- NA
    }
    pdist <- prototype.distances(som)
    do.call("plot",c(list(x=pdist),args))
    invisible(pdist)
}



#' Plot cell contents of a Self-Organising Map
#' 
#' Plot a glyph based rendering of data associated to each cell of the prior
#' structure of a Self-Organising Map. Each glyph is positioned thanks to the
#' prior structure.
#' 
#' This function uses the prior structure of a fitted SOM to arrange some
#' glyphs on a screen, either a single glyph per cell (when
#' `mode="prototype"`) or an arbitrary number of glyphs per cell,
#' including zero (when `mode="data"`). The primary usage of this function
#' is to display either to the prototypes of a fitted SOM or to display the
#' data points associated to each cluster.
#' 
#' The glyph calculation depends on the `mode` parameter as follows:
#' \describe{ \item{list("mode=\"prototype\"")}{In this case, one glyph is
#' computed per cell in the prior structure. When `y` is missing, the
#' glyph corresponds to the prototype associated to the corresponding cluster.
#' In this situation, the function is restricted to numerical SOMs (as obtained
#' with [batchsom.default()]). When `y` is specified, it must be
#' a `matrix` or a `data.frame` with numerical content. Each row of
#' `y` is used to compute a glyph.} \item{list("mode=\"data\"")}{In this
#' case, an arbitrary number of glyphs is associated to each cell. When
#' `y` is missing, a glyph is computed for each original data point
#' assigned to the corresponding cluster/cell. As in the previous case, the
#' function is restricted to numerical SOMs. When `y` is specified, it
#' must be a `list` with length equal to the number of cells in the prior
#' structure (for instance, the result of [mapToUnit()]). The list
#' must be homogeneous and is restricted to two types of content. The first
#' type corresponds to matrix/data.frame: all matrices/data.frames must have
#' the same number of columns and each row defines a glyph. The second type
#' corresponds to factors: each cell of `y` must be a factor defined on an
#' unique and common set of levels.  }} The actual glyphs depend on the
#' `type` parameter: \describe{ \item{list("type=\"parallel\"")}{this
#' corresponds to a parallel coordinate like representation: each prototype is
#' considered as a function mapping its coordinate index to the associated
#' value. Functions are displayed as lines.  } \item{list("type=\"stars\"")}{in
#' this case, the function uses [stars()] to draw a star plot for
#' each prototype, at the corresponding position in the prior structure}
#' 
#' \item{list("type=\"barplot\"")}{this representation uses a barplot for each
#' prototype. When `barplot.align="bottom"` (the default value), the
#' prototypes coordinates are scaled to \eqn{[0,1]}{[0,1]} while they are
#' scaled to \eqn{[-1,1]}{[-1,1]} when `barplot.align="center"`. In both
#' cases, the baseline line of the barplots is at 0 which gives two different
#' types of visualisation. In the case of `mode="data"`, bar plots are
#' restricted to the factor valued case for `y`.  } } Additional
#' parameters can be transmitted to the underlying low level drawing functions.
#' Parameters prefixed by `grid.` are used for the grid plotting when
#' `with.grid=TRUE` (see [plot.som_grid()]).
#' 
#' @param x an object of class `"som"`
#' @param y a matrix or a data frame of data associated to the som's prototypes
#' @param mode the mode of the display, either `"prototype"` for a single
#' glyph per grid cell or `"data"` for multiple glyphs (see details)
#' @param type the type of the plot, chosen from `"parallel"`,
#' `"stars"` and `"barplot"` (see details)
#' @param with.grid logical, with default to `FALSE`. If `TRUE`, the
#' prior grid is drawn underneath the rest of the display
#' @param barplot.align specifies the alignment used for the barplots when
#' `type="barplot"`
#' @param global.scale logical, with default to `FALSE`. If `TRUE`,
#' the prototypes coordinates are scaled globally, while a per dimension
#' scaling is used when `global.scale=TRUE`
#' @param \dots additional parameters transmitted to the low level plot
#' function (see details)
#' @author Fabrice Rossi
#' @seealso See [mapToUnit()] for building `y` when
#' `mode="data"`
#' @references Vesanto, J. (2002) *Data Exploration Process Based on the
#' Self--Organizing Map*, PhD thesis, Helsinki University of Technology, Espoo
#' (Finland), Acta Polytechnica Scandinavica, Mathematics and Computing Series
#' No.  115.
#' @keywords cluster hplot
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
#' # and display the prototypes as parallel coordinates
#' plot(som)
#' 
#' # display the prototypes as star plots, with a red grid
#' plot(som,type="stars",with.grid=TRUE,grid.border="red")
#' 
#' # display all the data as parallel coordinates
#' plot(som,mode="data",with.grid=TRUE)
#' 
#' # display an additional factor variable with a barplot
#' plot(som,mapToUnit(som,iris[[5]]),mode="data",type="barplot")
#' 
#' 
#' @export
plot.som <- function(x,y,mode=c("prototype","data"),type=c("parallel","stars","barplot"),with.grid=FALSE,barplot.align=c("bottom","center"),global.scale=FALSE,...) {
    mode <- match.arg(mode)
    type <- match.arg(type)
    barplot.align <- match.arg(barplot.align)
    ## prepare optional arguments
    args <- list(...)
    grid.params <- split_on_prefix("grid",args)
    omar <- par()$mar
    on.exit(par(mar=omar))
    plane.mar <- c(0.5,0.5,4,0.5)
    if(is.null(args$main) | identical(args$main,"")) {
        plane.mar[3] <- 0.5
    }
    par(mar=plane.mar)
    if(x$somgrid$topo=="rectangular") {
        the.width <- 0.40
        the.height <- 0.45
    } else {
        the.width <- 0.4
        the.height <- 0.33
    }
    the.levels <- NULL
    if(missing(y)) {
        if(!inherits(x,"somnum")) {
            stop("'x' is not a standard numerical SOM")
        }
        if(mode=="prototype") {
            y <- x$prototypes
            classif <- 1:nrow(x$prototypes)
        } else {
            if(is.null(x$data)) {
                stop("cannot display data without saved data")
            }
            y <- x$data
            classif <- x$classif
        }
    } else {
        if(mode=="prototype") {
            if(nrow(y) != x$somgrid$size) {
                stop("'y' has not the same dimension has 'x$somgrid'")
            }
        } else {
            if(!is.list(y)) {
                stop("'y' must be a list when mode='data'")
            }
            if(length(y) !=  x$somgrid$size) {
                stop("'y' has not the same length has 'x$somgrid'")
            }
            data.e <- to.matrix(y)
            y <- data.e$m
            classif <- data.e$classif
            the.levels <- data.e$levels
        }
    }
    if(with.grid) {
        if(is.null(grid.params$with.prefix$border)) {
            grid.params$with.prefix$border="gray"
        }
        do.call("plot",c(list(x=x$somgrid),grid.params$with.prefix))
    } else {
        if(length(grid.params$with.prefix)>0) {
            warning("grid.* arguments are discarded")
        }
        plot(x$somgrid,type="n")
    }
    if(type=="stars") {
        if(is.null(grid.params$others$lwd)) {
            grid.params$others$lwd=1
        }
        y.scaled <- flex.scale(y,c(0,0.5),global.scale)
        do.call("stars",c(list(x=y.scaled,locations=x$somgrid$pts[classif,],radius=F,add=T,scale=F),grid.params$others))
    } else if(type=="parallel") { 
        y.scaled <- flex.scale(y,c(-the.height,the.height),global.scale)
        base.x <- seq(from=-the.width,to=the.width,length.out=ncol(y))
        x.dec <- rep(c(base.x,NA),times=nrow(y))
        y.dec <-
            as.vector(t(cbind(y.scaled,rep(NA,times=nrow(y)))))
        x.base <- rep(x$somgrid$pts[classif,1],each=ncol(y)+1)
        y.base <- rep(x$somgrid$pts[classif,2],each=ncol(y)+1)
        do.call("lines",c(list(x=x.dec+x.base,y=y.dec+y.base),grid.params$others))
    } else {
        if(mode=="data" && is.null(the.levels)) {
            stop("'barplot' is not supported in mode='data' for numerical data")
        }
        y.scaled <- flex.scale(y,c(-the.height,the.height),global.scale)
        bar.width <- 0.9*2*the.width/ncol(y)
        bar.space <- 0.1*2*the.width/(ncol(y)-1)
        base.x <-
            seq(from=-the.width,by=(bar.width+bar.space),length.out=ncol(y))
        x.left <- rep(base.x,times=nrow(y))+rep(x$somgrid$pts[,1],each=ncol(y))
        y.bottom <- rep(x$somgrid$pts[,2],each=ncol(y))
        if(barplot.align=="bottom") {
            y.bottom <- y.bottom - the.height
            y.scaled <- y.scaled + the.height
        }
        rect(x.left,y.bottom,x.left+bar.width,y.bottom+as.vector(t(y.scaled)),col=rainbow(ncol(y)))
    } 
}


