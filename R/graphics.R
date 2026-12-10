#' Lines of the prior structure of a self-organising map
#'
#' `grid2lines()` builds a matrix of coordinates that draws the edges between
#' the prototypes of direct neighbours in the prior structure, e.g. with
#' [graphics::lines()]: it repeats the rows of `prototypes` along the lines
#' of the grid, with rows of `NA` between unconnected prototypes.
#'
#' Any coordinates of the units can be used instead of the prototypes, e.g.
#' their positions in a nonlinear projection of the prototypes (see the
#' examples of [prototype_distances()]). For relational and kernel maps, whose
#' prototypes are not coordinates, `prototypes` must be given.
#'
#' @param som a fitted map, an object of class `"som_fit"`.
#' @param prototypes a matrix of coordinates of the units, one row per unit
#'   (the prototypes of `som` by default).
#' @returns A matrix with the same number of columns as `prototypes`.
#' @family graphical tools
#' @examples
#' X <- cbind(rnorm(500), rnorm(500))
#' sg <- som_grid(xdim = 7, ydim = 7, topology = "rect")
#' som <- fit(som_model(sg), X)
#'
#' # display the data, the prototypes and the prior structure
#' plot(X, pch = "+", col = "red")
#' lines(grid2lines(som), type = "b", pch = 20)
#' @export
grid2lines <- function(som,prototypes) {
    if(missing(prototypes)) {
        if(!inherits(som,"som_numeric")) {
            cli::cli_warn(
                c("The prototypes of a map of class {.cls {class(som)[1]}} are
                   not coordinates",
                  "i" = "Give coordinates of the units in {.arg prototypes}."),
                class = "yasomi_warning_not_coordinates")
        }
        prototypes <- som$prototypes
    } else {
        check_dimension(prototypes,som$model$grid$size,
                        "one row per unit of the map")
    }

    if(som$model$grid$xdim==1 || som$model$grid$ydim==1) {
        result <- prototypes
    } else {
        if(som$model$grid$topology=="rectangular") {
            result=matrix(NA,
            ncol=ncol(prototypes),
            nrow=(som$model$grid$xdim+1)*(som$model$grid$ydim)+(som$model$grid$xdim)*(som$model$grid$ydim+1))
        } else {
            result=matrix(NA,
            ncol=ncol(prototypes),
            nrow=(som$model$grid$xdim+1)*(som$model$grid$ydim)+(som$model$grid$xdim)*(som$model$grid$ydim+1)+(som$model$grid$xdim-1)*(som$model$grid$ydim+1))
        }
        ## first "horizontal" lines
        shift <- (som$model$grid$xdim+1)*som$model$grid$ydim
        targetpos <- 1:(shift-1)
        targetpos <- targetpos[-(seq(from=som$model$grid$xdim+1,to=length(targetpos),by=som$model$grid$xdim+1))]
        result[targetpos,] <- prototypes
        ## then "vertical" lines
        targetpos <- (shift+2):(shift+som$model$grid$xdim*(som$model$grid$ydim+1)+1)
        shift <- targetpos[length(targetpos)]
        targetpos <- targetpos[-(seq(from=som$model$grid$ydim+1,to=length(targetpos),by=som$model$grid$ydim+1))]
        result[targetpos,] <- prototypes[seq(from=1,by=som$model$grid$xdim,length.out=som$model$grid$ydim)+rep(0:(som$model$grid$xdim-1),each=som$model$grid$ydim),]
        ## other "vertical" lines in hexagonal grids
        if(som$model$grid$topology=="hexagonal") {
            targetpos <- (shift+1):(shift+(som$model$grid$xdim-1)*(som$model$grid$ydim+1))
            targetpos <- targetpos[-(seq(from=som$model$grid$ydim+1,to=length(targetpos),by=som$model$grid$ydim+1))]
            result[targetpos,] <- prototypes[seq(from=2,by=som$model$grid$xdim,length.out=som$model$grid$ydim)+(rep(c(0,-1),length.out=som$model$grid$ydim)+rep(0:(som$model$grid$xdim-2),each=som$model$grid$ydim)),]
        }
    }
    result
}



#' Component plane of a self-organising map
#'
#' `component_plane()` draws a component plane of a self-organising map
#' fitted to vector data (Vesanto, 2002): the prior structure is drawn as a
#' grid of hexagons or squares, coloured according to the value of one
#' coordinate (one variable) of the prototypes of the units.
#'
#' @param som a fitted map, an object of class `"som_numeric"`.
#' @param dim the index of the coordinate to display.
#' @param ... additional arguments passed to [plot.som_grid()].
#' @returns `NULL`; the function is called for the plot it draws.
#' @references Vesanto, J. (2002) *Data Exploration Process Based on the
#'   Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
#'   Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
#'   Computing Series No. 115.
#' @family graphical tools
#' @examples
#' X <- scale(iris[1:4])
#' som <- fit(som_model(som_grid(xdim = 10, ydim = 10, topology = "hex")), X)
#'
#' # display the component planes
#' spar <- par(mfrow = c(2, 2))
#' for (i in 1:ncol(X)) {
#'   component_plane(som, i, main = colnames(X)[i])
#' }
#' par(spar)
#' @export
component_plane <- function(som,dim=1,...) {
    if(!inherits(som,"som_numeric")) {
        abort_not_numerical(som)
    }
    args <- list(...)
    if(is.null(args$main)) {
        main <- as.character(dim)
        if(!is.null(colnames(som$prototypes))[1]) {
            main <- colnames(som$prototypes)[dim]
        }
        args$main <- main
    }
    do.call("plot",c(list(x=som$model$grid,colour_values=som$prototypes[,dim],border=NA),args))
}



#' Hit map of a self-organising map
#'
#' `hit_map()` draws the hit map of a fitted self-organising map (Vesanto,
#' 2002): the prior structure is drawn as a grid of hexagons or squares whose
#' areas are proportional to the numbers of observations assigned to the
#' units.
#'
#' @param som a fitted map, an object of class `"som_fit"`.
#' @param border the colour of the borders of the cells. The default, `NA`,
#'   omits the borders; `NULL` uses `par("fg")` (see [graphics::polygon()]
#'   and [graphics::rect()]).
#' @param with_grid whether each unit is drawn as two cells, an enclosing
#'   cell of standard size (see [plot.som_grid()]) and an inner cell whose
#'   area gives the number of observations; when `FALSE`, only the inner
#'   cells are drawn.
#' @param ... additional arguments passed to [plot.som_grid()].
#' @returns `NULL`; the function is called for the plot it draws.
#' @references Vesanto, J. (2002) *Data Exploration Process Based on the
#'   Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
#'   Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
#'   Computing Series No. 115.
#' @family graphical tools
#' @examples
#' X <- scale(iris[1:4])
#' som <- fit(som_model(som_grid(xdim = 7, ydim = 7, topology = "hex")), X)
#' hit_map(som)
#'
#' # with another colour and borders of the default colour
#' hit_map(som, col = "blue", border = NULL)
#' @export
hit_map <- function(som,border=NA,with_grid=TRUE,...) {
    args <- list(...)
    if(is.null(args$col)) {
        args$col <- "red"
    }
    if(with_grid) {
        add <- !is.null(args$add) && args$add
        plot(som$model$grid,add=add)
        args$add <- TRUE
    }
    args$border <- border
    sizes <- table(factor(som$unit,levels=1:nrow(som$prototypes)))
    sizes <- sizes/max(sizes)
    do.call("plot",c(list(x=som$model$grid,size=sizes),args))
}



#' U-matrix of a self-organising map
#'
#' `u_matrix()` draws the u-matrix of a fitted self-organising map (Ultsch
#' and Siemon, 1990), in one of its simplest forms: each cell of the prior
#' structure is coloured according to the mean distance between the
#' prototype of its unit and the prototypes of its direct neighbours (with
#' [grDevices::heat.colors()] by default). It calls [prototype_distances()]
#' and [plot.som_prototype_dist()], whose documentation gives the details.
#'
#' @param som a fitted map, an object of class `"som_fit"`.
#' @param ... additional arguments passed to [plot.som_prototype_dist()].
#' @returns The distances between the prototypes, the object of class
#'   `"som_prototype_dist"` returned by [prototype_distances()], invisibly.
#' @references Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing
#'   feature maps for exploratory data analysis, in: *Proceedings of the
#'   International Neural Network Conference (INNC'90)*.
#' @seealso [distance.grid()] for smoother representations.
#' @family graphical tools
#' @examples
#' X <- scale(iris[1:4])
#' som <- fit(som_model(som_grid(xdim = 10, ydim = 10, topology = "hex")), X)
#' u_matrix(som)
#'
#' # the distances between neighbouring units in full
#' u_matrix(som, mode = "full")
#' @export
u_matrix <- function(som,...) {
    args <- list(...)
    if(is.null(args$border)) {
        args$border <- NA
    }
    pdist <- prototype_distances(som)
    do.call("plot",c(list(x=pdist),args))
    invisible(pdist)
}



#' Plot the prototypes or the data of a self-organising map
#'
#' Draws a glyph for the prototype of each unit of a fitted self-organising
#' map, or glyphs for the observations assigned to each unit, positioned
#' according to the prior structure.
#'
#' The glyphs depend on `mode`:
#'
#' - `"prototype"` (default): one glyph per unit. When `y` is missing, the
#'   glyph represents the prototype of the unit, which requires a map fitted
#'   to vector data (see [fit()]). Otherwise, `y` is a matrix or a
#'   data frame of numbers with one row per unit, each row giving a glyph.
#' - `"data"`: any number of glyphs per unit. When `y` is missing, the
#'   glyphs represent the observations assigned to the unit, which again
#'   requires a map fitted to vector data. Otherwise, `y` is a list with one
#'   element per unit (e.g. the result of [split_by_unit()]), either all
#'   matrices or data frames with the same columns, each row giving a glyph,
#'   or all factors with the same levels.
#'
#' and on `type`:
#'
#' - `"parallel"` (default): parallel coordinates, i.e. each vector is drawn
#'   as a line joining its coordinates;
#' - `"stars"`: star plots (see [graphics::stars()]);
#' - `"barplot"`: bar plots. When `barplot_align` is `"bottom"` (default),
#'   the coordinates are scaled to \eqn{[0, 1]}; when it is `"center"`, they
#'   are scaled to \eqn{[-1, 1]}; the baseline of the bars is 0 in both
#'   cases. With `mode = "data"`, bar plots are restricted to factors.
#'
#' Additional arguments are passed to the low-level drawing functions;
#' arguments prefixed by `grid_` are passed to [plot.som_grid()] to draw the
#' prior structure when `with_grid` is `TRUE` (e.g. `grid_border = "red"`).
#'
#' @param x a fitted map, an object of class `"som_fit"`.
#' @param y optional data associated with the units (see Details).
#' @param mode `"prototype"` for one glyph per unit or `"data"` for several
#'   glyphs per unit (see Details).
#' @param type the type of glyph, `"parallel"`, `"stars"` or `"barplot"` (see
#'   Details).
#' @param with_grid whether the prior structure is drawn below the glyphs.
#' @param barplot_align the alignment of the bar plots, `"bottom"` or
#'   `"center"` (see Details).
#' @param global_scale whether the coordinates are scaled globally (`TRUE`)
#'   or variable by variable (`FALSE`, default).
#' @param ... additional arguments passed to the low-level drawing functions
#'   (see Details).
#' @returns `NULL`; the function is called for the plot it draws.
#' @references Vesanto, J. (2002) *Data Exploration Process Based on the
#'   Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
#'   Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
#'   Computing Series No. 115.
#' @family graphical tools
#' @examples
#' X <- scale(iris[1:4])
#' som <- fit(som_model(som_grid(xdim = 7, ydim = 7, topology = "hex")), X)
#'
#' # the prototypes as parallel coordinates
#' plot(som)
#'
#' # the prototypes as star plots, with a red grid
#' plot(som, type = "stars", with_grid = TRUE, grid_border = "red")
#'
#' # all the data as parallel coordinates
#' plot(som, mode = "data", with_grid = TRUE)
#'
#' # an additional factor as bar plots
#' plot(som, split_by_unit(som, iris$Species), mode = "data", type = "barplot")
#' @export
plot.som_fit <- function(x,y,mode=c("prototype","data"),type=c("parallel","stars","barplot"),with_grid=FALSE,barplot_align=c("bottom","center"),global_scale=FALSE,...) {
    mode <- match.arg(mode)
    type <- match.arg(type)
    barplot_align <- match.arg(barplot_align)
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
    if(x$model$grid$topology=="rectangular") {
        the.width <- 0.40
        the.height <- 0.45
    } else {
        the.width <- 0.4
        the.height <- 0.33
    }
    the.levels <- NULL
    if(missing(y)) {
        if(!inherits(x,"som_numeric")) {
            abort_not_numerical(x)
        }
        if(mode=="prototype") {
            y <- x$prototypes
            classif <- 1:nrow(x$prototypes)
        } else {
            if(is.null(x$data)) {
                abort_missing_data("The {.val data} mode without {.arg y}",
                                   "Give the data to display in {.arg y}, or fit the map with\n                                    {.code keep_data = TRUE}.")
            }
            y <- x$data
            classif <- x$unit
        }
    } else {
        if(mode=="prototype") {
            check_dimension(y,x$model$grid$size,"one row per unit of {.arg x}")
        } else {
            if(!is.list(y) || is.data.frame(y)) {
                cli::cli_abort(
                    c("{.arg y} must be a list when {.code mode = \"data\"}",
                      "x" = "{.arg y} is {.obj_type_friendly {y}}."))
            }
            if(length(y) !=  x$model$grid$size) {
                cli::cli_abort(
                    c("{.arg y} must have one element per unit of {.arg x}",
                      "x" = "{.arg y} has length {.val {length(y)}}, expected
                             {.val {x$model$grid$size}}."),
                    class = "yasomi_error_dimension")
            }
            data.e <- to.matrix(y)
            y <- data.e$m
            classif <- data.e$classif
            the.levels <- data.e$levels
        }
    }
    if(with_grid) {
        if(is.null(grid.params$with.prefix$border)) {
            grid.params$with.prefix$border="gray"
        }
        do.call("plot",c(list(x=x$model$grid),grid.params$with.prefix))
    } else {
        if(length(grid.params$with.prefix)>0) {
            cli::cli_warn(
                c("The {.code grid_*} arguments are ignored when
                   {.arg with_grid} is {.val {FALSE}}",
                  "i" = "Ignored: {.arg {paste0(\"grid_\", names(grid.params$with.prefix))}}."))
        }
        plot(x$model$grid,type="n")
    }
    if(type=="stars") {
        if(is.null(grid.params$others$lwd)) {
            grid.params$others$lwd=1
        }
        y.scaled <- flex.scale(y,c(0,0.5),global_scale)
        do.call("stars",c(list(x=y.scaled,locations=x$model$grid$pts[classif,],radius=F,add=T,scale=F),grid.params$others))
    } else if(type=="parallel") { 
        y.scaled <- flex.scale(y,c(-the.height,the.height),global_scale)
        base.x <- seq(from=-the.width,to=the.width,length.out=ncol(y))
        x.dec <- rep(c(base.x,NA),times=nrow(y))
        y.dec <-
            as.vector(t(cbind(y.scaled,rep(NA,times=nrow(y)))))
        x.base <- rep(x$model$grid$pts[classif,1],each=ncol(y)+1)
        y.base <- rep(x$model$grid$pts[classif,2],each=ncol(y)+1)
        do.call("lines",c(list(x=x.dec+x.base,y=y.dec+y.base),grid.params$others))
    } else {
        if(mode=="data" && is.null(the.levels)) {
            cli::cli_abort(
                c("The {.val barplot} type is not available for numerical data
                   in the {.val data} mode",
                  "i" = "Use {.code type = \"parallel\"} or
                         {.code type = \"stars\"}."),
                class = "yasomi_error_unsupported")
        }
        y.scaled <- flex.scale(y,c(-the.height,the.height),global_scale)
        bar.width <- 0.9*2*the.width/ncol(y)
        bar.space <- 0.1*2*the.width/(ncol(y)-1)
        base.x <-
            seq(from=-the.width,by=(bar.width+bar.space),length.out=ncol(y))
        x.left <- rep(base.x,times=nrow(y))+rep(x$model$grid$pts[,1],each=ncol(y))
        y.bottom <- rep(x$model$grid$pts[,2],each=ncol(y))
        if(barplot_align=="bottom") {
            y.bottom <- y.bottom - the.height
            y.scaled <- y.scaled + the.height
        }
        rect(x.left,y.bottom,x.left+bar.width,y.bottom+as.vector(t(y.scaled)),col=rainbow(ncol(y)))
    } 
}

#' Colour coding of data with a self-organising map
#'
#' `colour_code()` maps observations to integers in an organised way: close
#' observations should be assigned close integers, and conversely. The
#' coding is obtained by fitting a one-dimensional self-organising map (a
#' chain of `n_colours` units) to the data: the code of an observation is the
#' index of its best matching unit. Its main use is a colour-based linking
#' between views of the data (Vesanto, 2002).
#'
#' @param data a matrix or a data frame of observations.
#' @param n_colours the number of colours, i.e. of units of the map.
#' @returns An integer vector with the code, between 1 and `n_colours`, of each
#'   observation.
#' @references Vesanto, J. (2002) *Data Exploration Process Based on the
#'   Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
#'   Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
#'   Computing Series No. 115.
#' @family graphical tools
#' @examples
#' X <- scale(iris[1:4])
#' code <- colour_code(X, 50)
#' pairs(X, bg = rainbow(50)[code], pch = 21)
#' @export
colour_code <- function(data,n_colours) {
    onedimgrid <- som_grid(xdim=n_colours,ydim=1,topology="rectangular")
    colorsom <- fit(som_model(onedimgrid,steps=20),data)
    colorsom$unit
}
