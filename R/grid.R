#' Prior structure of a self-organising map
#'
#' `som_grid()` creates the prior structure (the grid) of a self-organising
#' map: a set of units at positions in the plane, on a rectangular or
#' hexagonal lattice. The distances between these positions define the
#' neighbourhood relations between the units (see [som_model()]).
#'
#' The units are laid out row by row, from the top left corner. In a
#' hexagonal grid, the rows are \eqn{\sqrt{3}/2}{sqrt(3)/2} apart and every
#' other row is shifted by one half, so that each unit is at distance 1 from
#' its six direct neighbours. A grid with `xdim = 1` is transposed into a
#' single row.
#'
#' The size of the grid, `diam`, sets the default radii of the training. It
#' is \eqn{\sqrt{xdim^2 + ydim^2}}{sqrt(xdim^2 + ydim^2)} for a rectangular
#' grid and the distance between the first and the last unit for a hexagonal
#' one.
#'
#' The print and summary methods describe the grid; [plot.som_grid()] draws
#' it.
#'
#' @param xdim the horizontal dimension of the grid (number of units per
#'   row), a positive integer.
#' @param ydim the vertical dimension of the grid (number of rows), a
#'   positive integer.
#' @param topology the topology of the grid, `"rectangular"` (default) or
#'   `"hexagonal"`.
#' @param x,object an object of class `"som_grid"`.
#' @param ... not used.
#' @returns `som_grid()` returns an object of class `"som_grid"`, a list with
#'   components
#'
#'   - `pts`: a two-column matrix of the positions of the units;
#'   - `xdim`, `ydim`, `topology`: as in the arguments;
#'   - `size`: the number of units, `xdim * ydim`;
#'   - `diam`: the size of the grid (see Details);
#'   - `dist`: the matrix of the distances between the units.
#'
#'   `print()` returns `x` invisibly, `format()` a character vector and
#'   `summary()` the grid itself, which `print()` then describes.
#' @family SOM fitting
#' @examples
#' # a rectangular grid
#' sg <- som_grid(10, 7)
#' sg
#' plot(sg)
#'
#' # a hexagonal one
#' plot(som_grid(9, 11, topology = "hexagonal"))
#' @export
som_grid <- function(xdim, ydim, topology = c("rectangular", "hexagonal")) {
    check_count(xdim)
    check_count(ydim)
    topology <- match.arg(topology)
    grid_layout(xdim, ydim, topology)
}

#' Lay out the units of a prior structure
#'
#' Computes the positions of the units and the size of the grid, as
#' documented in [som_grid()], without checking the arguments.
#'
#' @param xdim,ydim the dimensions of the grid.
#' @param topology `"rectangular"` or `"hexagonal"` (in full).
#' @param with_dist whether to compute the distances between the units; the
#'   grids used only to draw (see `u_matrix()`) do not need them.
#' @returns An object of class `"som_grid"`, without `dist` component when
#'   `with_dist` is `FALSE`.
#' @noRd
grid_layout <- function(xdim, ydim, topology, with_dist = TRUE) {
    if(xdim == 1) {
        tmp <- xdim
        xdim <- ydim
        ydim <- tmp
    }
    x <- seq(from=1,by=1,length.out=xdim)
    if(topology=="hexagonal" && ydim > 1) {
        y <- rev(seq(from=1,by=sqrt(3)/2,length.out=ydim))
    } else {
        y <- rev(seq(from=1,by=1,length.out=ydim))
    }
    pts <- as.matrix(expand.grid(x = x, y = y))
    if(topology=="hexagonal" && ydim > 1 ) {
        pts[,1] <- pts[,1]+rep(c(0,0.5),each=xdim,length.out=nrow(pts))
    }
    if(topology=="rectangular") {
        diam <- sqrt(xdim^2+ydim^2)
    } else {
        diam <- sqrt(sum((pts[1,]-pts[nrow(pts),])^2))
    }
    new_som_grid(pts, xdim, ydim, topology, diam, with_dist)
}

#' Create a prior structure from its components
#'
#' Low-level constructor of the grids: `som_grid()` checks the arguments.
#'
#' @param pts the positions of the units, a two-column matrix.
#' @param xdim,ydim the dimensions of the grid.
#' @param topology `"rectangular"` or `"hexagonal"`.
#' @param diam the size of the grid.
#' @param with_dist whether to compute the distances between the units.
#' @returns An object of class `"som_grid"`.
#' @noRd
new_som_grid <- function(pts, xdim, ydim, topology, diam, with_dist = TRUE) {
    grid <- list(pts = pts, xdim = xdim, ydim = ydim, topology = topology,
                 size = xdim * ydim, diam = diam)
    if(with_dist) {
        grid$dist <- as.matrix(stats::dist(pts, method = "euclidean"),
                               diag = 0)
    }
    structure(grid, class = "som_grid")
}

#' @rdname som_grid
#' @export
summary.som_grid <- function(object,...) {
    object
}

#' @rdname som_grid
#' @export
format.som_grid <- function(x,...) {
    cli::cli_format_method({
        cli::cli_text("Prior structure for a self-organising map:
                       {grid_description(x)}.")
    })
}

#' @rdname som_grid
#' @export
print.som_grid <- function(x,...) {
    cat(format(x,...),sep="\n")
    invisible(x)
}

#' Describe a prior structure in a few words
#'
#' @param somgrid the prior structure.
#' @returns A character string, such as `"hexagonal grid of 4 x 3 units,
#'   diameter 3.464"`.
#' @noRd
grid_description <- function(somgrid) {
    paste0(somgrid$topology," grid of ",somgrid$xdim," x ",somgrid$ydim,
           " units, diameter ",format(somgrid$diam,digits=4))
}

#' Plot the prior structure of a self-organising map
#'
#' Draws the prior structure of a self-organising map as a set of cells,
#' squares for rectangular grids and hexagons for hexagonal grids, at the
#' positions of the units. The colours and sizes of the cells can encode
#' values associated with the units, e.g. a coordinate of the prototypes or
#' the number of observations assigned to them (Vesanto, 2002).
#'
#' The key (`with_key = TRUE`) relies on [graphics::layout()]: it is
#' incompatible with the other ways of splitting the device
#' (`par(mfrow)`, `par(mfcol)` and [graphics::split.screen()]).
#'
#' @param x the prior structure, an object of class `"som_grid"`.
#' @param col the colours of the cells.
#' @param size the sizes of the cells, between 0 and 1.
#' @param add whether to add the cells to the current plot.
#' @param border the colour of the borders of the cells. The default, `NULL`,
#'   uses `par("fg")`; `NA` omits the borders.
#' @param colour_values values used to colour the cells, one per unit, mapped
#'   linearly to the colours. When given, it takes precedence over `col`.
#' @param size_values values used to size the cells, one per unit: the area of
#'   each cell is proportional to its value. When given, it takes precedence
#'   over `size`.
#' @param colour_map the number of colours generated by `colour_palette` for
#'   `colour_values`, or a vector of colours.
#' @param with_key whether to add a key of the colours (incompatible with
#'   `add = TRUE`, see Details).
#' @param colour_palette the palette function that generates the colours
#'   ([grDevices::heat.colors()] by default).
#' @param ... additional arguments passed to [plot()] when a new plot is
#'   created, e.g. `main`, or `asp` to change the aspect ratio of the cells
#'   (1 by default, so that hexagons are regular and squares square).
#' @returns `NULL`; the function is called for the plot it draws.
#' @references Vesanto, J. (2002) *Data Exploration Process Based on the
#'   Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
#'   Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
#'   Computing Series No. 115.
#' @family graphical tools
#' @examples
#' X <- scale(iris[1:4])
#' sg <- som_grid(xdim = 10, ydim = 10, topology = "hex")
#'
#' # the empty grid
#' plot(sg)
#'
#' som <- fit(som_model(sg), X)
#'
#' # colours given by the first coordinate (sepal length) of the prototypes,
#' # sizes by the second one (sepal width)
#' plot(sg,
#'   colour_values = som$prototypes[, 1], size_values = som$prototypes[, 2],
#'   with_key = TRUE
#' )
#'
#' # colours given by the dominant species
#' col <- rep(NA, sg$size)
#' classes <- sapply(split_by_unit(som, iris$Species), summary)
#' used <- colSums(classes) != 0
#' col[used] <- c("red", "blue", "green")[apply(classes[, used], 2, which.max)]
#' plot(sg, col = col)
#' @export
plot.som_grid <- function(x,col=NA,size=NA,add=FALSE,border=NULL,
                         colour_values=NA,size_values=NA,colour_map=50,
                         with_key=FALSE,colour_palette=heat.colors,...) {
    ## some additional error handling is needed
    args <- list(...)
    if(!add) {
        omar <- par()$mar
        on.exit(par(mar=omar))
        plane.mar <- c(0.5,0.5,4,0.5)
        if(is.null(args$main) | identical(args$main,"")) {
            plane.mar[3] <- 0.5
        }
        par(mar=plane.mar)
    }
    if(with_key & add) {
        cli::cli_abort(
            "{.code with_key = TRUE} cannot be used with {.code add = TRUE}")
    }
    ## take care of border
    if(length(border)>0) {
        border <- rep(border,x$size)
    }
    filter <- rep(TRUE,x$size)
    if(!identical(colour_values,NA)) {
        ## remove cells with NA value
        filter <- !is.na(colour_values)
        ## let's compute values to display
        limits <- range(colour_values,na.rm=TRUE)
        if(is.numeric(colour_map)) {
            ## minimum two colors
            nbcolors <- max(2,as.integer(colour_map))
            colour_map <- colour_palette(nbcolors)
        } else {
            nbcolors <- length(colour_map)
        }
        breaks <- seq(from=limits[1],to=limits[2],length.out=nbcolors+1)
        code <- cut(colour_values,breaks=breaks,labels=FALSE,include.lowest=TRUE)
        col <- colour_map[code]
        if(with_key) {
            def.par <- par(no.readonly = TRUE)
            on.exit(par(def.par))
            layout(matrix(c(2,1),nrow=1),widths=c(0.85,0.15))
            key.mar <- c(1,0.25,max(plane.mar[3],1),3)
            par(mar=key.mar)
            plot.new()
            plot.window(xlim=c(0,1),ylim=limits,yaxs="r")
            rect(0,breaks[-length(breaks)],1,breaks[-1],col=colour_map)
            axis(4)
            plane.mar <- plane.mar
            plane.mar[4] <- 0.25
            par(mar=plane.mar)
        }
    } else {
        if(with_key) {
            cli::cli_warn(
                "No key without {.arg colour_values}: {.arg with_key} is ignored")
        }
        ## take care of colors
        if(!identical(col,NA)) {
            col <- rep(col,length.out=x$size)
        }
    }
    if(!identical(size_values,NA)) {
        ## let's compute values to display
        limits <- range(size_values,na.rm=TRUE)
        if(limits[1]!=limits[2]) {
            size <- sqrt((size_values-limits[1])/(limits[2]-limits[1]))
            ## remove cells with NA value
            filter <- filter & !is.na(size_values)
        } else {
            size=NA
        }
    }
    
    if(x$topology=="rectangular") {
        if(identical(size,NA)) {
            basesize <- 0.5
        } else {
            basesize <- rep(0,x$size)
            basesize[!is.na(size)] <- size[!is.na(size)]/2
        }
        xleft <- (x$pts[,1]-basesize)[filter]
        xright <- (x$pts[,1]+basesize)[filter]
        ybottom <- (x$pts[,2]-basesize)[filter]
        ytop <- (x$pts[,2]+basesize)[filter]
        if(!add) {
            plot.args <- c(list(x=NA,xlim=range(xleft,xright),
                                ylim=range(ybottom,ytop),xlab="",
                                ylab="",axes=FALSE),args)
            ## regular cells by default (#45)
            if(is.null(plot.args$asp)) {
                plot.args$asp <- 1
            }
            if(!identical(args$type,"n")) {
                plot.args$type <- "n"
            }
            do.call("plot",plot.args)
        }
        if(!identical(args$type,"n")) {
            rect(xleft,ybottom,xright,ytop,col=col[filter],border=border[filter])
        }
    } else {
        if(identical(size,NA)) {
            edge <- 1/sqrt(3)
            dec <- 0.5
            hX <- rep(c(dec,   0,   -dec,  -dec,   0,    dec,NA),
                      times=x$size)
            hY <- rep(c(edge/2,edge,edge/2,-edge/2,-edge,-edge/2,NA),
                      times=x$size)
        } else {
            basesize <- rep(0,x$size)
            basesize[!is.na(size)] <- size[!is.na(size)]
            edge <- basesize/sqrt(3)
            dec <- basesize/2
            hX <- rep(dec,each=7)*rep(c(1,0,-1,-1,0,1,NA),times=x$size)
            hY <- rep(edge,each=7)*rep(c(1/2,1,1/2,-1/2,-1,-1/2,NA),times=x$size)
        }
        xpos <- (rep(x$pts[,1],each=7)+hX)[rep(filter,each=7)]
        ypos <- (rep(x$pts[,2],each=7)+hY)[rep(filter,each=7)]
        if(!add) {
            plot.args <- c(list(x=NA,xlim=range(xpos,na.rm=TRUE),
                                ylim=range(ypos,na.rm=TRUE),xlab="",
                                ylab="",axes=FALSE),args)
            ## regular hexagons by default (#45)
            if(is.null(plot.args$asp)) {
                plot.args$asp <- 1
            }
            if(!identical(args$type,"n")) {
                plot.args$type <- "n"
            }
            do.call("plot",plot.args)
        }
        if(!identical(args$type,"n")) {
            polygon(xpos,ypos,col=col[filter],border=border[filter])
        }
    }
}

#' Identify cells in a plot of the prior structure
#'
#' Reads the position of the pointer when the (first) mouse button is
#' pressed, on a plot of the prior structure (see [plot.som_grid()]): the
#' closest cell is identified and highlighted, if it was not already
#' selected. This is repeated until `n` cells are identified or the user
#' stops (see [graphics::identify()]).
#'
#' @param x the prior structure, an object of class `"som_grid"`.
#' @param n the maximum number of cells to identify.
#' @param ... not used.
#' @returns An integer vector of the indices of the identified cells.
#' @family graphical tools
#' @examplesIf interactive()
#' sg <- som_grid(xdim = 5, ydim = 5, topology = "hex")
#' plot(sg)
#' identify(sg, n = 3)
#' @export
identify.som_grid <- function(x, n=x$size,...) {
    sel <- rep(FALSE,x$size)
    res <- integer(0)
    while(sum(sel) < args$n) {
        pos <- locator(n=1,type="n")
        if(!length(pos)) break
        ## could be _way_ faster
        dpos <- cross_distances(matrix(unlist(pos),ncol=2),x$pts)
        ans <- which.min(dpos)
        if(sel[ans]) {
            cli::cli_inform("Cell {.val {ans}} is already selected.")
        } else {
            sel[ans] <- TRUE
            res <- c(res, ans)
            if(x$topology=="rectangular") {
                basesize <- 0.5
                rect(x$pts[ans,1]-basesize,x$pts[ans,2]-basesize,x$pts[ans,1]+basesize,x$pts[ans,2]+basesize,border="red",lwd=2)
            } else {
                edge <- 1/sqrt(3)
                dec <- 0.5
                hX <- c(dec,   0,   -dec,  -dec,   0,    dec,NA)
                hY <- c(edge/2,edge,edge/2,-edge/2,-edge,-edge/2,NA)
                xpos <- rep(x$pts[ans,1],each=7)+hX
                ypos <- rep(x$pts[ans,2],each=7)+hY
                polygon(xpos,ypos,border="red",lwd=2)
            }
        }
    }
    res
}
