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
#' The print and summary methods describe the grid;
#' [autoplot()][autoplot.som_grid()] draws it with ggplot2.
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
#'
#' # a hexagonal one
#' som_grid(9, 11, topology = "hexagonal")
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' ggplot2::autoplot(som_grid(9, 11, topology = "hexagonal"))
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
#' @returns An object of class `"som_grid"`.
#' @noRd
grid_layout <- function(xdim, ydim, topology) {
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
    new_som_grid(pts, xdim, ydim, topology, diam)
}

#' Create a prior structure from its components
#'
#' Low-level constructor of the grids: `som_grid()` checks the arguments.
#'
#' @param pts the positions of the units, a two-column matrix.
#' @param xdim,ydim the dimensions of the grid.
#' @param topology `"rectangular"` or `"hexagonal"`.
#' @param diam the size of the grid.
#' @returns An object of class `"som_grid"`.
#' @noRd
new_som_grid <- function(pts, xdim, ydim, topology, diam) {
    grid <- list(pts = pts, xdim = xdim, ydim = ydim, topology = topology,
                 size = xdim * ydim, diam = diam)
    grid$dist <- as.matrix(stats::dist(pts, method = "euclidean"), diag = 0)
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
