#' Hardy's multiquadric radial basis function
#'
#' @param r distances.
#' @param alpha the shape parameter.
#' @returns \eqn{\sqrt{r^2 + \alpha^2}}{sqrt(r^2 + alpha^2)}.
#' @noRd
rbf.hardy <- function(r,alpha) {
    sqrt(r^2+alpha^2)
}

#' Gaussian radial basis function
#'
#' @param r distances.
#' @param sigma the width of the function.
#' @returns \eqn{\exp(-r^2 / (2\sigma^2))}{exp(-r^2 / (2 sigma^2))}.
#' @noRd
rbf.gaussian <- function(r,sigma) {
    exp(-((r/sigma)^2)/2)
}

#' Blending functions of the partition of unity
#'
#' Polynomials decreasing from 1 at 0 to 0 at 1, with \eqn{C^0}, \eqn{C^1}
#' and \eqn{C^2} smoothness for `V.zero()`, `V.one()` and `V.two()`
#' respectively; `predict.terrainInterp()` uses `V.two()` (Pouderoux et al.,
#' 2004).
#'
#' @param d values in \eqn{[0, 1]}.
#' @returns The values of the polynomial at `d`.
#' @noRd
V.zero <- function(d) {
    1 - d
}

#' @rdname V.zero
#' @noRd
V.one <- function(d) {
    1 + d^2 * ( 2 * d - 3)
}

#' @rdname V.zero
#' @noRd
V.two <- function(d) {
    1 + d^3 * ( -10 + d * ( 15 - 6 * d))
}

#' Points inside a box
#'
#' @param box a box, given by its bounds `c(xmin, ymin, xmax, ymax)`.
#' @param pts a two-column matrix of points.
#' @returns A logical vector telling which points are in the box.
#' @noRd
inbox <- function(box,pts) {
    (pts[,1]>=box[1])&(pts[,2]>=box[2])&(pts[,1]<=box[3])&(pts[,2]<=box[4])
}

#' Normalised position of points in a box
#'
#' @inheritParams inbox
#' @returns For each point, 0 at the centre of the box and 1 on its border,
#'   the argument of the blending functions (see `V.zero()`).
#' @noRd
dbox <- function(box,pts) {
    L.x <- pts[,1]-box[1]
    L.y <- pts[,2]-box[2]
    U.x <- box[3]-pts[,1]
    U.y <- box[4]-pts[,2]
    1-16*(L.x*U.x)/((box[3]-box[1])^2)*(L.y*U.y)/((box[4]-box[2])^2)
}

#' Overlapping boxes covering a set of points
#'
#' @param pts a two-column matrix of points.
#' @param depth the subdivision depth: the bounding box of the points is
#'   split into `2^depth` by `2^depth` boxes.
#' @param delta the extension of each box on every side, which makes
#'   neighbouring boxes overlap.
#' @returns A four-column matrix of boxes, one per row, in the format of
#'   `inbox()`.
#' @noRd
boxes <- function(pts,depth,delta) {
    lims <- apply(pts,2,range)
    basesize <- 2^depth
    bounds.x <- seq(lims[1,1],lims[2,1],length=basesize+1)
    bounds.y <- seq(lims[1,2],lims[2,2],length=basesize+1)
    as.matrix(cbind(expand.grid(bounds.x[1:basesize],
                                bounds.y[1:basesize])-delta,
                    expand.grid(bounds.x[2:(basesize+1)],
                                bounds.y[2:(basesize+1)])+delta))
}

#' Gaussian radial basis function interpolation
#'
#' @param pts a two-column matrix of points.
#' @param z the values at the points.
#' @param sigma the width of the radial basis functions.
#' @returns An object of class `"gaussianRbfInterp"`, a list with the
#'   coefficients of the interpolant (`coeffs`), `pts` (as `points`) and
#'   `sigma`, for `predict.gaussianRbfInterp()`.
#' @noRd
gaussianRbfInterp <- function(pts,z,sigma=0.5) {
    ptdist <- as.matrix(dist(pts,method="Euclidean"),diag=0)
    A <- rbf.gaussian(ptdist,sigma)
    coeffs <- tryCatch(
        solve(A,as.vector(z)),
        error = function(e) {
            cli::cli_abort(
                c("The interpolation of the distances between prototypes
                   failed",
                  "i" = "The Gaussian radial basis function system of
                         {.val {nrow(A)}} points is singular."),
                parent = e)
        })
    structure(list(coeffs=coeffs,points=pts,sigma=sigma),
              class="gaussianRbfInterp")
}


#' Evaluate a Gaussian radial basis function interpolant
#'
#' @param object an object of class `"gaussianRbfInterp"`.
#' @param newdata a two-column matrix of points.
#' @param ... not used.
#' @returns The values of the interpolant at `newdata`.
#' @noRd
#' @export
predict.gaussianRbfInterp <- function(object,newdata,...) {
    distances <- as.matrix(dist(newdata,object$points,method="Euclidean"))
    class(distances) <- "matrix"
    A <- rbf.gaussian(distances,object$sigma)
    A %*% object$coeffs
}

#' Hierarchical radial basis function interpolation of a surface
#'
#' A simplified version of the algorithm of Pouderoux et al. (2004): the
#' points are split into overlapping boxes (see `boxes()`), with a Gaussian
#' radial basis function interpolant (`gaussianRbfInterp()`) in each box,
#' blended by `predict.terrainInterp()`. Used by `distance.grid()`.
#'
#' @inheritParams gaussianRbfInterp
#' @inheritParams boxes
#' @returns An object of class `"terrainInterp"`, a list with the interpolant
#'   of each box (`models`) and the boxes (`boxes`).
#' @noRd
terrainInterp <- function(pts,z,depth,delta,sigma=0.5) {
    z <- as.vector(z)
    nbBoxes <- (2^depth)^2
    ## build boxes
    myboxes <- boxes(pts,depth,delta)
    ## assign points to boxes
    membership <- matrix(NA,ncol=nbBoxes,nrow=nrow(pts))
    for(i in 1:nbBoxes) {
        membership[,i] <- inbox(myboxes[i,],pts)
    }
    ## compute a rbf model for each box
    models <- vector("list",nbBoxes)
    for(i in 1:nbBoxes) {
        models[[i]] <- gaussianRbfInterp(pts[membership[,i],],
                                         z[membership[,i]],sigma=sigma)
    }
    structure(list(models=models,boxes=myboxes),class="terrainInterp")
}

#' Evaluate a hierarchical radial basis function interpolant
#'
#' @param object an object of class `"terrainInterp"`.
#' @param newdata a two-column matrix of points.
#' @param ... not used.
#' @returns The values of the interpolant at `newdata`: the mean of the
#'   values of the interpolants of the boxes that contain each point,
#'   weighted by the blending function `V.two()` of the position of the
#'   point in each box.
#' @noRd
#' @export
predict.terrainInterp <- function(object,newdata,...) {
    result <- rep(0,nrow(newdata))
    weights <- rep(0,nrow(newdata))
    nbBoxes <- nrow(object$boxes)
    for(i in 1:nbBoxes) {
        ## get points falling in this box
        members <- inbox(object$boxes[i,],newdata)
        ## predictions for those points
        predicted <- predict(object$models[[i]],newdata[members,])
        ## weights
        delta <- V.two(dbox(object$boxes[i,],newdata[members,]))
        result[members] <- result[members] + delta*predicted
        weights[members] <- weights[members] + delta
    }
    result/weights
}
