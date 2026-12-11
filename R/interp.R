#' Hardy's multiquadric radial basis function
#'
#' @param r distances.
#' @param alpha the shape parameter.
#' @returns \eqn{\sqrt{r^2 + \alpha^2}}{sqrt(r^2 + alpha^2)}.
#' @noRd
rbf_hardy <- function(r, alpha) {
  sqrt(r^2 + alpha^2)
}

#' Gaussian radial basis function
#'
#' @param r distances.
#' @param sigma the width of the function.
#' @returns \eqn{\exp(-r^2 / (2\sigma^2))}{exp(-r^2 / (2 sigma^2))}.
#' @noRd
rbf_gaussian <- function(r, sigma) {
  exp(-((r / sigma)^2) / 2)
}

#' Blending functions of the partition of unity
#'
#' Polynomials decreasing from 1 at 0 to 0 at 1, with \eqn{C^0}, \eqn{C^1}
#' and \eqn{C^2} smoothness for `v_zero()`, `v_one()` and `v_two()`
#' respectively; `predict.terrainInterp()` uses `v_two()` (Pouderoux et al.,
#' 2004).
#'
#' @param d values in \eqn{[0, 1]}.
#' @returns The values of the polynomial at `d`.
#' @noRd
v_zero <- function(d) {
  1 - d
}

#' @rdname v_zero
#' @noRd
v_one <- function(d) {
  1 + d^2 * (2 * d - 3)
}

#' @rdname v_zero
#' @noRd
v_two <- function(d) {
  1 + d^3 * (-10 + d * (15 - 6 * d))
}

#' Points inside a box
#'
#' @param box a box, given by its bounds `c(xmin, ymin, xmax, ymax)`.
#' @param pts a two-column matrix of points.
#' @returns A logical vector telling which points are in the box.
#' @noRd
inbox <- function(box, pts) {
  (pts[, 1] >= box[1]) & (pts[, 2] >= box[2]) &
    (pts[, 1] <= box[3]) & (pts[, 2] <= box[4])
}

#' Normalised position of points in a box
#'
#' @inheritParams inbox
#' @returns For each point, 0 at the centre of the box and 1 on its border,
#'   the argument of the blending functions (see `v_zero()`).
#' @noRd
dbox <- function(box, pts) {
  l_x <- pts[, 1] - box[1]
  l_y <- pts[, 2] - box[2]
  u_x <- box[3] - pts[, 1]
  u_y <- box[4] - pts[, 2]
  1 - 16 * (l_x * u_x) / ((box[3] - box[1])^2) *
    (l_y * u_y) / ((box[4] - box[2])^2)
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
boxes <- function(pts, depth, delta) {
  lims <- apply(pts, 2, range)
  basesize <- 2^depth
  bounds_x <- seq(lims[1, 1], lims[2, 1], length = basesize + 1)
  bounds_y <- seq(lims[1, 2], lims[2, 2], length = basesize + 1)
  as.matrix(cbind(
    expand.grid(
      bounds_x[1:basesize],
      bounds_y[1:basesize]
    ) - delta,
    expand.grid(
      bounds_x[2:(basesize + 1)],
      bounds_y[2:(basesize + 1)]
    ) + delta
  ))
}

#' Gaussian radial basis function interpolation
#'
#' @param pts a two-column matrix of points.
#' @param z the values at the points.
#' @param sigma the width of the radial basis functions.
#' @returns An object of class `"gaussian_rbf_interp"`, a list with the
#'   coefficients of the interpolant (`coeffs`), `pts` (as `points`) and
#'   `sigma`, for `predict.gaussianRbfInterp()`.
#' @noRd
gaussian_rbf_interp <- function(pts, z, sigma = 0.5) {
  ptdist <- as.matrix(dist(pts), diag = 0)
  A <- rbf_gaussian(ptdist, sigma)
  coeffs <- tryCatch(
    solve(A, as.vector(z)),
    error = function(e) {
      cli::cli_abort(
        c("The interpolation of the distances between prototypes
                   failed",
          "i" = "The Gaussian radial basis function system of
                         {.val {nrow(A)}} points is singular."
        ),
        parent = e
      )
    }
  )
  structure(list(coeffs = coeffs, points = pts, sigma = sigma),
    class = "gaussian_rbf_interp"
  )
}


#' Evaluate a Gaussian radial basis function interpolant
#'
#' @param object an object of class `"gaussian_rbf_interp"`.
#' @param newdata a two-column matrix of points.
#' @param ... not used.
#' @returns The values of the interpolant at `newdata`.
#' @noRd
#' @export
predict.gaussian_rbf_interp <- function(object, newdata, ...) {
  distances <- cross_distances(newdata, object$points)
  A <- rbf_gaussian(distances, object$sigma)
  A %*% object$coeffs
}

#' Hierarchical radial basis function interpolation of a surface
#'
#' A simplified version of the algorithm of Pouderoux et al. (2004): the
#' points are split into overlapping boxes (see `boxes()`), with a Gaussian
#' radial basis function interpolant (`gaussian_rbf_interp()`) in each box,
#' blended by `predict.terrainInterp()`. Used by `distance_surface()`.
#'
#' @inheritParams gaussian_rbf_interp
#' @inheritParams boxes
#' @returns An object of class `"terrain_interp"`, a list with the interpolant
#'   of each box (`models`) and the boxes (`boxes`).
#' @noRd
terrain_interp <- function(pts, z, depth, delta, sigma = 0.5) {
  z <- as.vector(z)
  nb_boxes <- (2^depth)^2
  ## build boxes
  myboxes <- boxes(pts, depth, delta)
  ## assign points to boxes
  membership <- matrix(NA, ncol = nb_boxes, nrow = nrow(pts))
  for (i in 1:nb_boxes) {
    membership[, i] <- inbox(myboxes[i, ], pts)
  }
  ## compute a rbf model for each box
  models <- vector("list", nb_boxes)
  for (i in 1:nb_boxes) {
    models[[i]] <- gaussian_rbf_interp(pts[membership[, i], ],
      z[membership[, i]],
      sigma = sigma
    )
  }
  structure(list(models = models, boxes = myboxes), class = "terrain_interp")
}

#' Evaluate a hierarchical radial basis function interpolant
#'
#' @param object an object of class `"terrain_interp"`.
#' @param newdata a two-column matrix of points.
#' @param ... not used.
#' @returns The values of the interpolant at `newdata`: the mean of the
#'   values of the interpolants of the boxes that contain each point,
#'   weighted by the blending function `v_two()` of the position of the
#'   point in each box.
#' @noRd
#' @export
predict.terrain_interp <- function(object, newdata, ...) {
  result <- rep(0, nrow(newdata))
  weights <- rep(0, nrow(newdata))
  nb_boxes <- nrow(object$boxes)
  for (i in 1:nb_boxes) {
    ## get points falling in this box
    members <- inbox(object$boxes[i, ], newdata)
    ## predictions for those points
    predicted <- predict(object$models[[i]], newdata[members, ])
    ## weights
    delta <- v_two(dbox(object$boxes[i, ], newdata[members, ]))
    result[members] <- result[members] + delta * predicted
    weights[members] <- weights[members] + delta
  }
  result / weights
}
