#' Gaussian radial basis function
#'
#' @param r distances.
#' @param sigma the width of the function.
#' @returns \eqn{\exp(-r^2 / (2\sigma^2))}{exp(-r^2 / (2 sigma^2))}.
#' @noRd
rbf_gaussian <- function(r, sigma) {
  exp(-((r / sigma)^2) / 2)
}

#' Blending function of the partition of unity
#'
#' The polynomial of \eqn{C^2} smoothness decreasing from 1 at 0 to 0 at 1,
#' used by `predict.terrain_interp()` (Pouderoux et al., 2004).
#'
#' @param d values in \eqn{[0, 1]}.
#' @returns The values of the polynomial at `d`.
#' @noRd
v_two <- function(d) {
  1 + d^3 * (-10 + d * (15 - 6 * d))
}

#' Points inside each box
#'
#' The points of each box, bounds included, found without testing every
#' point against every box: the points are sorted along the first axis, and
#' the candidates of a box are found by binary search on its bounds.
#'
#' @param boxes a four-column matrix of boxes, one per row, given by their
#'   bounds `c(xmin, ymin, xmax, ymax)`.
#' @param pts a two-column matrix of points.
#' @returns A list with, for each box, the increasing indices of the points
#'   in it.
#' @noRd
box_members <- function(boxes, pts) {
  order_x <- order(pts[, 1])
  sorted_x <- pts[order_x, 1]
  ## the first point not below the lower bound, and the last point not above
  ## the upper bound
  first <- findInterval(boxes[, 1], sorted_x, left.open = TRUE) + 1L
  last <- findInterval(boxes[, 3], sorted_x)
  lapply(seq_len(nrow(boxes)), function(i) {
    if (first[i] > last[i]) {
      return(integer())
    }
    candidates <- order_x[first[i]:last[i]]
    y <- pts[candidates, 2]
    sort(candidates[y >= boxes[i, 2] & y <= boxes[i, 4]])
  })
}

#' Normalised position of points in a box
#'
#' @param box a box, given by its bounds `c(xmin, ymin, xmax, ymax)`.
#' @param pts a two-column matrix of points.
#' @returns For each point, 0 at the centre of the box and 1 on its border,
#'   the argument of the blending function (see `v_two()`).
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
#' @returns A four-column matrix of boxes, one per row, given by their
#'   bounds `c(xmin, ymin, xmax, ymax)`.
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
#' @param z the values at the points: a vector, or a matrix with one row
#'   per point and one column per surface.
#' @param sigma the width of the radial basis functions.
#' @returns An object of class `"gaussian_rbf_interp"`, a list with the
#'   coefficients of the interpolant (`coeffs`, a matrix with one column per
#'   surface), `pts` (as `points`) and `sigma`, for
#'   `predict.gaussian_rbf_interp()`.
#' @noRd
gaussian_rbf_interp <- function(pts, z, sigma = 0.5) {
  ptdist <- as.matrix(dist(pts), diag = 0)
  A <- rbf_gaussian(ptdist, sigma)
  coeffs <- tryCatch(
    solve(A, as.matrix(z)),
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
#' @returns The values of the interpolant at `newdata`, a matrix with one
#'   row per point and one column per surface.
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
#' blended by `predict.terrain_interp()`. Used by the smooth component
#' planes (see `unit_surface()`).
#' A box that holds no point interpolates the `nearest` points closest to
#' its centre, which it extrapolates (#162). A corner of the rectangle
#' around the outline of a sphere (see `sphere_surface()`) is such a box.
#'
#' @inheritParams gaussian_rbf_interp
#' @inheritParams boxes
#' @param nearest the number of points of the interpolant of an empty box.
#' @param region the points whose bounding box the boxes cover, by default
#'   `pts`: those of all the units when the values of some are missing (see
#'   `unit_surface()`).
#' @returns An object of class `"terrain_interp"`, a list with the interpolant
#'   of each box (`models`), the boxes (`boxes`) and whether `z` is a
#'   vector (`vector`).
#' @noRd
terrain_interp <- function(pts, z, depth, delta, sigma = 0.5, nearest = 10,
                           region = pts) {
  vector <- is.null(dim(z))
  z <- as.matrix(z)
  nb_boxes <- (2^depth)^2
  ## build boxes
  myboxes <- boxes(region, depth, delta)
  ## assign points to boxes
  membership <- box_members(myboxes, pts)
  ## compute a rbf model for each box
  models <- vector("list", nb_boxes)
  for (i in 1:nb_boxes) {
    members <- membership[[i]]
    if (length(members) == 0L) {
      centre <- (myboxes[i, 1:2] + myboxes[i, 3:4]) / 2
      squared <- (pts[, 1] - centre[1])^2 + (pts[, 2] - centre[2])^2
      members <- order(squared)[seq_len(min(nearest, nrow(pts)))]
    }
    models[[i]] <- gaussian_rbf_interp(pts[members, , drop = FALSE],
      z[members, , drop = FALSE],
      sigma = sigma
    )
  }
  structure(list(models = models, boxes = myboxes, vector = vector),
    class = "terrain_interp"
  )
}

#' Evaluate a hierarchical radial basis function interpolant
#'
#' @param object an object of class `"terrain_interp"`.
#' @param newdata a two-column matrix of points.
#' @param ... not used.
#' @returns The values of the interpolant at `newdata`: the mean of the
#'   values of the interpolants of the boxes that contain each point,
#'   weighted by the blending function `v_two()` of the position of the
#'   point in each box. A vector when the interpolant was built on a vector,
#'   otherwise a matrix with one row per point and one column per surface.
#' @noRd
#' @export
predict.terrain_interp <- function(object, newdata, ...) {
  surfaces <- ncol(object$models[[1]]$coeffs)
  result <- matrix(0, nrow(newdata), surfaces)
  weights <- rep(0, nrow(newdata))
  nb_boxes <- nrow(object$boxes)
  membership <- box_members(object$boxes, newdata)
  for (i in 1:nb_boxes) {
    ## get points falling in this box
    members <- membership[[i]]
    ## predictions for those points
    points <- newdata[members, , drop = FALSE]
    predicted <- predict(object$models[[i]], points)
    ## weights
    delta <- v_two(dbox(object$boxes[i, ], points))
    result[members, ] <- result[members, ] + delta * predicted
    weights[members] <- weights[members] + delta
  }
  result <- result / weights
  if (object$vector) as.vector(result) else result
}

#' Values smoothed by a Gaussian kernel
#'
#' The Nadaraya-Watson estimate: at each target, the mean of the values
#' weighted by a Gaussian of the distances from the target to their
#' centres. The targets are taken by tiles of side 8, each with the centres
#' closer than six standard deviations to it (see `near_centres()`): the
#' others weigh less than 1.5e-8 times a centre at the target.
#'
#' @param targets the points where the values are smoothed, one per row.
#' @param centres the points of the values, in the coordinates of
#'   `targets`.
#' @param values a matrix of values, one row per centre.
#' @param sd the standard deviation of the Gaussian.
#' @param periods the period of each axis, `Inf` when it does not wrap: the
#'   distances along an axis that wraps are chords (see `chord()`).
#' @returns A matrix with one row per target and one column per column of
#'   `values`.
#' @noRd
kernel_smooth <- function(targets, centres, values, sd,
                          periods = rep(Inf, ncol(targets))) {
  tiles <- split(
    seq_len(nrow(targets)),
    lapply(seq_len(ncol(targets)), function(axis) floor(targets[, axis] / 8)),
    drop = TRUE
  )
  smoothed <- matrix(0, nrow(targets), ncol(values))
  for (tile in tiles) {
    near <- near_centres(
      targets[tile, , drop = FALSE], centres, periods, 6 * sd
    )
    for (block in observation_blocks(length(tile), length(near))) {
      rows <- tile[block]
      squared <- 0
      for (axis in seq_len(ncol(targets))) {
        squared <- squared + chord(
          outer(-targets[rows, axis], centres[near, axis], "+"), periods[axis]
        )^2
      }
      weights <- exp(-squared / (2 * sd^2))
      smoothed[rows, ] <- (weights %*% values[near, , drop = FALSE]) /
        rowSums(weights)
    }
  }
  smoothed
}

#' Centres close to a group of points
#'
#' @param points the points, in the coordinates of `centres`.
#' @param centres the centres, one per row.
#' @param periods the period of each axis, `Inf` when it does not wrap.
#' @param cutoff the distance.
#' @returns The indices of the centres whose distance (see `chord()`) to
#'   the box of the points is at most `cutoff`: the others are farther from
#'   every point.
#' @noRd
near_centres <- function(points, centres, periods, cutoff) {
  squared <- 0
  for (axis in seq_along(periods)) {
    low <- min(points[, axis])
    high <- max(points[, axis])
    ## the copies of the centres on an axis that wraps (the points of a
    ## shifted map lie less than a period away from the units)
    copies <- if (is.finite(periods[axis])) periods[axis] * (-2:2) else 0
    gaps <- lapply(copies, function(copy) {
      pmax(low - centres[, axis] - copy, centres[, axis] + copy - high, 0)
    })
    squared <- squared + chord(Reduce(pmin, gaps), periods[axis])^2
  }
  which(squared <= cutoff^2)
}

#' Distances along an axis
#'
#' @param differences differences of coordinates.
#' @param period the period of the axis, `Inf` when it does not wrap.
#' @returns The differences, or on an axis that wraps the chords of the
#'   circle of perimeter `period` (as in `latent_basis()` of a GTM), in
#'   absolute value: increasing with the absolute difference up to half a
#'   period.
#' @noRd
chord <- function(differences, period) {
  if (!is.finite(period)) {
    return(differences)
  }
  period / pi * abs(sin(pi * differences / period))
}
