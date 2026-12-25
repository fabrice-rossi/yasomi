#' Gradient field of a self-organising map
#'
#' `gradient_field()` computes the gradient field of a fitted
#' self-organising map (Pölzlbauer, Dittenbach and Rauber, 2006): one
#' vector per unit, pointing towards the units whose prototypes are the
#' closest to its own, that is towards the centre of its cluster, and long
#' where the prototypes on one side of the unit differ much more from its
#' own than those on the other side. Turned by a right angle, the vectors
#' draw the borders between the clusters (the borderlines). The width
#' `sigma` of the kernel sets the scale of the structure shown: small, the
#' local differences, as the u-matrix; large, the main clusters only.
#'
#' The vector \eqn{a_i} of unit \eqn{i} is computed from the distances
#' \eqn{d(m_i, m_j)} between its prototype and those of the other units
#' \eqn{j}, weighted by the kernel \eqn{h(d_{ij})} of their distance on the
#' prior structure and split along the two axes of the map. Let
#' \eqn{\alpha_{ij}} be the direction from unit \eqn{i} to unit \eqn{j},
#' and \eqn{\omega_{ij} = h(d_{ij}) \cos \alpha_{ij}} along the horizontal
#' axis (\eqn{\sin} along the vertical one). The weighted distances to the
#' units on either side are
#' \deqn{\rho^+_i = \sum_{\omega_{ij} > 0} \omega_{ij} d(m_i, m_j), \quad
#'   \rho^-_i = \sum_{\omega_{ij} < 0} |\omega_{ij}| d(m_i, m_j),}{rho+_i =
#'   sum_{omega_ij > 0} omega_ij d(m_i, m_j), rho-_i = sum_{omega_ij < 0}
#'   |omega_ij| d(m_i, m_j),}
#' and \eqn{\omega^+_i} and \eqn{\omega^-_i} are the sums of the weights
#' \eqn{|\omega_{ij}|} on either side. They give the component
#' \deqn{a_i = \frac{\rho^-_i \omega^+_i - \rho^+_i \omega^-_i}{\rho^+_i +
#'   \rho^-_i},}{a_i = (rho-_i omega+_i - rho+_i omega-_i) / (rho+_i +
#'   rho-_i),}
#' negative when the prototypes on the positive side differ more (0 when
#' the prototypes of the neighbourhood are all equal). When both sides
#' hold units, \eqn{a_i = \omega^+_i \omega^-_i (\rho^-_i / \omega^-_i -
#' \rho^+_i / \omega^+_i) / (\rho^+_i + \rho^-_i)}{a_i = omega+_i omega-_i
#' (rho-_i / omega-_i - rho+_i / omega+_i) / (rho+_i + rho-_i)}: the
#' component compares the weighted mean distances between the prototype of
#' the unit and those of the units on either side, \eqn{\rho^+_i /
#' \omega^+_i}{rho+_i / omega+_i} and \eqn{\rho^-_i / \omega^-_i}{rho-_i /
#' omega-_i}. Inside a sheet, both sides weigh the same, \eqn{\omega^+_i =
#' \omega^-_i = \omega_i}{omega+_i = omega-_i = omega_i}, and the component
#' is the relative contrast between the two sides, \eqn{(\rho^-_i -
#' \rho^+_i) / (\rho^+_i + \rho^-_i)}{(rho-_i - rho+_i) / (rho+_i +
#' rho-_i)}, between -1 and 1, times their weight \eqn{\omega_i}{omega_i}.
#' Near the edges of a sheet, the side beyond the edge weighs less, as it
#' holds fewer units: the means keep the vectors from pointing out of the
#' map, as sums would. On the edge, the component across it is 0, and the
#' vectors of the units of the edge lie along it. The paper prints the
#' Gaussian kernel without its minus sign and the numerator of \eqn{a_i}
#' with a plus sign: both are corrected here, as in the SOMToolbox of TU
#' Wien. The vectors do not change when all the distances between
#' prototypes are multiplied by the same number: they show the contrast
#' between the two sides of a unit, the u-matrix ([u_matrix()]) the size of
#' the gaps.
#'
#' A GTM has no gradient field: the magnification factors of its mapping
#' show its clusters (see [magnification()]), and `gradient_field()` stops
#' with an error of class `"yasomi_error_unsupported"`.
#'
#' The kernels are those of [som_model()] (see its section "Neighbourhood
#' kernels"), on the distances of the prior structure, at the radius
#' \eqn{r = \sigma \sqrt{2 \ln 100} - 1}{r = sigma sqrt(2 log(100)) - 1}
#' where the Gaussian kernel is \eqn{\exp(-d^2 / (2 \sigma^2))}{exp(-d^2 /
#' (2 sigma^2))}: the linear kernel then vanishes at about \eqn{3 \sigma},
#' and the zero-one kernel keeps the units within about \eqn{3 \sigma - 1}.
#' The paper recommends a Gaussian kernel whose `sigma` is about one sixth
#' of the number of units along the shorter side of the map, the default
#' here (one sixth of the number of units of a line or a ring). On a
#' cylinder or a torus, the direction from a unit to another is that of the
#' nearest copy of the other unit, through the edges that wrap (shared
#' equally between copies at the same distance), and the map has no edge
#' there.
#'
#' On a sphere ([som_sphere()]), the direction from a unit to another is
#' the initial direction of the shortest great-circle arc between them, in
#' the plane tangent to the sphere at the unit (none towards its
#' antipode), and the default `sigma` is one sixth of the diameter of the
#' sphere, half a great circle, about that of a sheet of as many units in
#' the ratio 3 : 2. A sphere has no frame defined everywhere: east and
#' north are not defined at the poles, and depend on the centre of the map
#' (see [with_projection()]). The vector of the paper depends on the
#' orientation of its two axes, by up to a fifth of the longest vector:
#' turned, the axes split the units into other halves. The vector of a unit
#' of a sphere therefore averages the components along six axes spread over
#' half a turn, \eqn{(1/3) \sum_{k=0}^{5} a_i(\theta_k) u(\theta_k)}{(1/3)
#' sum_k a_i(theta_k) u(theta_k)}, where \eqn{a_i(\theta)}{a_i(theta)} is
#' the component along the axis of angle \eqn{\theta_k = k \pi / 6}{theta_k
#' = k pi / 6}, computed as above, and \eqn{u(\theta)}{u(theta)} the unit
#' vector of the axis (with two axes, the formula gives the vector of the
#' paper). It depends on the frame by less than 1% of the longest vector.
#' The vectors are tangent to the sphere, given in the coordinates of the
#' `sphere` component of the grid, and drawn on the map by their chords:
#' towards the image of the point half the mean edge away along their
#' great circle, with their length. The two units whose cells are the
#' bands of the poles of the map have no direction on the map: every
#' direction leaves a pole along a meridian, which the band stretches into
#' a line.
#'
#' The distances between prototypes are those of the training (see
#' [prototype_distances()]), so that the field is defined for every type
#' of map. For maps fitted to vector data, `variables` restricts them to
#' some variables (the field of the "sub-map" of these variables), or
#' gives a list of disjoint groups of variables, one field per group, from
#' the distances on the variables of the group: the vectors of a group are
#' then multiplied by its share of the variables, \eqn{|S_k| / \sum_l
#' |S_l|} (equation 18 of the paper), as the vectors do not depend on the
#' scale of the distances. Groups whose vectors point in the same
#' directions induce the same structure on the map; groups whose vectors
#' differ explain different parts of it.
#'
#' @param x a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @param sigma `NULL` (default: one sixth of the number of units along the
#'   shorter side of the map, or of the diameter of a sphere) or the width
#'   of the kernel, a positive number in units of the prior structure (see
#'   Details).
#' @param neighbourhood the kernel, `"gaussian"` (default), `"linear"` or
#'   `"zero_one"` (see Details).
#' @param variables `NULL` (default: all the variables, or the distances of
#'   any map), the names or indices of the variables of the field, or a
#'   list of disjoint groups of such names or indices, one field per group
#'   (maps fitted to vector data only; the original variables of a map
#'   fitted to reduced data, see [reduced_data()]).
#' @returns A data frame with one row per unit (and per group of
#'   variables) and columns `unit`, `x` and `y` (the position of the unit
#'   in the coordinates of the prior structure), `dx` and `dy` (the
#'   components of its vector; on a sphere, the vector drawn on the map, 0
#'   at the units of the bands of the poles), on a sphere `tx`, `ty` and
#'   `tz` (the tangent vector, in the coordinates of the `sphere` component
#'   of the grid) and, for a list of groups, `group` (a factor, named after
#'   the names of the list, `"group 1"`, `"group 2"`, ... by default), with
#'   the width of the kernel as attribute `sigma`.
#' @references Pölzlbauer, G., Dittenbach, M. and Rauber, A. (2006)
#'   Advanced visualization of self-organizing maps with vector fields,
#'   *Neural Networks*, 19(6--7), 911--922.
#' @seealso [autoplot.som_fit()] to display it (`type = "gradient"`).
#' @family plotting data
#' @examples
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
#' field <- gradient_field(map)
#' attr(field, "sigma")
#' head(field)
#' # a larger scale
#' head(gradient_field(map, sigma = 2))
#' # the fields of the sepals and of the petals
#' groups <- list(
#'   sepal = c("Sepal.Length", "Sepal.Width"),
#'   petal = c("Petal.Length", "Petal.Width")
#' )
#' head(gradient_field(map, variables = groups))
#' # on a sphere, the tangent vectors too
#' sphere <- fit(som_model(som_sphere(3)), X)
#' head(gradient_field(sphere))
#' @export
gradient_field <- function(x, sigma = NULL,
                           neighbourhood = c("gaussian", "linear", "zero_one"),
                           variables = NULL) {
  check_som_fit(x)
  check_no_gtm(x, "gradient field")
  neighbourhood <- rlang::arg_match(neighbourhood)
  field <- field_values(x, sigma, neighbourhood, variables)
  frame <- field_frame(x$model$grid, field)
  attr(frame, "sigma") <- field$sigma
  frame
}

#' Gradient fields as a data frame
#'
#' @param grid the prior structure of the map.
#' @param field the gradient fields (see `field_values()`).
#' @returns The data frame of `gradient_field()`, without its attribute: the
#'   vectors of each field multiplied by its weight.
#' @noRd
field_frame <- function(grid, field) {
  sphere <- is_sphere(grid)
  pieces <- Map(function(vectors, weight) {
    vectors <- unname(vectors) * weight
    if (!sphere) {
      return(unit_values_frame(grid, dx = vectors[, 1], dy = vectors[, 2]))
    }
    offsets <- sphere_offsets(grid, vectors)
    unit_values_frame(grid,
      dx = offsets[, 1], dy = offsets[, 2],
      tx = vectors[, 1], ty = vectors[, 2], tz = vectors[, 3]
    )
  }, field$vectors, field$weights)
  frame <- do.call(rbind, pieces)
  rownames(frame) <- NULL
  if (!is.null(field$groups)) {
    frame$group <- factor(
      rep(field$groups, each = grid$size),
      levels = field$groups
    )
  }
  frame
}

#' Vectors of the gradient fields of a map
#'
#' @param object a fitted map.
#' @param sigma `NULL` or the width of the kernel.
#' @param neighbourhood the name of the kernel.
#' @param variables `NULL`, names or indices of variables, or a list of
#'   groups of them (see `gradient_field()`).
#' @param arg the name of the argument of the map, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `vectors`, a list of matrices (the vectors of the
#'   units, one matrix per field, not weighted: their two components on a
#'   flat grid, the tangent vectors in the coordinates of `grid$sphere` on
#'   a sphere), `weights` (the weight of each field, its share of the
#'   variables), `groups` (the names of the groups, `NULL` when `variables`
#'   is not a list) and `sigma`.
#' @noRd
field_values <- function(object, sigma, neighbourhood, variables,
                         arg = "x", call = rlang::caller_env()) {
  grid <- object$model$grid
  if (is.null(sigma)) {
    sigma <- default_sigma(grid)
  } else {
    check_number(sigma, positive = TRUE, call = call)
  }
  if (is.null(variables)) {
    distances <- list(unname(as.matrix(prototype_distances(object))))
    shares <- 1
    groups <- NULL
  } else {
    selected <- field_variables(object, variables, arg, call)
    distances <- lapply(selected, function(columns) {
      unname(as.matrix(stats::dist(original_prototypes(object, columns))))
    })
    sizes <- lengths(selected)
    shares <- if (is.list(variables)) sizes / sum(sizes) else 1
    groups <- if (is.list(variables)) names(selected)
  }
  ## by blocks of units: the vector of a unit depends on its row of the
  ## weights and of the distances only, and the matrices of all the pairs
  ## of units are large on a large map
  size <- grid$size
  block <- max(1L, 2^20 %/% size)
  parts <- lapply(seq(1L, size, by = block), function(start) {
    rows <- seq(start, min(size, start + block - 1L))
    weights <- field_weights(grid, sigma, neighbourhood, rows)
    lapply(distances, function(d) {
      field_vectors(d[rows, , drop = FALSE], weights)
    })
  })
  vectors <- lapply(seq_along(distances), function(g) {
    do.call(rbind, lapply(parts, `[[`, g))
  })
  list(vectors = vectors, weights = shares, groups = groups, sigma = sigma)
}

#' Variables of gradient fields
#'
#' @param object a fitted map.
#' @param variables names or indices of variables, or a list of groups of
#'   them.
#' @param arg the name of the argument of the map, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns A list of vectors of indices of variables, a single one when
#'   `variables` is not a list, named after the groups otherwise.
#' @noRd
field_variables <- function(object, variables, arg, call) {
  if (!inherits(object, "som_numeric")) {
    cli::cli_abort(
      c("{.arg variables} needs a map fitted to vector data",
        "x" = "{.arg {arg}} is a map of class {.cls {class(object)[1]}},
               whose prototypes are not vectors."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  names <- original_variable_names(object)
  if (!is.list(variables)) {
    return(list(select_variables(variables, names, call)))
  }
  if (length(variables) == 0L) {
    cli::cli_abort(
      c("{.arg variables} must hold at least one group of variables",
        "x" = "{.arg variables} is an empty list."
      ),
      call = call
    )
  }
  selected <- lapply(variables, select_variables, names = names, call = call)
  shared <- unique(names[unlist(selected)][duplicated(unlist(selected))])
  if (length(shared) > 0L) {
    cli::cli_abort(
      c("The groups of {.arg variables} must be disjoint",
        "x" = "In several groups: {.val {shared}}."
      ),
      call = call
    )
  }
  groups <- names(variables) %||% character(length(variables))
  unnamed <- is.na(groups) | groups == ""
  groups[unnamed] <- paste("group", which(unnamed))
  if (anyDuplicated(groups) > 0L) {
    cli::cli_abort(
      c("The groups of {.arg variables} must have distinct names",
        "x" = "Repeated: {.val {unique(groups[duplicated(groups)])}}."
      ),
      call = call
    )
  }
  names(selected) <- groups
  selected
}

#' Default width of the kernel of a gradient field
#'
#' @param grid a prior structure.
#' @returns One sixth of the number of units along the shorter side of a
#'   flat grid, sides of a single unit left out (1/6 for a single unit), or
#'   of the diameter of a sphere (half a great circle): about the width of
#'   a sheet of as many units in the ratio 3 : 2.
#' @noRd
default_sigma <- function(grid) {
  if (is_sphere(grid)) {
    return(grid$diam / 6)
  }
  sides <- c(grid$xdim, grid$ydim)
  sides <- sides[sides > 1]
  if (length(sides) == 0L) 1 / 6 else min(sides) / 6
}

#' Weights of the units in the gradient field of each unit
#'
#' @param grid a prior structure.
#' @param sigma the width of the kernel.
#' @param neighbourhood the name of the kernel.
#' @param rows the units whose fields are computed, all by default.
#' @returns A list with two matrices `u` and `v`, one row per unit of
#'   `rows` and one column per unit: the kernel of the distance between
#'   units `i` and `j` on the grid times the cosine (`u`) or the sine (`v`)
#'   of the direction from `i` to `j`, 0 for `i = j`; `axes`, the number of
#'   axes of the field (2, those of the paper, on a flat grid; 6 on a
#'   sphere, see `field_vectors()`); `basis`, `NULL` on a flat grid, the
#'   tangent frames of the units of `rows` on a sphere, in which the
#'   directions are given (see `tangent_basis()`).
#' @noRd
field_weights <- function(grid, sigma, neighbourhood,
                          rows = seq_len(grid$size)) {
  ## the radius of the kernels of som_model() at which the Gaussian kernel
  ## is exp(-d^2 / (2 sigma^2))
  radius <- sigma * sqrt(2 * log(100)) - 1
  kernel <- switch(neighbourhood,
    gaussian = kernel_gaussian,
    linear = kernel_linear,
    zero_one = kernel_zero_one
  )
  influences <- kernel(radius, unname(grid$dist[rows, , drop = FALSE]))
  influences[cbind(seq_along(rows), rows)] <- 0
  if (is_sphere(grid)) {
    basis <- lapply(tangent_basis(grid$sphere), function(e) {
      e[rows, , drop = FALSE]
    })
    directions <- sphere_directions(grid$sphere, basis)
    axes <- 6L
  } else {
    basis <- NULL
    directions <- grid_directions(grid, rows)
    axes <- 2L
  }
  list(
    u = influences * directions$u, v = influences * directions$v,
    axes = axes, basis = basis
  )
}

#' Directions between the units of a sphere
#'
#' The direction of unit `j` seen from unit `i` is the initial direction of
#' the shortest great-circle arc from `i` to `j`, \eqn{p_j - (p_i \cdot
#' p_j) p_i}{p_j - (p_i . p_j) p_i}, normalised; its antipode has none
#' (every great circle through both points is shortest), as the copies at
#' the same distance on a torus average to none.
#'
#' @param points a three-column matrix of the points of the units, on the
#'   unit sphere.
#' @param basis the tangent frames of some of the points, those of the
#'   units `i` (see `tangent_basis()`).
#' @returns A list of two matrices `u` and `v`, one row per frame and one
#'   column per point: the components of the direction from unit `i` to
#'   unit `j` on the two vectors of the frame of `i`, 0 for `i = j` and for
#'   the antipodes.
#' @noRd
sphere_directions <- function(points, basis) {
  ## p_j is p_i times a number plus its tangent part, whose components
  ## on the frame of p_i are e1_i . p_j and e2_i . p_j
  u <- tcrossprod(basis$e1, points)
  v <- tcrossprod(basis$e2, points)
  lengths <- sqrt(u^2 + v^2)
  defined <- lengths > 1e-9
  u <- ifelse(defined, u / lengths, 0)
  v <- ifelse(defined, v / lengths, 0)
  list(u = unname(u), v = unname(v))
}

#' Directions between the units of a flat grid
#'
#' @param grid a flat prior structure.
#' @param rows the units `i` whose directions are computed, all by default.
#' @returns A list of two matrices `u` and `v`, one row per unit of `rows`
#'   and one column per unit: the cosine and the sine of the direction from
#'   unit `i` to unit `j`, towards the nearest copy of `j` on a grid that
#'   wraps (the mean of the directions to the copies at the same smallest
#'   distance), 0 for `i = j`.
#' @noRd
grid_directions <- function(grid, rows = seq_len(grid$size)) {
  shifts <- grid_shifts(grid)
  pts <- unname(grid$pts)
  offsets <- lapply(seq_len(nrow(shifts)), function(k) {
    dx <- outer(pts[rows, 1], pts[, 1] + shifts[k, 1], function(a, b) b - a)
    dy <- outer(pts[rows, 2], pts[, 2] + shifts[k, 2], function(a, b) b - a)
    list(dx = dx, dy = dy, length = sqrt(dx^2 + dy^2))
  })
  nearest <- Reduce(pmin, lapply(offsets, `[[`, "length"))
  u <- v <- count <- array(0, dim(nearest))
  for (offset in offsets) {
    ## the copies at the smallest distance, up to the rounding errors
    tied <- which(abs(offset$length - nearest) < 1e-8 & nearest > 0)
    count[tied] <- count[tied] + 1
    u[tied] <- u[tied] + offset$dx[tied] / offset$length[tied]
    v[tied] <- v[tied] + offset$dy[tied] / offset$length[tied]
  }
  count[count == 0] <- 1
  list(u = u / count, v = v / count)
}

#' Vectors of a gradient field
#'
#' The component \eqn{a(\theta)} of the vector of a unit along the axis of
#' angle \eqn{\theta} compares the units on either side of the axis
#' (equations 11 to 16 of Pölzlbauer et al., 2006, with the sign of the
#' numerator corrected, for any axis). The vector of `K` axes spread over
#' half a turn is \eqn{(2 / K) \sum_k a(\theta_k) u_{\theta_k}}{(2 / K)
#' sum_k a(theta_k) u(theta_k)}, \eqn{\theta_k = k \pi / K}{theta_k = k pi
#' / K}: with two axes, the vector of the paper, exactly; with six, the
#' vector hardly depends on the frame (by less than 1% of the longest
#' vector, against up to a fifth with two axes), which a sphere needs, as
#' it has no frame defined everywhere.
#'
#' @param distances the square matrix of the distances between the
#'   prototypes.
#' @param weights the weights of the units in the field of each unit, the
#'   number of axes and the frames of the units (see `field_weights()`).
#' @returns A matrix, the vector of each unit: its two components on a flat
#'   grid; on a sphere, the tangent vector, in the coordinates of the
#'   points of the units (three columns).
#' @noRd
field_vectors <- function(distances, weights) {
  component <- function(omega) {
    plus <- pmax(omega, 0)
    minus <- pmax(-omega, 0)
    rho_plus <- rowSums(plus * distances)
    rho_minus <- rowSums(minus * distances)
    total <- rho_plus + rho_minus
    value <- (rho_minus * rowSums(plus) - rho_plus * rowSums(minus)) / total
    ## equal prototypes around the unit, or no unit in its neighbourhood
    value[total == 0] <- 0
    value
  }
  axes <- weights$axes
  field <- matrix(0, nrow(distances), 2L)
  for (k in seq_len(axes) - 1L) {
    ## cospi() and sinpi() are exact at the right angle: two axes give the
    ## components of the paper exactly
    cosine <- cospi(k / axes)
    sine <- sinpi(k / axes)
    a <- component(cosine * weights$u + sine * weights$v)
    field <- field + cbind(a * cosine, a * sine)
  }
  field <- field * (2 / axes)
  basis <- weights$basis
  if (is.null(basis)) {
    return(field)
  }
  basis$e1 * field[, 1] + basis$e2 * field[, 2]
}

#' Directions on the map of vectors tangent to a sphere
#'
#' A tangent vector is drawn on the map by its chord: towards the image of
#' the point half the mean edge away along its great circle, with its
#' length. The chord looks at the projection on the scale of the cells,
#' the scale of the drawn arrows, and works for every projection; near the
#' poles of the map, where the projection shears most, the direction of
#' the image of a vector depends on that scale. No direction is given to
#' the two units whose cells are drawn as bands along the top and the
#' bottom of the map (see `pole_units()`): every direction leaves a pole of
#' the map along a meridian, which the band stretches into a line.
#'
#' @param grid a spherical prior structure, with its projection.
#' @param vectors a three-column matrix of vectors tangent to the sphere.
#' @param units the units at which the vectors are tangent.
#' @returns A two-column matrix, the vectors drawn on the map, 0 at the
#'   units of the bands.
#' @noRd
sphere_offsets <- function(grid, vectors, units = seq_len(grid$size)) {
  points <- grid$sphere[units, , drop = FALSE]
  lengths <- sqrt(rowSums(vectors^2))
  directions <- vectors / ifelse(lengths > 0, lengths, 1)
  ## half the mean edge, in radians
  step <- 0.5 * pi / grid$diam
  ## around the longitude of the unit: the arrows of the units near the
  ## cut jut out of the map, as their cells
  targets <- sphere_map(grid, points * cos(step) + directions * sin(step),
    around = sphere_lonlat(grid, points)$lon
  )
  offsets <- targets - grid$pts[units, , drop = FALSE]
  norms <- sqrt(rowSums(offsets^2))
  offsets <- offsets / ifelse(norms > 0, norms, 1) * lengths
  offsets[units %in% pole_units(grid), ] <- 0
  unname(offsets)
}
