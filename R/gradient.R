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
#' prior structure and split along the two axes of the map: with
#' \eqn{\alpha_{ij}} the direction from unit \eqn{i} to unit \eqn{j},
#' \eqn{\omega_{ij} = h(d_{ij}) \cos \alpha_{ij}} along the horizontal axis
#' (\eqn{\sin} along the vertical one), the weighted distances to the units
#' on either side,
#' \deqn{\rho^+_i = \sum_{\omega_{ij} > 0} \omega_{ij} d(m_i, m_j), \quad
#'   \rho^-_i = \sum_{\omega_{ij} < 0} |\omega_{ij}| d(m_i, m_j),}{rho+_i =
#'   sum_{omega_ij > 0} omega_ij d(m_i, m_j), rho-_i = sum_{omega_ij < 0}
#'   |omega_ij| d(m_i, m_j),}
#' and the sums \eqn{\omega^+_i} and \eqn{\omega^-_i} of the weights
#' \eqn{|\omega_{ij}|} on either side give the component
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
#' there. Spherical prior structures ([som_sphere()]) are not supported.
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
#'   shorter side of the map) or the width of the kernel, a positive number
#'   in units of the prior structure (see Details).
#' @param neighbourhood the kernel, `"gaussian"` (default), `"linear"` or
#'   `"zero_one"` (see Details).
#' @param variables `NULL` (default: all the variables, or the distances of
#'   any map), the names or indices of the variables of the field, or a
#'   list of disjoint groups of such names or indices, one field per group
#'   (maps fitted to vector data only).
#' @returns A data frame with one row per unit (and per group of
#'   variables) and columns `unit`, `x` and `y` (the position of the unit
#'   in the coordinates of the prior structure), `dx` and `dy` (the
#'   components of its vector) and, for a list of groups, `group` (a
#'   factor, named after the names of the list, `"group 1"`, `"group 2"`,
#'   ... by default), with the width of the kernel as attribute `sigma`.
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
#' @export
gradient_field <- function(x, sigma = NULL,
                           neighbourhood = c("gaussian", "linear", "zero_one"),
                           variables = NULL) {
  check_som_fit(x)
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
  pieces <- Map(function(vectors, weight) {
    unit_values_frame(grid,
      dx = unname(vectors[, 1]) * weight,
      dy = unname(vectors[, 2]) * weight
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
#' @returns A list with `vectors`, a list of two-column matrices (the
#'   components of the vectors of the units, one matrix per field, not
#'   weighted), `weights` (the weight of each field, its share of the
#'   variables), `groups` (the names of the groups, `NULL` when `variables`
#'   is not a list) and `sigma`.
#' @noRd
field_values <- function(object, sigma, neighbourhood, variables,
                         arg = "x", call = rlang::caller_env()) {
  grid <- object$model$grid
  if (is_sphere(grid)) {
    cli::cli_abort(
      c("{.arg {arg}} must not be a map on a sphere",
        "x" = "The gradient fields are not defined on spherical prior
               structures."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  if (is.null(sigma)) {
    sigma <- default_sigma(grid)
  } else {
    check_number(sigma, positive = TRUE, call = call)
  }
  weights <- field_weights(grid, sigma, neighbourhood)
  if (is.null(variables)) {
    distances <- list(unname(as.matrix(prototype_distances(object))))
    shares <- 1
    groups <- NULL
  } else {
    selected <- field_variables(object, variables, arg, call)
    prototypes <- object$prototypes
    distances <- lapply(selected, function(columns) {
      unname(as.matrix(stats::dist(prototypes[, columns, drop = FALSE])))
    })
    sizes <- lengths(selected)
    shares <- if (is.list(variables)) sizes / sum(sizes) else 1
    groups <- if (is.list(variables)) names(selected)
  }
  list(
    vectors = lapply(distances, field_vectors, weights = weights),
    weights = shares, groups = groups, sigma = sigma
  )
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
  names <- prototype_variable_names(object$prototypes)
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
#' @param grid a flat prior structure.
#' @returns One sixth of the number of units along the shorter side of the
#'   grid, sides of a single unit left out (1/6 for a single unit).
#' @noRd
default_sigma <- function(grid) {
  sides <- c(grid$xdim, grid$ydim)
  sides <- sides[sides > 1]
  if (length(sides) == 0L) 1 / 6 else min(sides) / 6
}

#' Weights of the units in the gradient field of each unit
#'
#' @param grid a flat prior structure.
#' @param sigma the width of the kernel.
#' @param neighbourhood the name of the kernel.
#' @returns A list of two square matrices `u` and `v`: the kernel of the
#'   distance between units `i` and `j` on the grid times the cosine (`u`)
#'   or the sine (`v`) of the direction from `i` to `j`, 0 on the diagonal.
#' @noRd
field_weights <- function(grid, sigma, neighbourhood) {
  ## the radius of the kernels of som_model() at which the Gaussian kernel
  ## is exp(-d^2 / (2 sigma^2))
  radius <- sigma * sqrt(2 * log(100)) - 1
  kernel <- switch(neighbourhood,
    gaussian = kernel_gaussian,
    linear = kernel_linear,
    zero_one = kernel_zero_one
  )
  influences <- kernel(radius, unname(grid$dist))
  diag(influences) <- 0
  directions <- grid_directions(grid)
  list(u = influences * directions$u, v = influences * directions$v)
}

#' Directions between the units of a flat grid
#'
#' @param grid a flat prior structure.
#' @returns A list of two square matrices `u` and `v`, the cosine and the
#'   sine of the direction from unit `i` to unit `j`, towards the nearest
#'   copy of `j` on a grid that wraps (the mean of the directions to the
#'   copies at the same smallest distance), 0 on the diagonal.
#' @noRd
grid_directions <- function(grid) {
  shifts <- grid_shifts(grid)
  pts <- grid$pts
  offsets <- lapply(seq_len(nrow(shifts)), function(k) {
    dx <- outer(pts[, 1], pts[, 1] + shifts[k, 1], function(a, b) b - a)
    dy <- outer(pts[, 2], pts[, 2] + shifts[k, 2], function(a, b) b - a)
    list(dx = dx, dy = dy, length = sqrt(dx^2 + dy^2))
  })
  nearest <- Reduce(pmin, lapply(offsets, `[[`, "length"))
  u <- v <- count <- 0
  for (offset in offsets) {
    ## the copies at the smallest distance, up to the rounding errors
    tied <- abs(offset$length - nearest) < 1e-8 & nearest > 0
    count <- count + tied
    u <- u + ifelse(tied, offset$dx / offset$length, 0)
    v <- v + ifelse(tied, offset$dy / offset$length, 0)
  }
  count[count == 0] <- 1
  list(u = unname(u / count), v = unname(v / count))
}

#' Vectors of a gradient field
#'
#' @param distances the square matrix of the distances between the
#'   prototypes.
#' @param weights the weights of the units in the field of each unit (see
#'   `field_weights()`).
#' @returns A two-column matrix, the components of the vector of each unit
#'   (equations 11 to 16 of Pölzlbauer et al., 2006, with the sign of the
#'   numerator corrected).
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
  cbind(component(weights$u), component(weights$v))
}
