#' Specify a generative topographic mapping
#'
#' `gtm_model()` specifies a generative topographic mapping (GTM, Bishop,
#' Svensén and Williams, 1998), the probabilistic counterpart of the
#' self-organising map, which [fit()] then fits to vector data,
#' dissimilarities or a kernel ([fit.gtm_model()]). The units of the prior
#' structure are the points of a latent space, mapped smoothly into the
#' space of the data; each one is the centre of a Gaussian of the data, and
#' the fitted mapping is a map of the data, displayed and measured as a
#' self-organising map.
#'
#' @section The model:
#' Each unit \eqn{k} of the prior structure `grid` is a point \eqn{x_k} of
#' the latent space, mapped to the prototype \eqn{y_k = W^T \phi(x_k)}{y[k]
#' = t(W) phi(x[k])}: \eqn{\phi}{phi} holds Gaussian radial basis
#' functions, centred on the units of the coarser prior structure `basis`
#' laid over `grid` (see the section "Prior structures"), of common
#' standard deviation \eqn{\sigma}{sigma}, and a constant. The data are
#' modelled by the mixture, with equal priors, of the isotropic Gaussians
#' of variance \eqn{\beta^{-1}}{1 / beta} centred on the prototypes, and
#' the weights \eqn{W} have a Gaussian prior of precision
#' `regularisation`. Few basis functions, or wide ones, give a smooth
#' mapping: the prototypes of neighbouring units are close by construction,
#' without the neighbourhood and its annealing of the self-organising map.
#'
#' The fit maximises the penalised log-likelihood by the EM algorithm (see
#' [fit.gtm_model()]). The best matching unit of an observation is the mode
#' of the posterior distribution of the units given the observation, the
#' unit of largest *responsibility* for it: the measures and the displays of
#' self-organising maps apply to a fitted GTM, which also gives the
#' responsibilities ([responsibilities()]), the posterior means of the
#' observations in the latent space ([posterior_means()]), its
#' log-likelihood ([logLik()][logLik.gtm_fit()]) and its magnification
#' factors ([magnification()]).
#'
#' The prior of the weights shrinks the mapping towards the mean of the
#' data (they are centred during the fit): its strength depends on the
#' scale of the data, which should be scaled (`scaling = "unit_variance"`)
#' unless their variables are comparable. Dissimilarities and kernels are
#' scaled as a whole (see the section "Dissimilarities and kernels" of
#' [fit.gtm_model()]): unless they are scaled already, they should be scaled
#' too.
#'
#' @section Prior structures:
#' The latent points are the positions of the units of `grid` in the
#' layout of [som_grid()] (a sheet, a cylinder, a torus, a line or a ring)
#' or on the sphere of [som_sphere()], and the basis functions those of the
#' units of `basis`, a prior structure of the same kind, coarser in
#' general:
#'
#' - on a sheet or a line, `basis` is stretched over the extent of `grid`
#'   (its first and last units at the corners of `grid`); the topologies of
#'   the two grids may differ;
#' - along a direction that wraps (a cylinder, a torus, a ring), `basis`
#'   must wrap too: it is stretched over the period of `grid`, and the
#'   distance between a latent point and a centre along this direction is
#'   the chord of the circle of the period between them, \eqn{(P / \pi)
#'   |\sin(\pi d / P)|}{(P / pi) |sin(pi d / P)|} for a difference \eqn{d}
#'   of coordinates and a period \eqn{P}, whose Gaussian is the periodic
#'   kernel of MacKay (1998): the mapping is periodic and smooth, whereas
#'   the Gaussian of the distance to the nearest copy of the centre has a
#'   kink half a period away, where the latent points of a regular grid lie
#'   (to our knowledge, the GTM has not been published on cylinders and
#'   tori);
#' - on a sphere, `basis` is a coarser geodesic sphere, and the distance
#'   between a latent point and a centre is the chord between them, whose
#'   Gaussian is the von Mises-Fisher kernel, smooth at the antipode of the
#'   centre, unlike that of the great-circle distance (a spherical GTM was
#'   proposed by Asgarkhanova et al., 2025).
#'
#' The chords are close to the distances along the grid between close
#' points. The distances do not depend on the `distance` of the grids,
#' which only applies to the measures and the displays. The standard
#' deviation \eqn{\sigma}{sigma} of the basis functions is `width` times
#' the mean distance between neighbouring centres, in the units of the
#' distances between the units of `grid`.
#'
#' The latent points sample the latent space: the mixture of the Gaussians
#' centred on their images approximates the density of the GTM, an
#' integral over its uniform latent space. A grid too coarse for the
#' mapping leaves gaps between these Gaussians: the responsibilities
#' concentrate on single units and the variance is overestimated. The
#' prototypes of neighbouring units should be at most about two standard
#' deviations of the noise apart (`prototype_step` in
#' [glance()][glance.gtm_fit()]; [fit.gtm_model()] warns above three),
#' which needs a grid finer than that of a self-organising map of the same
#' data, the more so as the data lie close to the fitted surface. The basis
#' functions, not the size of the grid, set the flexibility of the
#' mapping: by default, `basis` has eight times fewer units than `grid`
#' along each side, rounded up (at least two, three along a side that
#' wraps), and on a sphere eight times fewer subdivisions (at least one),
#' about eight latent points or more per spacing between the centres.
#'
#' @section Initialisation:
#' The initialisations of the self-organising map give the initial
#' prototypes ([som_init_pca()] by default, which lays them in the plane of
#' the first two principal axes of the data), and the weights are fitted to
#' them by least squares, regularised as in the fit. The initial variance
#' \eqn{\beta^{-1}}{1 / beta} is the larger of the variance along the third
#' principal axis of the data and half the mean squared distance between
#' the initial prototypes of neighbouring units, as in Bishop, Svensén and
#' Williams (1998).
#'
#' @param grid the prior structure, the latent points: an object created by
#'   [som_grid()] or [som_sphere()], of two units at least.
#' @param basis the prior structure of the centres of the basis functions,
#'   of the same kind as `grid` (see the section "Prior structures"), or
#'   `NULL` for the default.
#' @param width the standard deviation of the basis functions, relative to
#'   the distance between neighbouring centres.
#' @param regularisation the precision of the Gaussian prior of the
#'   weights of the mapping (\eqn{\alpha}{alpha} in Bishop, Svensén and
#'   Williams, 1998), zero or positive.
#' @param max_iter the maximum number of iterations of the EM algorithm.
#' @param tol the convergence threshold: the fit stops when an iteration
#'   increases the penalised log-likelihood by less than `tol` per
#'   observation (per unit of weight).
#' @param init the initialisation of the prototypes, as for [som_model()]:
#'   an object created by [som_init_pca()], [som_init_random()],
#'   [som_init_layout()] or [som_init_given()], or a matrix of initial
#'   prototypes.
#' @param scaling the scaling of the variables before the fit, as for
#'   [som_model()]: `"none"` (default), `"centre"` or `"unit_variance"`.
#'   Dissimilarities and kernels take `"none"` or `"unit_variance"`, which
#'   scales them as a whole (see the section "Dissimilarities and kernels"
#'   of [fit.gtm_model()]).
#' @param factors,ordered the coding of the factors and of the ordered
#'   factors of the data, as for [som_model()] (see its section "Factors",
#'   and the section "Factors and formulas" of [fit.gtm_model()]). A GTM
#'   also takes `factors = "multinomial"`: the factors are not coded as
#'   numerical variables, but have multinomial distributions whose
#'   probabilities the mapping gives (see the section "Multinomial
#'   factors" of [fit.gtm_model()]).
#' @param dimension for dissimilarities and kernels, the dimension of the
#'   space of the data, or `NULL` for the rank of their embedding in a
#'   Euclidean space (see the section "Dissimilarities and kernels" of
#'   [fit.gtm_model()]). Vector data refuse it: their dimension is their
#'   number of variables.
#' @returns An object of class `"gtm_model"`, a list with components `grid`,
#'   `basis` (the prior structure of the basis functions, the default one
#'   when `basis` is `NULL`), `width`, `regularisation`, `max_iter`, `tol`,
#'   `init`, `scaling`, `factors`, `ordered` and `dimension`.
#' @references Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998)
#'   GTM: the generative topographic mapping, *Neural Computation*, 10(1),
#'   215--234.
#'
#'   Asgarkhanova, F. et al. (2025) Spherical GTM: a new proposition for
#'   visualization of chemical data, *Molecular Informatics*,
#'   \doi{10.1002/minf.202500045}.
#'
#'   MacKay, D. J. C. (1998) Introduction to Gaussian processes, in:
#'   Bishop, C. M. (ed.) *Neural Networks and Machine Learning*, NATO ASI
#'   Series F 168, Springer, pp. 133--165.
#'
#'   Randrianandrasana, M. F., Mumtaz, S. and Nabney, I. T. (2015)
#'   Visualisation of heterogeneous data with the generalised generative
#'   topographic mapping, in: *Proceedings of the 6th International
#'   Conference on Information Visualization Theory and Applications*, pp.
#'   233--238, \doi{10.5220/0005305002330238}.
#' @seealso [fit.gtm_model()] to fit it, [som_model()] for the
#'   self-organising map.
#' @family GTM
#' @examples
#' model <- gtm_model(som_grid(20, 20), scaling = "unit_variance")
#' model
#' # a coarser and wider basis gives a smoother mapping
#' update(model, basis = som_grid(3, 3), width = 2)
#' # on a torus, a basis that wraps in both directions
#' gtm_model(som_grid(12, 8, topology = "hexagonal", wrap = "both"))
#' # for dissimilarities, scaled as a whole
#' gtm_model(som_grid(14, 10), scaling = "unit_variance")
#' @export
gtm_model <- function(grid, basis = NULL, width = 1, regularisation = 0.001,
                      max_iter = 500, tol = 1e-4, init = som_init_pca(),
                      scaling = c("none", "centre", "unit_variance"),
                      factors = c(
                        "balanced", "raw", "standardised", "famd",
                        "multinomial"
                      ),
                      ordered = c("indicators", "integer"),
                      dimension = NULL) {
  check_som_grid(grid)
  if (grid$size < 2L) {
    cli::cli_abort(
      c("{.arg grid} must have at least two units",
        "i" = "Its units are the latent points of the GTM."
      )
    )
  }
  scaling <- rlang::arg_match(scaling)
  factors <- rlang::arg_match(factors)
  ordered <- rlang::arg_match(ordered)
  args <- list(
    basis = basis, width = width, regularisation = regularisation,
    max_iter = max_iter, tol = tol, init = init, scaling = scaling,
    factors = factors, ordered = ordered, dimension = dimension
  )
  if (is.null(basis)) {
    basis <- default_basis(grid)
  } else {
    check_som_grid(basis)
    check_basis(grid, basis)
  }
  check_number(width, positive = TRUE)
  check_number(regularisation)
  check_count(max_iter)
  check_number(tol)
  if (!is.null(dimension)) {
    check_count(dimension)
  }
  init <- as_som_init(init)
  if (inherits(init, "som_init_given")) {
    check_dimension(init$prototypes, grid$size,
      "one row per unit of {.arg grid}",
      arg = "init"
    )
  }
  structure(
    list(
      grid = grid, basis = basis, width = width,
      regularisation = regularisation, max_iter = max_iter, tol = tol,
      init = init, scaling = scaling, factors = factors, ordered = ordered,
      dimension = dimension, args = args
    ),
    class = "gtm_model"
  )
}

#' @rdname gtm_model
#' @param object a GTM specification, created by `gtm_model()`.
#' @param ... for `update()`, the arguments of `gtm_model()` to change, by
#'   name; `NULL` restores the default value of an argument.
#' @export
update.gtm_model <- function(object, ...) {
  args <- updated_arguments(
    object$args, list(...), gtm_model, "gtm_model", "width = 2"
  )
  args$grid <- args$grid %||% object$grid
  rlang::exec(gtm_model, !!!args)
}

#' @export
format.gtm_model <- function(x, ...) {
  rlang::check_dots_empty()
  cli::cli_format_method({
    cli::cli_h2("Generative topographic mapping specification")
    cli::cli_ul()
    gtm_cli_items(x)
    cli::cli_li("Training: EM algorithm, at most {x$max_iter}
                 iteration{?s}, tolerance {.val {x$tol}}.")
    cli::cli_li("Initialisation: {init_description(x$init)}.")
    cli::cli_end()
  })
}

#' @export
print.gtm_model <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Describe the latent space of a GTM with cli
#'
#' Emits cli list items, in a `cli::cli_format_method()` context.
#'
#' @param model a GTM specification.
#' @param type `NULL` for a specification, or the type of the data of a
#'   fitted GTM (see `som_type()`).
#' @param dimension,scale the dimension of the space of the data and the
#'   factor dividing the dissimilarities of a fitted GTM.
#' @param coding the coding of the variables of a fitted GTM, or `NULL`.
#' @returns The value of the last cli call, used for its side effect.
#' @noRd
gtm_cli_items <- function(model, type = NULL, dimension = NULL, scale = 1,
                          coding = NULL) {
  # nolint start: object_usage_linter. Used in a cli message.
  sigma <- signif(latent_basis(model)$sigma, 4)
  functions <- model$basis$size
  embedded <- !is.null(type) && type != "numerical"
  # nolint end
  cli::cli_li("Grid: {grid_description(model$grid)}.")
  if (embedded) {
    cli::cli_li("Data: {type_description(type)}, embedded in {dimension}
                 dimension{?s}.")
  } else if (is.null(type) && !is.null(model$dimension)) {
    cli::cli_li("Dimension of dissimilarities and kernels:
                 {model$dimension}.")
  }
  cli::cli_li("Basis: {functions} Gaussian function{?s} and a constant, on
               a {grid_description(model$basis)}, standard deviation
               {.val {sigma}} (width {.val {model$width}}).")
  cli::cli_li("Regularisation: {.val {model$regularisation}}.")
  if (model$scaling != "none") {
    # nolint next: object_usage_linter. Used in a cli message.
    description <- if (embedded) {
      divisor <- if (type == "kernel") scale^2 else scale
      paste(
        if (type == "kernel") "kernel" else "dissimilarities",
        "divided by", signif(divisor, 4), "(unit mean variance along the
        axes of the embedding)"
      )
    } else if (model$scaling == "centre") {
      "centred variables"
    } else {
      "centred variables of unit variance"
    }
    cli::cli_li("Scaling: {description}.")
  }
  coding_cli_items(model, coding)
}

#' Default basis of a GTM
#'
#' @param grid a prior structure.
#' @returns A prior structure of the same kind, with eight times fewer
#'   units along each side, rounded up (at least two, three along a side
#'   that wraps), or a sphere of eight times fewer subdivisions (at least
#'   one): about eight latent points or more per spacing between its units.
#' @noRd
default_basis <- function(grid) {
  if (is_sphere(grid)) {
    return(som_sphere(max(1L, grid$subdivisions %/% 8L)))
  }
  wrap <- wrap_directions(grid)
  side <- function(units, wraps) {
    if (units == 1) {
      return(1)
    }
    max(if (wraps) 3 else 2, ceiling(units / 8))
  }
  xdim <- side(grid$xdim, wrap[1])
  ydim <- side(grid$ydim, wrap[2])
  if (wrap[2] && grid$topology == "hexagonal" && ydim %% 2 == 1) {
    ydim <- ydim + 1
  }
  som_grid(xdim, ydim,
    topology = grid$topology,
    wrap = if (is.null(grid$wrap)) "none" else grid$wrap
  )
}

#' Check that the basis of a GTM suits its grid
#'
#' @param grid,basis the prior structures of the latent points and of the
#'   centres of the basis functions.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_basis <- function(grid, basis, call = rlang::caller_env()) {
  if (is_sphere(grid) != is_sphere(basis)) {
    cli::cli_abort(
      c("{.arg basis} must be a sphere exactly when {.arg grid} is one",
        "x" = "{.arg grid} is a {grid_description(grid)}, {.arg basis} a
          {grid_description(basis)}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  if (!identical(wrap_directions(grid), wrap_directions(basis))) {
    cli::cli_abort(
      c("{.arg basis} must wrap in the same directions as {.arg grid}",
        "x" = "{.arg grid} is a {grid_description(grid)}, {.arg basis} a
          {grid_description(basis)}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  if (basis$size < 2L) {
    cli::cli_abort(
      c("{.arg basis} must have at least two units",
        "i" = "The width of the basis functions is relative to the
          distance between neighbouring centres."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Basis functions of a GTM at its latent points
#'
#' The Gaussians are those of the distances between the latent points and
#' the centres in the space in which the prior structure lies: along a
#' direction that wraps, the chord of the circle of its period, whose
#' Gaussian is smooth and periodic (the periodic kernel of MacKay, 1998),
#' where the Gaussian of the distance to the nearest copy of the centre has
#' a kink half a period away, where the latent points of a regular grid
#' lie; on a sphere, the chord between the points of the sphere (the von
#' Mises-Fisher kernel), smooth at the antipode of the centre. Both are the
#' plane or great-circle distances for close points, and are measured in
#' the units of the distances between the units of the grid.
#'
#' @param model a GTM specification.
#' @param points `NULL` for the latent points, or other points of the
#'   latent space: a two-column matrix of positions in the layout of
#'   `lattice_positions()` on a flat grid, a three-column matrix of points
#'   of the unit sphere on a sphere.
#' @param derivatives whether to compute the offsets, for the derivatives.
#' @returns A list with components `phi`, the matrix of the values of the
#'   basis functions (one column per function, the last one being the
#'   constant) at the points (one row per point), `sigma`, their
#'   standard deviation, and `offsets`, an array (units x centres x
#'   coordinates) such that the derivative of a basis function at a latent
#'   point along a direction is its value times the offset along the
#'   direction divided by `sigma^2`: two coordinates on a flat grid, the
#'   three coordinates of vectors of the tangent planes on a sphere (`NULL`
#'   with `derivatives = FALSE`).
#' @noRd
latent_basis <- function(model, points = NULL, derivatives = TRUE) {
  grid <- model$grid
  basis <- model$basis
  if (is_sphere(grid)) {
    latent <- points %||% grid$sphere
    scale <- grid$diam / pi
    cosines <- tcrossprod(latent, basis$sphere)
    squared <- scale^2 * (2 - 2 * cosines)
    offsets <- NULL
    if (derivatives) {
      offsets <- array(0, c(nrow(latent), basis$size, 3))
      for (axis in 1:3) {
        ## the component of the centre orthogonal to the latent point
        offsets[, , axis] <- scale * (
          outer(rep(1, nrow(latent)), basis$sphere[, axis]) -
            cosines * latent[, axis]
        )
      }
    }
    sigma <- model$width * grid$diam / basis$diam
  } else {
    latent <- points %||%
      lattice_positions(grid$xdim, grid$ydim, grid$topology)
    centres <- basis_positions(grid, basis)
    periods <- grid_periods(grid)
    offsets <- if (derivatives) array(0, c(nrow(latent), nrow(centres), 2))
    squared <- 0
    for (axis in 1:2) {
      differences <- outer(-latent[, axis], centres[, axis], "+")
      period <- periods[axis]
      if (is.finite(period)) {
        squared <- squared + (period / pi * sin(pi * differences / period))^2
        if (derivatives) {
          offsets[, , axis] <- period / (2 * pi) *
            sin(2 * pi * differences / period)
        }
      } else {
        squared <- squared + differences^2
        if (derivatives) {
          offsets[, , axis] <- differences
        }
      }
    }
    pairs <- neighbour_pairs(basis)
    steps <- sqrt(
      periodic_differences(
        centres[pairs[, 2], 1] - centres[pairs[, 1], 1], periods[1]
      )^2 +
        periodic_differences(
          centres[pairs[, 2], 2] - centres[pairs[, 1], 2], periods[2]
        )^2
    )
    sigma <- model$width * mean(steps)
  }
  list(
    phi = cbind(exp(-squared / (2 * sigma^2)), 1), sigma = sigma,
    offsets = offsets
  )
}

#' Periods of a prior structure
#'
#' @param grid a flat prior structure.
#' @returns The periods of the layout of the grid along its two
#'   coordinates, `Inf` along a direction that does not wrap (see
#'   `grid_shifts()`).
#' @noRd
grid_periods <- function(grid) {
  shifts <- grid_shifts(grid)
  periods <- c(max(shifts[, 1]), max(shifts[, 2]))
  periods[periods == 0] <- Inf
  periods
}

#' Differences along a direction that may wrap
#'
#' @param differences differences of coordinates.
#' @param period the period of the direction, `Inf` if it does not wrap.
#' @returns The differences between the nearest copies, between minus half
#'   and half the period.
#' @noRd
periodic_differences <- function(differences, period) {
  if (is.finite(period)) {
    differences <- differences - period * round(differences / period)
  }
  differences
}

#' Positions of the centres of the basis functions of a flat GTM
#'
#' @param grid,basis the prior structures of the latent points and of the
#'   centres, flat.
#' @returns The positions of the units of `basis` in the layout of `grid`:
#'   stretched over its extent, or over its period along a direction that
#'   wraps, a single row or column of centres being laid at the middle.
#' @noRd
basis_positions <- function(grid, basis) {
  latent <- lattice_positions(grid$xdim, grid$ydim, grid$topology)
  centres <- lattice_positions(basis$xdim, basis$ydim, basis$topology)
  latent_periods <- grid_periods(grid)
  basis_periods <- grid_periods(basis)
  for (axis in 1:2) {
    span <- range(latent[, axis])
    own <- range(centres[, axis])
    if (is.finite(latent_periods[axis])) {
      scale <- latent_periods[axis] / basis_periods[axis]
    } else if (own[2] > own[1]) {
      scale <- (span[2] - span[1]) / (own[2] - own[1])
    } else {
      centres[, axis] <- mean(span)
      next
    }
    centres[, axis] <- span[1] + (centres[, axis] - own[1]) * scale
  }
  centres
}

#' Fit a generative topographic mapping to data
#'
#' The [fit()] method for the specifications created by [gtm_model()]:
#' fits the generative topographic mapping to vector data by the EM
#' algorithm (Bishop, Svensén and Williams, 1998), or to dissimilarities or
#' a kernel (Gisbrecht, Mokbel and Hammer, 2011; see the section
#' "Dissimilarities and kernels").
#'
#' Each iteration computes the responsibilities of the units for the
#' observations given the current mapping (E step), then the weights of the
#' mapping that maximise the expected penalised log-likelihood, by a
#' regularised least squares fit, and the variance of the Gaussians (M
#' step). The responsibilities are computed by blocks of observations, so
#' that the units x observations matrix is never stored. The fit stops when
#' an iteration increases the penalised log-likelihood by less than `tol`
#' per observation, or after `max_iter` iterations, with a warning of class
#' `"yasomi_warning_not_converged"`. The EM algorithm increases the
#' penalised log-likelihood at each iteration, and may stop in a local
#' maximum.
#'
#' The latent points sample the latent space (see the section "Prior
#' structures" of [gtm_model()]): the fit warns that the grid is too coarse
#' for the mapping, with a warning of class `"yasomi_warning_coarse_grid"`,
#' when the prototypes of neighbouring units are more than three standard
#' deviations of the noise apart (the median over the pairs of neighbours,
#' `prototype_step` in [glance()][glance.gtm_fit()]). It warns that the
#' mapping is nearly constant, with a warning of class
#' `"yasomi_warning_collapsed_mapping"`, when all the prototypes lie within
#' half a standard deviation of the noise of their mean: the prior of the
#' mapping is then too strong for the scale of the data, which should be
#' scaled.
#'
#' The optional `weights` of the observations act as replication counts, as
#' for the self-organising map. Missing values (`NA`) are integrated out by
#' the EM algorithm (Bishop, Svensén and Williams, 1998b): the
#' responsibilities use the observed variables only, and the M step the
#' expected values of the missing ones given each unit. Each observation
#' and each variable must have an observed value.
#'
#' The best matching unit of an observation, the unit of its closest
#' prototype, is the mode of its responsibilities: `unit` holds them, so
#' that [predict()][predict.som_numeric()], the quality measures and the
#' displays of a self-organising map apply.
#'
#' @section Factors and formulas:
#' As for a self-organising map (see [fit()][fit.som_model()]), `formula`,
#' a one-sided formula, chooses the variables of a data frame and
#' transforms them (`~ log(gdp) + region`), without interactions, and the
#' factors of the data, their character and logical columns included, are
#' coded by the indicators of their levels. `factors` and `ordered` in
#' [gtm_model()] choose their coding, which sets the weight of a factor
#' against the numerical variables (see the section "Factors" of
#' [som_model()]). The fitted mapping keeps the coding:
#' [predict()][predict.som_numeric()], [responsibilities()],
#' [posterior_means()] and [logLik()][logLik.gtm_fit()] take new data as
#' the training data were given, a level unknown to the map being a
#' missing value (with a warning of class `"yasomi_warning_novel_level"`).
#' A missing factor is integrated out, as the other missing values.
#' [augment()][augment.gtm_fit()] and [tidy()][tidy.som_fit()] give the
#' data and the prototypes in the units of the data, the factors decoded
#' for the first.
#'
#' The Gaussian noise of the model is an approximation for the indicators,
#' which only take two values: the log-likelihood is that of the coded
#' data, to compare only between mappings of the same variables with the
#' same coding. The mapping gives at each point of the latent space the
#' proportions of the levels of a factor, the coordinates of its
#' indicators with their coding undone ([tidy()][tidy.som_fit()] gives
#' those of the units). The mapping is a linear combination of the basis
#' functions: the proportions of the levels of a factor sum to 1 (without
#' missing values), but they can leave the interval from 0 to 1 where the
#' mapping extrapolates, away from the observations.
#' [autoplot()][autoplot.gtm_fit()] draws one plane per variable, a factor
#' by its main level. `factors = "multinomial"` gives the factors a
#' distribution of their own instead (next section).
#'
#' @section Multinomial factors:
#' With `factors = "multinomial"` in [gtm_model()], the model is the
#' generalised GTM of Randrianandrasana, Mumtaz and Nabney (2015), which
#' extends the latent trait model of Kabán and Girolami (2001). The
#' numerical variables keep their Gaussian noise, and each factor has a
#' multinomial distribution: at each point of the latent space, the
#' mapping gives the means of the numerical variables and, through a
#' softmax, the probabilities of the levels of each factor, which lie
#' between 0 and 1 and sum to 1. The variables are independent given the
#' latent point. `scaling` applies to the numerical variables, among them
#' the ordered factors coded by integers (`ordered = "integer"`). Data
#' with factors only have no Gaussian noise, and `beta` is then 1.
#'
#' The EM algorithm is that of the GTM. For the responsibilities of an
#' observation, the Gaussian density of its numerical variables is
#' multiplied by the probabilities of its levels; its missing values,
#' numerical or not, are left out. The update of the means is unchanged.
#' That of the probabilities of a factor has no closed form: each
#' iteration takes ten steps of the quadratic bound of Böhning (1992).
#' Each step solves a linear system and cannot decrease the penalised
#' log-likelihood, where the gradient steps of the papers need a learning
#' rate. `regularisation` is the precision of the prior of all the
#' weights. Where a level never occurs on a part of the map, only this
#' prior keeps the weights of its probabilities finite: [som_tune()]
#' chooses it by the log-likelihood of observations left out.
#'
#' The prototypes hold the means of the numerical variables and the
#' probabilities of the levels, in the columns of their indicators, and
#' [tidy()][tidy.som_fit()] gives them in the units of the data. The
#' functions for fitted maps follow the geometry of the model:
#'
#' - the squared distance between an observation and a prototype is its
#'   deviance: the squared Euclidean distance on the numerical variables,
#'   plus `2 / beta` times minus the logarithm of the probability of each
#'   of its levels. The closest prototype is then the most probable latent
#'   point, and [predict()][predict.som_numeric()], [quantisation_error()]
#'   and the other measures are on this scale;
#' - the distances between prototypes ([prototype_distances()]) and the
#'   magnification factors ([magnification()]) follow the Fisher
#'   information of the model, in the units of the numerical variables:
#'   the probabilities \eqn{p} of a factor count through \eqn{2 \sqrt{p /
#'   \beta}}{2 sqrt(p / beta)}, which gives the Hellinger distance between
#'   two distributions of its levels. Between close prototypes, the
#'   squared distance is the mean increase of the deviance of the
#'   observations drawn from one when they are compared with the other:
#'   both scales agree.
#'
#' No weight sets the balance between the numerical variables and the
#' factors: each variable counts by the logarithm of its density. The
#' factors therefore count for less among many numerical variables, or
#' when the map fits these closely (a large `beta`). The log-likelihood is
#' that of the data themselves, a density of the numerical variables times
#' probabilities of the levels: it cannot be compared with that of a GTM
#' of coded factors, a density of their indicators.
#'
#' @section Dissimilarities and kernels:
#' The relational GTM of Gisbrecht, Mokbel and Hammer (2011) fits the
#' mapping to dissimilarities (a `"dist"` object), and the kernel GTM to a
#' kernel matrix (see [as_kernel_matrix()]). Its prototypes are
#' combinations of the observations, as those of the relational and kernel
#' self-organising maps (see [fit()]): `prototypes` holds their
#' coefficients, one row per unit and one column per observation, which sum
#' to one. The relational formula gives the squared distances between the
#' observations and the prototypes from the squared dissimilarities, or from
#' the distances in the feature space of the kernel. On the Euclidean
#' distances between vectors, or on the kernel of their inner products, the
#' fit is that of the GTM of the vectors.
#'
#' The Gaussians of the model live in a Euclidean space in which the
#' observations are embedded. Its dimension enters the update of the
#' variance and the log-likelihood: `dimension` in [gtm_model()], or by
#' default the rank of the embedding, the number of positive eigenvalues of
#' the doubly centred matrix of the squared dissimilarities (or of the
#' centred kernel) larger than \eqn{10^{-10}}{1e-10} times the largest one.
#' A kernel of full rank, such as a Gaussian kernel, embeds the observations
#' in almost as many dimensions as there are observations, most of which
#' hold little of their variance: the fitted variance is then small and the
#' responsibilities concentrated. A smaller `dimension`, such as the number
#' of axes holding most of the variance, gives the residuals to fewer
#' dimensions, hence a larger variance.
#'
#' Dissimilarities that are not Euclidean have negative eigenvalues: the
#' relational formula can give negative squared distances, replaced by zero
#' with a single warning of class `"yasomi_warning_negative"`, and the
#' magnification factors ignore the directions of negative squared length.
#' [as_kernel_matrix()] corrects their spectrum (`spectrum`).
#'
#' With `scaling = "unit_variance"` in [gtm_model()], the fit runs on the
#' dissimilarities divided by the square root of the mean variance along
#' the axes of the embedding (with the correction of unbiased variances),
#' as the variables of vector data scaled to unit variance; a kernel is
#' divided by the square of this factor. The fitted mapping is then
#' expressed in the units of the data: `beta`, the trace and the distances
#' between the observations and the prototypes are those of the
#' dissimilarities given, and new observations are given unscaled.
#'
#' The prototypes are not vectors: the displays `"components"`,
#' `"prototypes"` (without `values`) and `"projection"` of
#' [autoplot()][autoplot.gtm_fit()] need a GTM of vector data, and
#' [augment()][augment.som_fit()] the data of the observations.
#'
#' @section Principal coordinates:
#' The GTM of the principal coordinates of vector data (see
#' [reduced_data()]) is the GTM of vector data fitted to the coordinates:
#' the cost of an iteration grows with their number, not with the number of
#' variables. Its mapping and its Gaussians live in the subspace of the
#' principal axes, so that its log-likelihood is that of the coordinates.
#' Its prototypes are shown in the original variables, as those of a
#' self-organising map of principal coordinates: the component planes and
#' the glyphs of [autoplot()][autoplot.gtm_fit()], [som_plotly()] and
#' [som_girafe()] draw the original variables. The original observations
#' are not kept: the R squared in the titles of the planes is the share of
#' the variance of the projections of the observations on the principal
#' axes. [predict()][predict.som_numeric()], [responsibilities()],
#' [posterior_means()] and [logLik()][logLik.gtm_fit()] take new data in
#' the original variables. The magnification factors are those of the
#' mapping in the space of the original variables, as the principal axes
#' are orthonormal. The data cannot be scaled by `scaling` in
#' [gtm_model()]: scale them before their reduction.
#'
#' @param object a GTM specification, created by [gtm_model()].
#' @param data the data: a numeric matrix, a data frame (whose factors are
#'   coded, see the section "Factors and formulas"), the principal
#'   coordinates of vector data (see the section "Principal coordinates"),
#'   a `"dist"` object or a kernel matrix (see the section "Dissimilarities
#'   and kernels").
#' @param formula an optional one-sided formula, the variables of `data` (a
#'   data frame) to which the mapping is fitted (see the section "Factors
#'   and formulas").
#' @param ... not used.
#' @param weights optional weights of the observations (see Details).
#' @param keep_data whether the data are stored in the fitted mapping,
#'   which some functions need (e.g. [posterior_means()] and [augment()]
#'   without new data).
#' @param keep_history whether the prototypes of each iteration are stored
#'   in the fitted mapping.
#' @param verbose whether to report the fit at its end, in a message of
#'   class `"yasomi_message_training"`.
#' @returns A fitted mapping, an object of class `"gtm_fit"` (and
#'   `"gtm_numeric"`, `"som_numeric"` and `"som_fit"` for vector data,
#'   after `"som_reduced"` for principal coordinates,
#'   `"gtm_relational"`, `"som_relational"` and `"som_fit"` for
#'   dissimilarities, `"gtm_kernel"`, `"som_kernel"` and `"som_fit"` for a
#'   kernel): a list with the components of a self-organising map fitted to
#'   the same type of data (see [fit()]), whose `trace` has one row per E
#'   step, with columns
#'   `iteration` (0 for the initial mapping), `log_likelihood`,
#'   `penalised_log_likelihood`, `beta`, `error` (the quantisation error of
#'   the best matching units) and `stable` (whether they did not change),
#'   and the components
#'
#'   - `mapping`: the weights \eqn{W} of the mapping, one row per basis
#'     function (the last one for the constant) and one column per variable,
#'     named as the variables, or one column per observation for
#'     dissimilarities and kernels (the coefficients of the prototypes being
#'     \eqn{\Phi W}{Phi W});
#'   - `beta`: the inverse of the variance of the Gaussians;
#'   - `dimension`: the dimension of the space of the data, the number of
#'     variables of vector data (see the section "Dissimilarities and
#'     kernels");
#'   - `scale`: for dissimilarities and kernels, the factor dividing the
#'     dissimilarities during the fit (1 without scaling);
#'   - `reduction`: for principal coordinates, the `rotation`, `centre`,
#'     `sdev` and `variance` of the reduction (see [reduced_data()]);
#'   - `converged`: whether the fit converged before `max_iter` iterations.
#' @references Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998)
#'   GTM: the generative topographic mapping, *Neural Computation*, 10(1),
#'   215--234.
#'
#'   Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998b)
#'   Developments of the generative topographic mapping, *Neurocomputing*,
#'   21(1--3), 203--224.
#'
#'   Böhning, D. (1992) Multinomial logistic regression algorithm, *Annals
#'   of the Institute of Statistical Mathematics*, 44(1), 197--200,
#'   \doi{10.1007/BF00048682}.
#'
#'   Gisbrecht, A., Mokbel, B. and Hammer, B. (2011) Relational generative
#'   topographic mapping, *Neurocomputing*, 74(9), 1359--1371,
#'   \doi{10.1016/j.neucom.2010.12.011}.
#'
#'   Kabán, A. and Girolami, M. (2001) A combined latent class and trait
#'   model for the analysis and visualization of discrete data, *IEEE
#'   Transactions on Pattern Analysis and Machine Intelligence*, 23(8),
#'   859--872, \doi{10.1109/34.946989}.
#'
#'   Randrianandrasana, M. F., Mumtaz, S. and Nabney, I. T. (2015)
#'   Visualisation of heterogeneous data with the generalised generative
#'   topographic mapping, in: *Proceedings of the 6th International
#'   Conference on Information Visualization Theory and Applications*, pp.
#'   233--238, \doi{10.5220/0005305002330238}.
#' @family GTM
#' @examples
#' X <- scale(iris[1:4])
#' gtm <- fit(gtm_model(som_grid(20, 20, topology = "hexagonal")), X)
#' gtm
#' summary(gtm)
#' logLik(gtm)
#' table(predict(gtm, X)$.unit == gtm$unit)
#' # the same mapping from the Euclidean distances
#' relational <- fit(
#'   gtm_model(som_grid(20, 20, topology = "hexagonal")), dist(X)
#' )
#' relational
#' all.equal(relational$prototypes %*% X, gtm$prototypes,
#'   check.attributes = FALSE
#' )
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' ggplot2::autoplot(gtm, colour = iris$Species)
#' @export
fit.gtm_model <- function(object, data, formula = NULL, ..., weights = NULL,
                          keep_data = TRUE, keep_history = FALSE,
                          verbose = FALSE) {
  rlang::check_dots_empty()
  check_flag(keep_data)
  check_flag(keep_history)
  check_flag(verbose)
  call <- rlang::current_env()
  arguments <- formula_first(data, formula)
  data <- prepare_training_data(arguments$data, arguments$formula, object)
  type <- data_type(data)
  if (!type %in% c("numerical", "reduced", "relational", "kernel")) {
    # nolint next: object_usage_linter. Used in a cli message.
    what <- type_description(type)
    cli::cli_abort(
      c("The GTM is implemented for vector data, their principal
        coordinates, dissimilarities and kernels",
        "x" = "{.arg data} holds {what}.",
        "i" = "Fit a self-organising map with {.fn som_model}."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  if (!is.null(weights)) {
    check_weights(weights, data_size(data))
  }
  fitted <- if (type == "numerical") {
    gtm_fit_vectors(object, data, weights, keep_history, call)
  } else if (type == "reduced") {
    gtm_fit_reduced(object, data, weights, keep_history, call)
  } else {
    gtm_fit_coefficients(object, data, weights, keep_history, call)
  }
  result <- fitted$result
  if (verbose) {
    report_gtm(result$trace, result$converged)
  }
  if (!result$converged) {
    cli::cli_warn(
      c("The EM algorithm did not converge in {object$max_iter}
        iteration{?s}",
        "i" = "Increase {.arg max_iter} or {.arg tol} in {.fn gtm_model}."
      ),
      class = "yasomi_warning_not_converged"
    )
  }
  map <- new_som_fit(object, result$prototypes, result$unit, result$trace,
    data = if (keep_data) fitted$data, weights = weights,
    cache = fitted$cache, history = result$history,
    class = fitted$class
  )
  map$scaling <- fitted$scaling
  map$coding <- fitted$coding
  map$multinomial <- fitted$multinomial
  map$mapping <- result$mapping
  map$beta <- result$beta
  map$dimension <- fitted$dimension
  map$scale <- fitted$scale
  map$converged <- result$converged
  map$metric_weights <- fitted$metric_weights
  map$reduction <- fitted$reduction
  check_gtm_spread(map)
  step <- prototype_step(map)
  if (step > 3) {
    # nolint next: object_usage_linter. Used in a cli message.
    distance <- sprintf("%.2f", step)
    cli::cli_warn(
      c("The latent grid is too coarse for the fitted mapping",
        "x" = "The prototypes of neighbouring units are {distance} standard
          deviations of the noise apart (median).",
        "i" = "Use a {.arg grid} with more units, or fewer basis functions,
          in {.fn gtm_model}."
      ),
      class = "yasomi_warning_coarse_grid"
    )
  }
  map
}

#' Fit a GTM to vector data
#'
#' @param model the GTM specification.
#' @param data the data, prepared by `prepare_data()`.
#' @param weights the weights of the observations, or `NULL`.
#' @param keep_history whether to keep the prototypes of each iteration.
#' @param call the environment of the call, for the error messages.
#' @returns A list with components `result` (see `gtm_em()`), `data` (the
#'   scaled data), `class`, `scaling`, `dimension` (the number of
#'   variables), `cache` (empty) and `metric_weights` (`NULL`).
#' @noRd
gtm_fit_vectors <- function(model, data, weights, keep_history, call) {
  if (!is.null(model$dimension)) {
    cli::cli_abort(
      c("{.arg dimension} is for dissimilarities and kernels only",
        "i" = "The dimension of vector data, or of their principal
          coordinates, is their number of columns."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  coding <- attr(data, "coding")
  attr(data, "coding") <- NULL
  scaling <- data_scaling(data, weights, model$scaling, coding)
  data <- apply_scaling(data, scaling)
  factors <- multinomial_columns(coding)
  if (length(factors) > 0L) {
    ## the generalised GTM: a multinomial distribution for each factor
    return(list(
      result = gtm_fit_mixed(
        model, data, weights, factors, keep_history, call
      ),
      data = data, class = c("gtm_numeric", "gtm_fit", "som_numeric"),
      scaling = scaling, coding = coding, multinomial = factors,
      dimension = ncol(data) - length(unlist(factors)), cache = list()
    ))
  }
  prototypes <- compute_init(model$init, data, model$grid, weights,
    call = call
  )$prototypes
  phi <- latent_basis(model)$phi
  space <- vector_space(data, weights)
  sdev <- weighted_pca(fill_missing_means(data, weights), weights)$sdev
  start <- gtm_start(space, model, phi, prototypes, sdev)
  list(
    result = gtm_em(
      space, model, phi, start$mapping, start$beta,
      keep_history
    ),
    data = data, class = c("gtm_numeric", "gtm_fit", "som_numeric"),
    scaling = scaling, coding = coding, dimension = ncol(data),
    cache = list()
  )
}

#' Fit a GTM to principal coordinates
#'
#' The GTM of vector data fitted to the coordinates, with class
#' `"som_reduced"` first and the reduction, which expresses the prototypes
#' in the original variables and reduces new data.
#'
#' @inheritParams gtm_fit_vectors
#' @param data the principal coordinates, a `"reduced_data"` object.
#' @returns The list of `gtm_fit_vectors()`, with `class` starting with
#'   `"som_reduced"` and the component `reduction`.
#' @noRd
gtm_fit_reduced <- function(model, data, weights, keep_history, call) {
  check_scaling(model, data, call)
  fitted <- gtm_fit_vectors(
    model, data$coordinates, weights, keep_history, call
  )
  fitted$class <- c("som_reduced", fitted$class)
  fitted$reduction <- data[c("rotation", "centre", "sdev", "variance")]
  fitted
}

#' Distance between the prototypes of neighbouring units of a GTM
#'
#' The latent points sample the latent space finely enough when the
#' prototypes of neighbouring units are at most about two standard
#' deviations of the noise apart.
#'
#' @param map a fitted GTM.
#' @returns The median distance between the prototypes of the pairs of
#'   neighbouring units of its grid, in standard deviations of the noise.
#' @noRd
prototype_step <- function(map) {
  pairs <- neighbour_pairs(map$model$grid)
  squared <- if (inherits(map, "som_numeric")) {
    prototypes <- metric_prototypes(map)
    differences <- prototypes[pairs[, 1], , drop = FALSE] -
      prototypes[pairs[, 2], , drop = FALSE]
    rowSums(differences^2)
  } else {
    coefficient_steps(map$prototypes, map$cache, pairs)
  }
  stats::median(sqrt(squared)) * sqrt(map$beta)
}

#' Warn that the mapping of a GTM collapsed
#'
#' The prior of the mapping shrinks it towards the mean of the data, the
#' more so as the data are large: a mapping whose prototypes all lie within
#' half a standard deviation of the noise of their mean is nearly constant.
#'
#' @param map a fitted GTM.
#' @returns `NULL` invisibly, after a warning of class
#'   `"yasomi_warning_collapsed_mapping"` when the mapping collapsed.
#' @noRd
check_gtm_spread <- function(map) {
  prototypes <- metric_prototypes(map)
  units <- nrow(prototypes)
  squared <- if (inherits(map, "som_numeric")) {
    rowSums(sweep(prototypes, 2, colMeans(prototypes))^2)
  } else {
    ## the mean prototype as an extra row
    products <- map$cache$Dalpha %||% map$cache$Kp
    extended <- list(cbind(products, rowMeans(products)))
    names(extended) <- if (is.null(map$cache$Kp)) "Dalpha" else "Kp"
    coefficient_steps(
      rbind(prototypes, colMeans(prototypes)), extended,
      cbind(seq_len(units), units + 1L)
    )
  }
  spread <- sqrt(max(squared) * map$beta)
  if (spread < 0.5) {
    # nolint next: object_usage_linter. Used in a cli message.
    value <- signif(spread, 2)
    cli::cli_warn(
      c("The fitted mapping is nearly constant",
        "x" = "Its prototypes lie within {value} standard deviation{?s} of
          the noise of their mean.",
        "i" = "The prior of the mapping may be too strong for the scale of
          the data: scale them ({.code scaling = \"unit_variance\"}) or
          lower {.arg regularisation} in {.fn gtm_model}."
      ),
      class = "yasomi_warning_collapsed_mapping",
      call = rlang::caller_env()
    )
  }
  invisible(NULL)
}

#' Initial mapping of a GTM
#'
#' @param space the operations of the space of the data (see
#'   `vector_space()` and `coefficient_space()`).
#' @param model the GTM specification.
#' @param phi the values of the basis functions at the latent points (see
#'   `latent_basis()`).
#' @param prototypes the initial prototypes.
#' @param sdev the standard deviations of the data along their principal
#'   axes.
#' @returns A list with components `mapping`, the weights fitted to the
#'   prototypes by least squares, regularised as in the fit (on the
#'   prototypes centred on the mean of the data, then the mean added to the
#'   weights of the constant), and `beta`, the inverse of the initial
#'   variance (see `initial_variance()`).
#' @noRd
gtm_start <- function(space, model, phi, prototypes, sdev) {
  mapping <- solve_regularised(
    crossprod(phi), crossprod(phi, space$centre_prototypes(prototypes)),
    model$regularisation
  )
  mapping <- space$uncentre_mapping(mapping)
  list(
    mapping = mapping,
    beta = 1 / initial_variance(sdev, space$steps(phi %*% mapping, model$grid))
  )
}

#' EM algorithm of the GTM
#'
#' The iterations shared by every type of data: the space of the data
#' provides the E step, the targets of the M step, the residuals of the
#' update of the variance and the penalty of the mapping.
#'
#' @param space the operations of the space of the data (see
#'   `vector_space()`, `coefficient_space()` and `mixed_space()`).
#' @param model the GTM specification.
#' @param phi the values of the basis functions at the latent points (see
#'   `latent_basis()`).
#' @param mapping,beta the initial weights of the mapping and inverse of
#'   the variance.
#' @param keep_history whether to keep the prototypes of each iteration.
#' @returns A list with components `prototypes`, `mapping`, `beta`, `unit`,
#'   `trace`, `history` and `converged` (see `fit.gtm_model()`).
#' @noRd
gtm_em <- function(space, model, phi, mapping, beta, keep_history) {
  total <- space$total
  dimension <- space$dimension
  regularisation <- model$regularisation
  ## the EM runs on the data centred on their (weighted) means, which keeps
  ## the sums of squares of the update of beta accurate; the mapping then
  ## has the mean in the weights of the constant
  mapping <- space$centre_mapping(mapping)
  current <- phi %*% mapping
  history <- list()
  rows <- list()
  previous <- NULL
  units <- NULL
  converged <- FALSE
  iteration <- 0L
  repeat {
    expectation <- space$expectation(current, beta)
    penalised <- expectation$log_likelihood -
      regularisation / 2 * space$penalty(mapping)
    prototypes <- space$prototypes(current)
    assignment <- space$assign(prototypes, expectation)
    rows[[length(rows) + 1L]] <- data.frame(
      iteration = iteration,
      log_likelihood = expectation$log_likelihood,
      penalised_log_likelihood = penalised, beta = beta,
      error = assignment$error,
      stable = !is.null(units) && identical(units, assignment$clusters)
    )
    units <- assignment$clusters
    if (keep_history) {
      history[[length(history) + 1L]] <- prototypes
    }
    if (!is.null(previous) && penalised - previous < model$tol * total) {
      converged <- TRUE
      break
    }
    if (iteration == model$max_iter) {
      break
    }
    previous <- penalised
    iteration <- iteration + 1L
    solved <- solve_regularised(
      crossprod(phi, phi * expectation$g),
      crossprod(phi, space$targets(expectation, current)),
      regularisation / beta
    )
    ## a generalised GTM completes the weights of its numerical variables
    ## with those of its factors
    mapping <- if (is.null(space$complete)) {
      solved
    } else {
      space$complete(solved, mapping, phi, expectation, regularisation)
    }
    updated <- phi %*% mapping
    ## without numerical variables, there is no Gaussian noise
    if (dimension > 0L) {
      residuals <- space$residuals(expectation, current, updated, beta)
      beta <- total * dimension /
        max(residuals, total * dimension * .Machine$double.eps)
    }
    current <- updated
  }
  list(
    prototypes = prototypes, mapping = space$restore_mapping(mapping),
    beta = beta, unit = units, trace = do.call(rbind, rows),
    converged = converged,
    history = if (keep_history) space$history(history)
  )
}

#' The space of vector data for the EM algorithm of the GTM
#'
#' The operations of `gtm_em()` on vector data, possibly with missing
#' values: the EM runs on the data centred on their weighted means.
#'
#' @param data a numeric matrix, possibly with missing values.
#' @param weights the weights of the observations, or `NULL`.
#' @returns A list with `total` (the total weight), `dimension` (the number
#'   of variables) and the functions `centre_prototypes()`,
#'   `uncentre_mapping()`, `centre_mapping()`, `restore_mapping()`,
#'   `steps()`, `expectation()`, `penalty()`, `prototypes()`, `assign()`,
#'   `targets()`, `residuals()` and `history()`.
#' @noRd
vector_space <- function(data, weights) {
  if (is.null(weights)) {
    weights <- rep(1, nrow(data))
  }
  centre <- data_scaling(data, weights, "centre")$centre
  centred <- sweep(data, 2, centre)
  observed <- if (anyNA(centred)) !is.na(centred)
  centred[is.na(centred)] <- 0
  last_row <- function(mapping, shift) {
    mapping[nrow(mapping), ] <- mapping[nrow(mapping), ] + shift
    mapping
  }
  ## M step: the expected values of the missing coordinates given each
  ## unit are those of its prototype
  missing_part <- function(expectation) {
    if (is.null(observed)) 0 else expectation$g - expectation$gd
  }
  list(
    total = sum(weights),
    dimension = ncol(data),
    centre_prototypes = function(prototypes) sweep(prototypes, 2, centre),
    uncentre_mapping = function(mapping) last_row(mapping, centre),
    centre_mapping = function(mapping) last_row(mapping, -centre),
    restore_mapping = function(mapping) {
      mapping <- last_row(mapping, centre)
      dimnames(mapping) <- list(NULL, colnames(data))
      mapping
    },
    steps = function(prototypes, grid) {
      pairs <- neighbour_pairs(grid)
      steps <- prototypes[pairs[, 1], , drop = FALSE] -
        prototypes[pairs[, 2], , drop = FALSE]
      rowSums(steps^2)
    },
    expectation = function(current, beta) {
      gtm_expectation(centred, observed, current, beta, weights)
    },
    penalty = function(mapping) sum(mapping^2),
    prototypes = function(current) {
      prototypes <- sweep(current, 2, centre, "+")
      dimnames(prototypes) <- list(NULL, colnames(data))
      prototypes
    },
    assign = function(prototypes, expectation) {
      bmu(prototypes, data, weights)
    },
    targets = function(expectation, current) {
      expectation$rt + missing_part(expectation) * current
    },
    residuals = function(expectation, current, updated, beta) {
      missing <- missing_part(expectation)
      gd <- if (is.null(observed)) expectation$g else expectation$gd
      expectation$sum_squares - 2 * sum(expectation$rt * updated) +
        sum(gd * updated^2) + sum(missing * ((current - updated)^2 + 1 / beta))
    },
    history = function(history) {
      array(unlist(history), c(dim(history[[1]]), length(history)),
        dimnames = list(NULL, colnames(data), NULL)
      )
    }
  )
}

#' Initial variance of a GTM
#'
#' @param sdev the standard deviations of the data along their principal
#'   axes (missing values replaced by the means of their variables).
#' @param steps the squared distances between the initial prototypes of
#'   the pairs of neighbouring units.
#' @returns The larger of the variance along the third principal axis of
#'   the data and half the mean squared distance between the prototypes of
#'   neighbouring units, or the mean variance of the principal axes when
#'   both are zero (1 for constant data).
#' @noRd
initial_variance <- function(sdev, steps) {
  third <- if (length(sdev) >= 3L) sdev[3]^2 else 0
  spread <- if (length(steps) > 0L) mean(steps) / 2 else 0
  variance <- max(third, spread)
  if (variance <= 0) {
    variance <- mean(sdev^2)
  }
  if (variance <= 0) {
    variance <- 1
  }
  variance
}

#' Solve the regularised normal equations of a GTM
#'
#' @param gram the symmetric matrix of the normal equations.
#' @param targets the right-hand side.
#' @param ridge the value added to the diagonal of `gram`.
#' @returns The solution, by a Cholesky decomposition, or by the
#'   pseudo-inverse when it fails (a singular system).
#' @noRd
solve_regularised <- function(gram, targets, ridge) {
  diag(gram) <- diag(gram) + ridge
  factor <- tryCatch(chol(gram), error = function(e) NULL)
  if (!is.null(factor)) {
    return(backsolve(factor, forwardsolve(t(factor), targets)))
  }
  decomposition <- eigen(gram, symmetric = TRUE)
  values <- decomposition$values
  keep <- values > max(values) * 1e-12
  vectors <- decomposition$vectors[, keep, drop = FALSE]
  vectors %*% (crossprod(vectors, targets) / values[keep])
}

#' E step of the GTM
#'
#' @param centred the centred data, missing values replaced by zeros.
#' @param observed `NULL` without missing values, otherwise the logical
#'   matrix of the observed values.
#' @param prototypes the centred prototypes.
#' @param beta the inverse of the variance of the Gaussians.
#' @param weights the weights of the observations.
#' @returns A list with the sums of the M step: `g`, the weighted sums of
#'   the responsibilities of each unit, `rt`, the weighted sums of the
#'   (observed) data weighted by the responsibilities of each unit (units x
#'   variables), `gd`, with missing values, the weighted sums of the
#'   responsibilities of the observations in which each variable is
#'   observed (units x variables), `sum_squares`, the weighted sum of the
#'   squared norms of the (observed) data, and `log_likelihood`, the
#'   weighted log-likelihood of the data.
#' @noRd
gtm_expectation <- function(centred, observed, prototypes, beta, weights) {
  units <- nrow(prototypes)
  g <- double(units)
  rt <- matrix(0, units, ncol(centred))
  gd <- if (!is.null(observed)) rt
  log_likelihood <- 0
  for (block in observation_blocks(nrow(centred), units)) {
    posterior <- gtm_posterior(
      centred[block, , drop = FALSE],
      if (!is.null(observed)) observed[block, , drop = FALSE],
      prototypes, beta
    )
    weighted <- posterior$responsibilities * weights[block]
    g <- g + colSums(weighted)
    rt <- rt + crossprod(weighted, centred[block, , drop = FALSE])
    if (!is.null(observed)) {
      gd <- gd + crossprod(weighted, observed[block, , drop = FALSE] * 1)
    }
    log_likelihood <- log_likelihood +
      sum(weights[block] * posterior$log_likelihood)
  }
  list(
    g = g, rt = rt, gd = gd,
    sum_squares = sum(weights * rowSums(centred^2)),
    log_likelihood = log_likelihood
  )
}

#' Blocks of observations
#'
#' @param n the number of observations.
#' @param units the number of units.
#' @returns A list of consecutive ranges of observations, whose
#'   responsibilities fill at most about four million values.
#' @noRd
observation_blocks <- function(n, units) {
  size <- max(1L, floor(2^22 / units))
  starts <- seq(1L, n, by = size)
  lapply(starts, function(start) start:min(n, start + size - 1L))
}

#' Responsibilities and log-likelihood of observations under a GTM
#'
#' @param data the observations, missing values replaced by zeros.
#' @param observed `NULL` without missing values, otherwise the logical
#'   matrix of the observed values.
#' @param prototypes the prototypes.
#' @param beta the inverse of the variance of the Gaussians.
#' @returns A list with components `responsibilities` (observations x
#'   units) and `log_likelihood` (the log-likelihood of each observation,
#'   on its observed variables).
#' @noRd
gtm_posterior <- function(data, observed, prototypes, beta) {
  squares <- prototypes^2
  if (is.null(observed)) {
    distances <- outer(rowSums(data^2), rowSums(squares), "+")
    dimension <- ncol(data)
  } else {
    distances <- rowSums(data^2) + tcrossprod(observed * 1, squares)
    dimension <- rowSums(observed)
  }
  distances <- distances - 2 * tcrossprod(data, prototypes)
  distance_posterior(distances, beta, dimension, nrow(prototypes))
}

#' Responsibilities and log-likelihood from squared distances
#'
#' @param distances the squared distances between the observations and the
#'   prototypes (observations x units); negative values are replaced by
#'   zero.
#' @param beta the inverse of the variance of the Gaussians.
#' @param dimension the dimension of the space of the data, a number or one
#'   per observation (its observed variables).
#' @param units the number of units.
#' @returns A list with components `responsibilities` (observations x
#'   units) and `log_likelihood` (the log-likelihood of each observation),
#'   computed by the log-sum-exp of the exponents.
#' @noRd
distance_posterior <- function(distances, beta, dimension, units) {
  exponents <- -beta / 2 * pmax(distances, 0)
  largest <- exponents[cbind(
    seq_len(nrow(exponents)), max.col(exponents, ties.method = "first")
  )]
  responsibilities <- exp(exponents - largest)
  sums <- rowSums(responsibilities)
  list(
    responsibilities = responsibilities / sums,
    log_likelihood = largest + log(sums) - log(units) +
      dimension / 2 * log(beta / (2 * pi))
  )
}

#' Report the fit of a GTM
#'
#' @param trace the training trace.
#' @param converged whether the EM algorithm converged.
#' @returns `NULL`, invisibly; signals a message of class
#'   `"yasomi_message_training"`.
#' @noRd
report_gtm <- function(trace, converged) {
  last <- nrow(trace)
  # nolint start: object_usage_linter. Used in a cli message.
  iterations <- trace$iteration[last]
  first <- signif(trace$log_likelihood[1], 6)
  final <- signif(trace$log_likelihood[last], 6)
  status <- if (converged) "converged" else "did not converge"
  # nolint end
  cli::cli_inform(
    c("EM algorithm: {iterations} iteration{?s}, {status}.",
      "i" = "Log-likelihood from {.val {first}} to {.val {final}}."
    ),
    class = "yasomi_message_training"
  )
  invisible(NULL)
}
