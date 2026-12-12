#' Specify a self-organising map
#'
#' `som_model()` describes a self-organising map (SOM) independently of the
#' data: its prior structure, its neighbourhood, the schedule of its radii,
#' its training algorithm and the initialisation of its prototypes. [fit()]
#' fits the map to data; [update()] changes some of its arguments.
#'
#' The batch algorithm (Kohonen, 2001), the default, alternates the
#' assignment of every observation to its best matching unit and the
#' replacement of every prototype by a weighted mean of the observations, in
#' which the weight of an observation depends on the distance in the prior
#' structure between the unit of the prototype and the unit of the observation
#' (see [som_batch()]). The online algorithm presents the observations one at
#' a time and moves the prototypes towards each one (see [som_online()]).
#' [fit()] gives the variants for dissimilarities and kernels.
#'
#' The defaults that depend on the other arguments (the radii, the number of
#' radii, the normalisation) are resolved when the specification is created,
#' and again by [update()], so that printing a specification shows the radii
#' that will be used.
#'
#' @section Annealing and radii:
#' The neighbourhood radius decreases from `max_radius` to `min_radius`
#' through \eqn{S} = `steps` values \eqn{r_1, \ldots, r_S}{r[1], ..., r[S]},
#' stored in the `radii` component of the specification. With
#' \eqn{R_{max}}{Rmax} = `max_radius`, \eqn{R_{min}}{Rmin} = `min_radius`
#' and `decrease = "power"` (default),
#' \deqn{r_k = R_{max}\left(\frac{R_{min} + 1}{R_{max}}
#'   \right)^{(k - 1)/(S - 1)} - 1,}{r[k] = Rmax *
#'   ((Rmin + 1) / Rmax)^((k - 1) / (S - 1)) - 1,}
#' which decreases geometrically from \eqn{R_{max} - 1}{Rmax - 1} to
#' \eqn{R_{min}}{Rmin}, so that `min_radius` must not exceed
#' `max_radius - 1`; with `decrease = "linear"`, the radii are evenly
#' spaced from \eqn{R_{max}}{Rmax} to \eqn{R_{min}}{Rmin}.
#'
#' The default `max_radius` is two thirds of the diameter of the prior
#' structure plus one (see [som_grid()]), the default `min_radius` is 0. The
#' default number of radii depends on the algorithm: `max(20, ceiling(5 *
#' max_radius))` with the `"continuous"` annealing of [som_batch()] and with
#' [som_online()], and `max(2, ceiling(2 * max_radius))` with the
#' `"stepwise"` annealing of [som_batch()].
#'
#' @section Neighbourhood kernels:
#' The influence of a unit on another unit at distance \eqn{d} in the prior
#' structure, for a radius \eqn{r}, is given by the neighbourhood kernel:
#'
#' - `"gaussian"` (default): \eqn{\exp(\ln(0.01) d^2 / (r + 1)^2)}{exp(log(0.01)
#'   d^2 / (r + 1)^2)}, which equals 0.01 at \eqn{d = r + 1};
#' - `"linear"`: \eqn{1 - d / (r + 1)} when \eqn{d < r + 1}, 0 otherwise;
#' - `"zero_one"`: 1 when \eqn{d \le r}{d <= r}, 0 otherwise.
#'
#' When `normalised` is `TRUE`, the influences of the units on a given unit
#' are divided by their sum. The vignette on grids (`vignette("grids",
#' package = "yasomi")`) illustrates the three kernels.
#'
#' @section Assignment rules:
#' With the `"single"` assignment rule (default), the best matching unit of
#' an observation is the unit of its closest prototype. With Heskes' rule
#' (`"heskes"`, Heskes, 1999), it is the unit \eqn{u} that minimises the sum
#' over the units \eqn{v} of the influence of \eqn{u} on \eqn{v} times the
#' squared distance between the observation and the prototype of \eqn{v}:
#' the prototype of the best matching unit and the prototypes of its
#' neighbours must all be close to the observation. Heskes' rule is
#' implemented for vector data only; `normalised` defaults to `TRUE` with
#' this rule and to `FALSE` otherwise.
#'
#' @section Scaling:
#' With `scaling = "centre"`, [fit()] centres the variables of vector data
#' on their (weighted) means before the training; with `scaling =
#' "unit_variance"`, it also divides them by their (weighted) standard
#' deviations, so that all the variables have the same influence on the
#' map (a constant variable is only centred). The fitted map keeps these
#' centres and scales in its `scaling` component: its prototypes, and the
#' data it keeps, are in the space of the scaled data, and [predict()] and
#' the measures computed on new data scale them in the same way. Given
#' initial prototypes ([som_init_given()]) must be in the space of the
#' scaled data. Dissimilarities and kernel matrices cannot be scaled (see
#' the `cosine` argument of [as_kernel_matrix()]).
#'
#' @param grid the prior structure of the map, an object of class
#'   `"som_grid"` (see [som_grid()]).
#' @param neighbourhood the neighbourhood kernel that transforms distances in
#'   the prior structure into influences, `"gaussian"` (default), `"linear"`
#'   or `"zero_one"` (see the section "Neighbourhood kernels").
#' @param normalised whether the influences are normalised (see the section
#'   "Neighbourhood kernels"); by default, `TRUE` with Heskes' assignment rule
#'   and `FALSE` otherwise. It has no effect with the `"single"` assignment
#'   rule.
#' @param assignment the rule that computes the best matching unit of an
#'   observation during training, `"single"` (default) or `"heskes"` (see the
#'   section "Assignment rules").
#' @param max_radius the initial neighbourhood radius (two thirds of the
#'   diameter of the prior structure plus one by default).
#' @param min_radius the final neighbourhood radius (0 by default), at most
#'   `max_radius - 1` with the `"power"` decrease (see the section "Annealing
#'   and radii").
#' @param steps the number of radii used during the annealing (by default,
#'   it depends on the algorithm, see the section "Annealing and radii").
#' @param decrease the formula that generates the `steps` radii from
#'   `max_radius` to `min_radius`, `"power"` (default) or `"linear"`.
#' @param algorithm the training algorithm, as given by [som_batch()]
#'   (default), [som_online()] or, for dissimilarities, [som_median()].
#' @param init the initialisation of the prototypes, as given by
#'   [som_init_pca()] (default), [som_init_random()] or [som_init_given()];
#'   a matrix of prototypes or a fitted map are also accepted, as
#'   with [som_init_given()].
#' @param scaling the scaling of vector data before the training (see the
#'   section "Scaling"): `"none"` (default), `"centre"` or
#'   `"unit_variance"`.
#' @returns An object of class `"som_model"`, a list with components `grid`,
#'   `neighbourhood`, `normalised`, `assignment`, `max_radius`, `min_radius`,
#'   `steps`, `decrease`, `algorithm`, `init` and `scaling`, with their defaults
#'   resolved, `radii`, the radii of the annealing, and `args`, the arguments
#'   as given (used by [update()]).
#' @references Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition,
#'   Springer Series in Information Sciences 30, Springer.
#'
#'   Heskes, T. (1999) Energy functions for self-organizing maps, in: E. Oja
#'   and S. Kaski (eds.), *Kohonen Maps*, Elsevier, pp. 303--315.
#' @seealso [fit()] to fit the map to data, [som_tune()] to choose its
#'   parameters.
#' @family SOM fitting
#' @examples
#' grid <- som_grid(6, 5, topology = "hexagonal")
#' model <- som_model(grid, max_radius = 3)
#' model
#' map <- fit(model, scale(iris[1:4]))
#'
#' # the same model with the stepwise annealing
#' update(model, algorithm = som_batch(annealing = "stepwise"))
#' @export
som_model <- function(grid,
                      neighbourhood = c("gaussian", "linear", "zero_one"),
                      normalised = NULL,
                      assignment = c("single", "heskes"),
                      max_radius = NULL, min_radius = 0, steps = NULL,
                      decrease = c("power", "linear"),
                      algorithm = som_batch(), init = som_init_pca(),
                      scaling = c("none", "centre", "unit_variance")) {
  check_som_grid(grid)
  neighbourhood <- rlang::arg_match(neighbourhood)
  assignment <- rlang::arg_match(assignment)
  decrease <- rlang::arg_match(decrease)
  scaling <- rlang::arg_match(scaling)
  check_algorithm(algorithm)
  init <- as_som_init(init)
  args <- list(
    neighbourhood = neighbourhood, normalised = normalised,
    assignment = assignment, max_radius = max_radius,
    min_radius = min_radius, steps = steps, decrease = decrease,
    algorithm = algorithm, init = init, scaling = scaling
  )
  if (is.null(max_radius)) {
    max_radius <- 2 / 3 * grid$diam + 1
  }
  check_number(min_radius)
  check_number(max_radius, positive = TRUE)
  if (max_radius <= min_radius) {
    cli::cli_abort(
      c("{.arg max_radius} must be larger than {.arg min_radius}",
        "x" = "{.arg max_radius} is {.val {max_radius}} and
          {.arg min_radius} is {.val {min_radius}}."
      )
    )
  }
  ## the power schedule starts at max_radius - 1 (#51)
  if (decrease == "power" && min_radius > max_radius - 1) {
    cli::cli_abort(
      c("With the power decrease, {.arg min_radius} must be at most
         {.arg max_radius} - 1",
        "x" = "{.arg max_radius} is {.val {max_radius}} and
          {.arg min_radius} is {.val {min_radius}}.",
        "i" = "The radii decrease from {.arg max_radius} - 1 to
          {.arg min_radius}: increase {.arg max_radius}, decrease
          {.arg min_radius} or use {.code decrease = \"linear\"}."
      )
    )
  }
  if (is.null(steps)) {
    steps <- default_steps(algorithm, max_radius)
  }
  check_count(steps)
  if (is.null(normalised)) {
    normalised <- assignment == "heskes"
  }
  check_flag(normalised)
  if (inherits(init, "som_init_given")) {
    check_dimension(init$prototypes, grid$size,
      "one row per unit of {.arg grid}",
      arg = "init"
    )
  }
  radii <- switch(decrease,
    linear = radius_linear(min_radius, max_radius, steps),
    power = radius_power(min_radius, max_radius, steps)
  )
  new_som_model(
    grid = grid, neighbourhood = neighbourhood, normalised = normalised,
    assignment = assignment, max_radius = max_radius,
    min_radius = min_radius, steps = steps, decrease = decrease,
    radii = radii, algorithm = algorithm, init = init, scaling = scaling,
    args = args
  )
}

#' Create a SOM specification from its components
#'
#' Low-level constructor of `som_model()`, which resolves the defaults and
#' checks the arguments; `validate_som_model()` checks the consistency of
#' the components.
#'
#' @param grid,neighbourhood,normalised,assignment,max_radius,min_radius as in
#'   `som_model()`, with their defaults resolved.
#' @param steps,decrease,algorithm,init,scaling as in `som_model()`, with
#'   their defaults resolved.
#' @param radii the radii of the annealing.
#' @param args the arguments of `som_model()` as given, for `update()`.
#' @returns An object of class `"som_model"`.
#' @noRd
new_som_model <- function(grid, neighbourhood, normalised, assignment,
                          max_radius, min_radius, steps, decrease, radii,
                          algorithm, init, scaling = "none", args) {
  structure(
    list(
      grid = grid, neighbourhood = neighbourhood, normalised = normalised,
      assignment = assignment, max_radius = max_radius,
      min_radius = min_radius, steps = steps, decrease = decrease,
      radii = radii, algorithm = algorithm, init = init, scaling = scaling,
      args = args
    ),
    class = "som_model"
  )
}

#' @rdname new_som_model
#' @param model an object of class `"som_model"`.
#' @param call the environment of the call, for the error messages.
#' @returns `validate_som_model()` returns `model` invisibly, or stops.
#' @noRd
validate_som_model <- function(model, call = rlang::caller_env()) {
  if (!inherits(model, "som_model")) {
    cli::cli_abort(
      c("{.arg model} must be a SOM specification created by {.fn som_model}",
        "x" = "{.arg model} is {.obj_type_friendly {model}}."
      ),
      call = call
    )
  }
  check_som_grid(model$grid, arg = "grid", call = call)
  check_algorithm(model$algorithm, arg = "algorithm", call = call)
  if (!inherits(model$init, "som_init")) {
    cli::cli_abort("{.arg init} must be an initialisation of the prototypes",
      call = call
    )
  }
  valid_radii <- is.numeric(model$radii) &&
    length(model$radii) == model$steps &&
    all(is.finite(model$radii)) && !is.unsorted(rev(model$radii))
  if (!valid_radii) {
    cli::cli_abort(
      "{.arg radii} must be {.arg steps} finite radii in decreasing order",
      call = call
    )
  }
  invisible(model)
}

#' Default number of radii of an algorithm
#'
#' @param algorithm the training algorithm.
#' @param max_radius the initial radius.
#' @returns The default number of radii (see the section "Annealing and
#'   radii" of `som_model()`).
#' @noRd
default_steps <- function(algorithm, max_radius) {
  if (inherits(algorithm, "som_online")) {
    return(max(20, ceiling(5 * max_radius)))
  }
  switch(algorithm$annealing,
    stepwise = max(2, ceiling(2 * max_radius)),
    continuous = max(20, ceiling(5 * max_radius))
  )
}

#' Change the arguments of a SOM specification
#'
#' `update()` changes some arguments of a SOM specification created by
#' [som_model()], and resolves again the defaults of the other ones: for
#' instance, the default number of radii follows a new `max_radius` or a new
#' algorithm.
#'
#' @param object a SOM specification, created by [som_model()].
#' @param ... arguments of [som_model()] to change, by name; `NULL` restores
#'   the default value of an argument.
#' @returns The updated SOM specification, an object of class
#'   `"som_model"`.
#' @family SOM fitting
#' @examples
#' model <- som_model(som_grid(6, 5))
#' model
#' update(model, neighbourhood = "linear", max_radius = 3)
#' @export
update.som_model <- function(object, ...) {
  changes <- list(...)
  if (length(changes) > 0L) {
    if (is.null(names(changes)) || any(names(changes) == "")) {
      cli::cli_abort(
        c("The arguments to change must be named",
          "i" = "For instance, {.code update(model, max_radius = 3)}."
        )
      )
    }
    unknown <- setdiff(names(changes), names(formals(som_model)))
    if (length(unknown) > 0L) {
      cli::cli_abort(
        c("The arguments to change must be arguments of {.fn som_model}",
          "x" = "Unknown argument{?s}: {.arg {unknown}}."
        )
      )
    }
  }
  args <- object$args
  args[names(changes)] <- changes
  ## a NULL argument takes its default value
  args <- args[!vapply(args, is.null, logical(1))]
  if (is.null(args$grid)) {
    args$grid <- object$grid
  }
  rlang::exec(som_model, !!!args)
}

#' Batch training algorithm of a self-organising map
#'
#' `som_batch()` gives the batch training algorithm of a self-organising map
#' and its parameters, for [som_model()]. At each epoch, every observation is
#' assigned to its best matching unit, then every prototype is replaced by a
#' weighted mean of the observations, the weights being the influences of
#' the units of the observations on the unit of the prototype (Kohonen,
#' 2001).
#'
#' In the `"continuous"` annealing (default), the algorithm performs one
#' epoch for each radius. In the `"stepwise"` annealing, it performs epochs
#' with the same radius until the assignment of the observations to the
#' units no longer changes, for at most `max_iter` epochs, then moves to the
#' next radius. The training always ends with an assignment: the unit of
#' each observation in the fitted map is its best matching unit for the
#' final prototypes. In the `"continuous"` annealing, a final assignment
#' follows the last update of the prototypes; in the `"stepwise"` annealing,
#' the prototypes are not updated after the last epoch, and a final
#' assignment, which repeats it, is recorded in the training trace when this
#' epoch changed the assignment.
#'
#' @param annealing the annealing mode, `"continuous"` (default) or
#'   `"stepwise"`.
#' @param max_iter the maximum number of epochs for one radius in the
#'   `"stepwise"` annealing (75 by default; 1, its only meaningful value, in
#'   the `"continuous"` annealing).
#' @param cut the minimal influence taken into account by the SOM for vector
#'   data (the variants for dissimilarities and kernels use all the
#'   influences).
#' @returns An object of class `"som_batch"` and `"som_algorithm"`, a list
#'   with components `annealing`, `max_iter` and `cut`.
#' @references Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition,
#'   Springer Series in Information Sciences 30, Springer.
#' @family SOM fitting
#' @examples
#' som_batch()
#' model <- som_model(som_grid(6, 5), algorithm = som_batch("stepwise"))
#' @export
som_batch <- function(annealing = c("continuous", "stepwise"),
                      max_iter = NULL, cut = 1e-7) {
  annealing <- rlang::arg_match(annealing)
  if (is.null(max_iter)) {
    max_iter <- switch(annealing,
      stepwise = 75,
      continuous = 1
    )
  }
  check_count(max_iter)
  check_number(cut)
  structure(list(annealing = annealing, max_iter = max_iter, cut = cut),
    class = c("som_batch", "som_algorithm")
  )
}

#' Check a training algorithm
#'
#' @param algorithm the value to check.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `NULL`, invisibly; called for its side effect.
#' @noRd
check_algorithm <- function(algorithm, arg = rlang::caller_arg(algorithm),
                            call = rlang::caller_env()) {
  if (!inherits(algorithm, "som_algorithm")) {
    cli::cli_abort(
      c("{.arg {arg}} must be a training algorithm, such as {.fn som_batch}",
        "x" = "{.arg {arg}} is {.obj_type_friendly {algorithm}}."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Describe a type of data
#'
#' @param type `"numerical"`, `"relational"` or `"kernel"`.
#' @returns A character string.
#' @noRd
type_description <- function(type) {
  switch(type,
    numerical = "vector data",
    relational = "dissimilarities",
    kernel = "a kernel matrix"
  )
}

#' @export
format.som_model <- function(x, ...) {
  cli::cli_format_method({
    cli::cli_h2("Self-organising map specification")
    cli::cli_ul()
    som_cli_items(x)
    cli::cli_li("Initialisation: {init_description(x$init)}.")
    cli::cli_end()
  })
}

#' @export
print.som_model <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' @export
format.som_batch <- function(x, ...) {
  cli::cli_format_method({
    cli::cli_text(algorithm_description(x))
  })
}

#' @export
print.som_batch <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Describe a training algorithm
#'
#' @param algorithm an object of class `"som_algorithm"`.
#' @returns A character string.
#' @noRd
algorithm_description <- function(algorithm) {
  if (inherits(algorithm, "som_online")) {
    iterations <- if (is.null(algorithm$iterations)) {
      "default number of"
    } else {
      format(algorithm$iterations, big.mark = ",")
    }
    sprintf(
      "Online algorithm, %s presentations, learning rate %s with %s decay.",
      iterations, format(algorithm$learning_rate), algorithm$decay
    )
  } else if (algorithm$annealing == "continuous") {
    sprintf(
      "%s algorithm, continuous annealing (one epoch per radius).",
      if (inherits(algorithm, "som_median")) "Median" else "Batch"
    )
  } else {
    sprintf(
      "%s algorithm, stepwise annealing (at most %d epoch%s per radius).",
      if (inherits(algorithm, "som_median")) "Median" else "Batch",
      as.integer(algorithm$max_iter), if (algorithm$max_iter > 1) "s" else ""
    )
  }
}

#' Training parameters of the low-level training loops
#'
#' Translates a SOM specification into the list of parameters used by the
#' training loops (`batchsom_lowlevel()` and the loops of the relational and
#' kernel SOMs).
#'
#' @param model a SOM specification.
#' @param keep_history whether the loops keep the prototypes used by each
#'   assignment.
#' @returns A list with components `mode`, `radii`, `max.iter`, `kernel`
#'   (the names of the neighbourhood kernels used by the loops, `"zeroone"`
#'   for `"zero_one"`), `normalised`, `assignment`, `cut`, `kernel.int` (the
#'   code of the kernel in the compiled code), `kernel.fun` (the R function
#'   of the kernel), `assignment.int` and `keep_history`.
#' @noRd
model_control <- function(model, keep_history = FALSE) {
  kernel <- switch(model$neighbourhood,
    zero_one = "zeroone",
    model$neighbourhood
  )
  list(
    mode = model$algorithm$annealing, radii = model$radii,
    max.iter = model$algorithm$max_iter, kernel = kernel,
    normalised = model$normalised, assignment = model$assignment,
    cut = model$algorithm$cut,
    kernel.int = switch(kernel,
      gaussian = 0,
      linear = 1,
      zeroone = 2
    ),
    kernel.fun = switch(kernel,
      gaussian = kernel_gaussian,
      linear = kernel_linear,
      zeroone = kernel_zero_one
    ),
    assignment.int = switch(model$assignment,
      single = 0,
      heskes = 1
    ),
    keep_history = keep_history
  )
}

#' Radii of the power annealing schedule
#'
#' @param min,max the final and initial radii.
#' @param steps the number of radii.
#' @returns The radii, decreasing geometrically from `max - 1` to `min` (see
#'   the section "Annealing and radii" of `som_model()`).
#' @noRd
radius_power <- function(min, max, steps) {
  max * ((min + 1) / max)^(seq(0, 1, length.out = steps)) - 1
}

#' Radii of the linear annealing schedule
#'
#' @inheritParams radius_power
#' @returns The radii, evenly spaced from `max` to `min`.
#' @noRd
radius_linear <- function(min, max, steps) {
  seq(max, min, length.out = steps)
}
