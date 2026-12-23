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
#' Some defaults depend on the other arguments: the radii, the number of
#' radii, the normalisation. They are resolved when the specification is
#' created, and again by [update()], so that printing a specification shows
#' the radii that will be used.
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
#' With `decrease = "letremy"`, the radii follow the schedule of Letrémy's
#' SAS programs (Letrémy, 2005), as in SOMbrero. Step \eqn{k} starts at
#' the fraction \eqn{u = (k - 1) / S} of the training, and its radius is
#' \deqn{r_k = \left\lceil \frac{R_{max}}{1 + 4 (R_{max} - 1) u}
#'   \right\rceil}{r[k] = ceiling(Rmax / (1 + 4 (Rmax - 1) u))}
#' in the first half of the training (\eqn{u < 1/2}), from
#' \eqn{R_{max}}{Rmax} down to 1, then 1/2 until \eqn{u = 3/4}, then 0: the
#' radii repeat, and the last quarter of the training updates the best
#' matching units only. `min_radius` must be 0. With the zero-one kernel
#' and Letrémy's distance (see [som_grid()]), the radius 1/2 moves a unit
#' and its four direct neighbours. Letrémy's online algorithm, for `n`
#' observations, is
#' `som_model(som_grid(xdim, ydim, distance = "letremy"), neighbourhood =
#' "zero_one", decrease = "letremy", algorithm = som_online(iterations = 5
#' * n, half_life = 5 * xdim * ydim))`, whose learning rate at presentation
#' \eqn{t} is \eqn{0.3 / (1 + 0.2 t / K)}{0.3 / (1 + 0.2 t / K)} for
#' \eqn{K} units. Its radius changes at each presentation, the radii of
#' yasomi at each of the `steps` steps: a larger `steps` follows the
#' schedule more closely.
#'
#' The default `max_radius` is two thirds of the diameter of the prior
#' structure plus one (see [som_grid()]), or, with `decrease = "letremy"`,
#' half the largest dimension of the grid rounded down (at least 1, as in
#' Letrémy's programs); the default `min_radius` is 0. The
#' default number of radii depends on the algorithm: `max(20, ceiling(5 *
#' max_radius))` with the `"continuous"` annealing of [som_batch()] and with
#' [som_online()], and `max(2, ceiling(2 * max_radius))` with the
#' `"stepwise"` annealing of [som_batch()].
#'
#' The default `max_radius` is large: the first updates draw the prototypes
#' towards the centre of the data, to less than half of the spread of a PCA
#' initialisation, then the map unfolds as the radius decreases (see the
#' spread of the prototypes in [training_quality()]). This contraction
#' keeps the arrangement of the PCA initialisation, and it is what organises
#' a map initialised at random. After a PCA initialisation, a smaller
#' `max_radius` shortens the training, lowers the quantisation error a little
#' and raises the topographic error, without improving the map consistently
#' (see `vignette("quality", package = "yasomi")`).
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
#' The distances \eqn{d} are those of the prior structure (see
#' [som_grid()]). The zero-one kernel with Letrémy's distance
#' (`som_grid(distance = "letremy")`) gives Letrémy's neighbourhood
#' (Letrémy, 2005; SOMbrero): the units within the radius, in the maximum
#' distance, all move by the full learning rate, and the radius 1/2 keeps
#' the four direct neighbours of a unit only.
#'
#' When `normalised` is `TRUE` (default), the influences of the units on a
#' given unit are divided by their sum, in Heskes' assignment rule (see the
#' section "Assignment rules"), in the energy ([som_energy()]) and in the
#' distortion ([distortion_decomposition()]), so that the units of the
#' border of the grid, which have fewer neighbours, count as much as the
#' others. With unnormalised influences, the sums of Heskes' rule and of
#' the energy have fewer terms for the units of the border, which minimise
#' them more often, and the cells of these units weigh less in the
#' distortion. The updates of the prototypes, batch and online, use the
#' unnormalised influences: the batch update of a prototype is a mean of
#' the observations weighted by the influences on its unit, in which
#' dividing these influences by their sum would change nothing. With the
#' single assignment rule, `normalised` therefore changes the energy and
#' the distortion of a map, not its training. The update that minimises
#' the energy with normalised influences for fixed assignments would
#' instead weight each observation by the inverse of the sum of the
#' influences of its own unit (Heskes, 1999), giving more weight to the
#' units of the border of the grid, which have fewer neighbours; yasomi
#' does not implement it, so that with normalised influences the energy
#' can increase slightly from an epoch to the next at a fixed radius. The
#' vignette on grids (`vignette("grids", package = "yasomi")`) illustrates
#' the three kernels.
#'
#' @section Assignment rules:
#' With the `"single"` assignment rule (default), the best matching unit of
#' an observation is the unit of its closest prototype. With Heskes' rule
#' (`"heskes"`, Heskes, 1999), it is the unit \eqn{u} that minimises the sum
#' over the units \eqn{v} of the influence of \eqn{u} on \eqn{v} times the
#' squared distance between the observation and the prototype of \eqn{v}:
#' the prototype of the best matching unit and the prototypes of its
#' neighbours must all be close to the observation. Heskes' rule is
#' implemented for vector data only. With unnormalised influences
#' (`normalised = FALSE`), the setting of Heskes (1999), the batch
#' algorithm minimises the energy at a fixed radius (see [som_energy()]),
#' but the units of the border of the grid, which have fewer neighbours,
#' have smaller sums and attract the observations.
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
#' @section Factors:
#' [fit()] codes the factors of a data frame (or of a formula), and its
#' character and logical columns, by the indicators of their levels: one
#' column per level present in the training data, named
#' `<variable>_<level>`, all missing when the factor is missing. The weight
#' of a factor against the numerical variables depends on the coding of
#' its indicators \eqn{I_k}{I[k]}, with \eqn{p_k}{p[k]} the (weighted)
#' proportion of the level \eqn{k}:
#'
#' - `"balanced"` (default): the indicators divided by the square root of
#'   the sum of their variances (about \eqn{1 - \sum_l p_l^2}{1 - sum(p^2)}),
#'   so that every factor has the total variance of a standardised
#'   numerical variable, whatever its number of levels, and that all its
#'   levels are at the same distance from each other;
#' - `"raw"`: the indicators themselves, the simple matching of Gower's
#'   coefficient; a factor weighs \eqn{1 - \sum_l p_l^2}{1 - sum(p^2)}, at
#'   most 1, less when one level dominates;
#' - `"standardised"`: the indicators centred and divided by their standard
#'   deviations, as [scale()] does: a factor of \eqn{K} levels weighs
#'   \eqn{K} standardised variables;
#' - `"famd"`: \eqn{(I_k - p_k) / \sqrt{p_k}}{(I[k] - p[k]) / sqrt(p[k])},
#'   the coding of the factorial analysis of mixed data (Pagès, 2004), whose
#'   distances are those of all its axes: a factor weighs \eqn{K - 1}
#'   standardised variables, and the levels are as far apart as in
#'   correspondence analysis (the chi-squared distance), rare levels far
#'   from all the others.
#'
#' The variances are those of the section "Scaling". The indicators are not
#' scaled by `scaling`, which scales the numerical variables only: with
#' `scaling = "unit_variance"`, the balanced coding gives every variable,
#' numerical or factor, the same weight. With `ordered = "integer"`, an
#' ordered factor is replaced by the integer codes of its levels (1 to
#' \eqn{K}, in their order, equally spaced), a numerical variable for
#' `scaling`. The prototypes hold, for the indicators of a factor, the
#' (weighted, coded) frequencies of its levels around their units.
#'
#' The fitted map keeps the coding in its `coding` component, and the
#' centres and scales of the indicators in its `scaling` component:
#' [predict()] and the measures computed on new data code them in the same
#' way. A level unknown to the map is coded as a missing value, with a
#' warning of class `"yasomi_warning_novel_level"`, and the observation is
#' assigned by its other variables. Rare levels are best merged before the
#' fit (e.g. by `recipes::step_other()` or `forcats::fct_lump()`). Other
#' codings are left to dedicated packages: the factorial coordinates of
#' FactoMineR or PCAmixdata are numerical data, and Gower's dissimilarity
#' (`cluster::daisy()`) is fitted by the relational map of [fit()].
#'
#' The tools that work variable by variable take the variables of the user,
#' a factor as a whole: the adaptive weights of [som_batch()] (one weight
#' per factor), [variable_importance()] (a factor permuted as a whole),
#' [describe_units()] and [som_association()] without `data` (a factor
#' described by its levels), and [som_impute()] (a missing factor imputed
#' by the level of largest proportion in the prototype).
#'
#' @param grid the prior structure of the map, an object of class
#'   `"som_grid"` (see [som_grid()]).
#' @param neighbourhood the neighbourhood kernel that transforms distances in
#'   the prior structure into influences, `"gaussian"` (default), `"linear"`
#'   or `"zero_one"` (see the section "Neighbourhood kernels").
#' @param normalised whether the influences are normalised (default, see
#'   the section "Neighbourhood kernels"). With the `"single"` assignment
#'   rule, it changes the energy and the distortion of the map, not its
#'   training.
#' @param assignment the rule that computes the best matching unit of an
#'   observation during training, `"single"` (default) or `"heskes"` (see the
#'   section "Assignment rules").
#' @param max_radius the initial neighbourhood radius (two thirds of the
#'   diameter of the prior structure plus one by default, half its largest
#'   dimension with Letrémy's schedule).
#' @param min_radius the final neighbourhood radius (0 by default), at most
#'   `max_radius - 1` with the `"power"` decrease and 0 with the `"letremy"`
#'   one (see the section "Annealing and radii").
#' @param steps the number of radii used during the annealing (by default,
#'   it depends on the algorithm, see the section "Annealing and radii").
#' @param decrease the formula that generates the `steps` radii from
#'   `max_radius` to `min_radius`, `"power"` (default), `"linear"` or
#'   `"letremy"` (see the section "Annealing and radii").
#' @param algorithm the training algorithm, as given by [som_batch()]
#'   (default), [som_online()] or, for dissimilarities, [som_median()].
#' @param init the initialisation of the prototypes, as given by
#'   [som_init_pca()] (default), [som_init_random()], [som_init_layout()]
#'   or [som_init_given()];
#'   a matrix of prototypes or a fitted map are also accepted, as
#'   with [som_init_given()].
#' @param scaling the scaling of vector data before the training (see the
#'   section "Scaling"): `"none"` (default), `"centre"` or
#'   `"unit_variance"`.
#' @param factors the coding of the factors of the data (see the section
#'   "Factors"): their indicators `"balanced"` (default), `"raw"`,
#'   `"standardised"` or weighted as in the factorial analysis of mixed data
#'   (`"famd"`).
#' @param ordered the coding of the ordered factors: the indicators of
#'   their levels, as the other factors (`"indicators"`, default), or their
#'   integer codes (`"integer"`).
#' @returns An object of class `"som_model"`, a list with components `grid`,
#'   `neighbourhood`, `normalised`, `assignment`, `max_radius`, `min_radius`,
#'   `steps`, `decrease`, `algorithm`, `init`, `scaling`, `factors` and
#'   `ordered`, with their defaults
#'   resolved, `radii`, the radii of the annealing, and `args`, the arguments
#'   as given (used by [update()]).
#' @references Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition,
#'   Springer Series in Information Sciences 30, Springer.
#'
#'   Heskes, T. (1999) Energy functions for self-organizing maps, in: E. Oja
#'   and S. Kaski (eds.), *Kohonen Maps*, Elsevier, pp. 303--315.
#'
#'   Letrémy, P. (2005) Programmes basés sur l'algorithme de Kohonen et
#'   dédiés à l'analyse des données, SAS/IML programs.
#'
#'   Pagès, J. (2004) Analyse factorielle de données mixtes, *Revue de
#'   Statistique Appliquée*, 52(4), 93--111.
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
                      normalised = TRUE,
                      assignment = c("single", "heskes"),
                      max_radius = NULL, min_radius = 0, steps = NULL,
                      decrease = c("power", "linear", "letremy"),
                      algorithm = som_batch(), init = som_init_pca(),
                      scaling = c("none", "centre", "unit_variance"),
                      factors = c("balanced", "raw", "standardised", "famd"),
                      ordered = c("indicators", "integer")) {
  check_som_grid(grid)
  neighbourhood <- rlang::arg_match(neighbourhood)
  assignment <- rlang::arg_match(assignment)
  decrease <- rlang::arg_match(decrease)
  scaling <- rlang::arg_match(scaling)
  factors <- rlang::arg_match(factors)
  ordered <- rlang::arg_match(ordered)
  check_algorithm(algorithm)
  init <- as_som_init(init)
  args <- list(
    neighbourhood = neighbourhood, normalised = normalised,
    assignment = assignment, max_radius = max_radius,
    min_radius = min_radius, steps = steps, decrease = decrease,
    algorithm = algorithm, init = init, scaling = scaling, factors = factors,
    ordered = ordered
  )
  if (is.null(max_radius)) {
    max_radius <- if (decrease == "letremy" && is_sphere(grid)) {
      max(1, floor(grid$diam / 2))
    } else if (decrease == "letremy") {
      max(1, floor(max(grid$xdim, grid$ydim) / 2))
    } else {
      2 / 3 * grid$diam + 1
    }
  }
  check_number(min_radius)
  check_number(max_radius, positive = TRUE)
  if (decrease == "letremy") {
    check_letremy_radii(min_radius, max_radius)
  }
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
  check_flag(normalised)
  if (inherits(init, "som_init_given")) {
    check_dimension(init$prototypes, grid$size,
      "one row per unit of {.arg grid}",
      arg = "init"
    )
  }
  radii <- switch(decrease,
    linear = radius_linear(min_radius, max_radius, steps),
    power = radius_power(min_radius, max_radius, steps),
    letremy = radius_letremy(max_radius, steps)
  )
  new_som_model(
    grid = grid, neighbourhood = neighbourhood, normalised = normalised,
    assignment = assignment, max_radius = max_radius,
    min_radius = min_radius, steps = steps, decrease = decrease,
    radii = radii, algorithm = algorithm, init = init, scaling = scaling,
    factors = factors, ordered = ordered, args = args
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
#' @param steps,decrease,algorithm,init,scaling,factors,ordered as in
#'   `som_model()`, with their defaults resolved.
#' @param radii the radii of the annealing.
#' @param args the arguments of `som_model()` as given, for `update()`.
#' @returns An object of class `"som_model"`.
#' @noRd
new_som_model <- function(grid, neighbourhood, normalised, assignment,
                          max_radius, min_radius, steps, decrease, radii,
                          algorithm, init, scaling = "none",
                          factors = "balanced", ordered = "indicators",
                          args) {
  structure(
    list(
      grid = grid, neighbourhood = neighbourhood, normalised = normalised,
      assignment = assignment, max_radius = max_radius,
      min_radius = min_radius, steps = steps, decrease = decrease,
      radii = radii, algorithm = algorithm, init = init, scaling = scaling,
      factors = factors, ordered = ordered, args = args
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
#' @section Robust updates:
#' The batch algorithm minimises the weighted sum of the squared distances
#' between the observations and the prototypes, weighted by the influences
#' of the units: an outlier can pull the prototypes of its unit and of its
#' neighbours far from the other observations. With `robust`, the updates
#' are those of an M-estimator, computed by iteratively reweighted means
#' (López-Rubio et al., 2015): after each assignment, every observation
#' \eqn{i} receives a robust weight \eqn{\rho(u_i)}{rho(u[i])}, which
#' multiplies its weight in the next update, where \eqn{u_i}{u[i]} is the
#' distance between the observation and the prototype of its unit divided by
#' the weighted median of these distances over all the observations, and
#' \eqn{c} = `tuning`:
#'
#' - `"huber"` (Huber's weights): \eqn{\rho(u) = 1} for \eqn{u \le c}{u <=
#'   c}, \eqn{c / u} otherwise (`tuning` 2 by default);
#' - `"bisquare"` (Tukey's biweight): \eqn{\rho(u) = (1 - (u/c)^2)^2} for
#'   \eqn{u < c}, 0 otherwise: the observations too far from their
#'   prototypes are ignored (`tuning` 7 by default);
#' - `"absolute"`: \eqn{\rho(u) = 1 / \max(u, 0.001)}{rho(u) = 1 /
#'   max(u, 0.001)}, so that the algorithm minimises the weighted sum of
#'   the distances (not squared) between the observations and the
#'   prototypes, whose minima are spatial medians, by the iterations of
#'   Weiszfeld (`tuning` is not used). The bound stops an observation that
#'   reaches its prototype from taking over the update: these weights are
#'   those of `"huber"` with `tuning = 0.001`, up to a factor that the
#'   updates cancel, and the prototypes are spatial medians up to a
#'   thousandth of the median distance.
#' - `"median"`: each variable of a prototype is the weighted median of
#'   this variable over the observations, weighted by the influences of
#'   their units and by their weights: the coordinate-wise median, which
#'   minimises the weighted sum of the absolute differences between the
#'   observations and the prototype, variable by variable (their L1
#'   distances). When the cumulative weight of the sorted values reaches
#'   exactly half the total weight, every value between two of them is a
#'   median, and the update takes their midpoint. The medians are computed
#'   directly, without robust weights, and `tuning` is not used.
#'
#' For a single variable with Gaussian residuals, the default `tuning`
#' values are close to the classical constants 1.345 (Huber) and 4.685
#' (bisquare) in standard deviations: the median absolute value of these
#' residuals is about 0.674 standard deviations. The fitted map holds the
#' robust weights of the observations computed from the final assignment,
#' `robust_weights`: the observations of low weight are the outliers of the
#' map.
#'
#' Whatever the update, the observations are assigned to the closest
#' prototype in the Euclidean distance. The coordinate-wise medians are
#' implemented for vector data only (with missing values, the median of a
#' variable is that of its observed values): they depend on the variables,
#' which principal coordinates (see [reduced_data()] and
#' [nystrom_data()]) rotate, and dissimilarities and kernels have none.
#' The median algorithm, [som_median()], is their counterpart for
#' dissimilarities.
#'
#' The other robust updates are implemented for vector, dissimilarity and kernel
#' data, but not for contingency tables. The prototypes of dissimilarity and
#' kernel data are combinations of the observations, whose coefficients the
#' robust weights multiply as the weights of the observations: their maps are
#' the robust maps of the vector data that the dissimilarities or the kernel
#' describe. For a kernel, the prototypes are M-estimators in its feature space
#' (Kim and Scott, 2012). The distances between the observations and the
#' prototypes come from the relational formula, whose negative values on
#' dissimilarities that are not Euclidean count as zero: [as_kernel_matrix()]
#' with `spectrum` corrects such dissimilarities first.
#'
#' @section Adaptive weights of the variables:
#' With `adaptive = TRUE`, the squared distances between the observations
#' and the prototypes of vector data are weighted sums of the squared
#' differences of their variables, \eqn{\sum_j \lambda_j (x_j -
#' m_j)^2}{sum_j lambda[j] (x[j] - m[j])^2}, whose weights are adapted
#' during the training (de Carvalho et al., 2016): after each update of the
#' prototypes, the weights minimise the sum over the observations and the
#' units of the influences times the weighted squared distances, under the
#' constraint that their product is 1, which gives
#' \eqn{\lambda_j = (\prod_l S_l)^{1/p} / S_j}{lambda[j] = prod(S)^(1/p) /
#' S[j]}, where \eqn{S_j}{S[j]} is this sum restricted to the variable
#' \eqn{j} and \eqn{p} the number of variables. A variable that varies
#' little within the neighbourhoods of the map, which it therefore
#' organises well, receives a large weight. The fitted map holds the
#' weights in its `variable_weights` component; its prototypes and data are
#' in the space of the weighted variables (each variable multiplied by the
#' square root of its weight), as the scaling of the data (see the
#' `scaling` argument of [som_model()]), which includes these weights, so
#' that [predict()] and the quality measures use the weighted distances.
#'
#' The weights start from those that this formula gives to the total
#' dispersions of the variables, their variances weighted by the weights of
#' the observations. These are the dispersions of a map of a single unit:
#' the initial weights are inversely proportional to the variances, with a
#' product of 1, and the variables start standardised. The initialisation
#' of the model is computed on the variables weighted in the same way (given
#' prototypes are used as they are). The map therefore does not depend on
#' the units of the variables: multiplying a variable by a constant changes
#' its weight, not the map. The weights themselves depend on the units.
#'
#' `adaptive` can also be a vector giving the group of each variable, in
#' the order of the columns of the data: a group holds for instance the
#' indicators coming from the same source, or the dummy variables coding
#' the same factor. The variables of a group share their weight, adapted in
#' the same way from the sum of their dispersions, under the constraint that
#' the product of the weights of the groups is 1. The groups start
#' standardised: multiplying all the variables of a group by the same
#' constant does not change the map.
#'
#' The variables are those of the user: with factors or a formula (see the
#' section "Factors" of [som_model()]), the columns of a variable, the
#' indicators of a factor or the columns of a term such as `poly(x, 2)`,
#' share one weight, and `adaptive` gives the group of each variable of the
#' data frame or term of the formula. The `variable_weights` component of
#' the map still has one weight per column.
#'
#' The adaptive weights are implemented for vector data without missing
#' values, with the single assignment rule and without robust updates. A
#' variable that is constant within the neighbourhoods would receive an
#' infinite weight (it is bounded): remove the constant variables.
#'
#' The weights favour the variables that the map makes nearly constant
#' within its neighbourhoods, and this can go too far. A variable with a
#' few distinct values, such as a binary variable or the indicators of a
#' factor, can become constant within the units. Its dispersion then
#' approaches zero, it takes almost all the weight, and the map is
#' organised by it alone. Look at the weights after the training: when one
#' variable or group holds most of them, fit the map with equal weights, or
#' put this variable in a group with related ones.
#'
#' The adaptive weights reduce the influence of noise variables, unrelated
#' to the others, but do not remove it: in experiments with added noise
#' variables, these kept about a tenth of the weight that equal weights
#' would give them. Two approaches remove them before the training. When
#' the other variables are redundant, the leading principal coordinates of
#' [reduced_data()] hold their structure and leave out most of the noise. A
#' parallel analysis (Horn, 1965) chooses their number: it keeps the axes
#' whose variance exceeds the variance of the same axis on copies of the
#' data whose variables are permuted independently. Otherwise, fit a map
#' without each variable in turn, and test the association of the variable
#' with the units of that map by [som_association()]: a variable that the
#' other variables do not organise can be left out.
#'
#' The same weights combine several dissimilarities of the same
#' observations, given to [fit()][fit.som_model()] as a list of `"dist"`
#' objects: each dissimilarity takes the place of a variable, and its
#' dispersion is computed by the relational formula. The section "Several
#' dissimilarities" of [fit()][fit.som_model()] describes them.
#'
#' @param annealing the annealing mode, `"continuous"` (default) or
#'   `"stepwise"`.
#' @param max_iter the maximum number of epochs for one radius in the
#'   `"stepwise"` annealing (75 by default; 1, its only meaningful value, in
#'   the `"continuous"` annealing).
#' @param cut the minimal influence taken into account by the SOM for vector
#'   data (the variants for dissimilarities and kernels use all the
#'   influences).
#' @param robust the robust updates, `"none"` (default), `"huber"`,
#'   `"bisquare"` or `"absolute"` (robust weights), or `"median"`
#'   (coordinate-wise medians, see the section "Robust updates").
#' @param tuning the tuning constant of the robust weights (2 for
#'   `"huber"` and 7 for `"bisquare"` by default).
#' @param adaptive whether the weights of the variables of vector data, or
#'   of several dissimilarities, are adapted during the training: `FALSE`
#'   (default), `TRUE` (one weight per variable or dissimilarity, the
#'   indicators of a factor sharing one), or a vector giving the group of
#'   each variable or dissimilarity (one weight per group, see the section
#'   "Adaptive weights of the variables").
#' @returns An object of class `"som_batch"` and `"som_algorithm"`, a list
#'   with components `annealing`, `max_iter`, `cut`, `robust`, `tuning` and
#'   `adaptive`.
#' @references Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition,
#'   Springer Series in Information Sciences 30, Springer.
#'
#'   López-Rubio, E., Palomo, E. J. and Domínguez, E. (2015) Robust
#'   self-organization with M-estimators, *Neurocomputing*, 151, 408--423.
#'
#'   Kim, J. and Scott, C. D. (2012) Robust kernel density estimation,
#'   *Journal of Machine Learning Research*, 13, 2529--2565.
#'
#'   de Carvalho, F. A. T., Bertrand, P. and Simões, E. C. (2016) Batch SOM
#'   algorithms for interval-valued data with automatic weighting of the
#'   variables, *Neurocomputing*, 182, 66--81.
#'
#'   Horn, J. L. (1965) A rationale and test for the number of factors in
#'   factor analysis, *Psychometrika*, 30, 179--185.
#' @family SOM fitting
#' @examples
#' som_batch()
#' model <- som_model(som_grid(6, 5), algorithm = som_batch("stepwise"))
#'
#' # robust updates
#' som_batch(robust = "huber")
#' map <- fit(
#'   som_model(som_grid(6, 5), algorithm = som_batch(robust = "median")),
#'   scale(iris[1:4])
#' )
#' map
#'
#' # adaptive weights of the variables
#' model <- som_model(som_grid(6, 5),
#'   algorithm = som_batch(adaptive = TRUE),
#'   scaling = "unit_variance"
#' )
#' map <- fit(model, iris[1:4])
#' map$variable_weights
#' @export
som_batch <- function(annealing = c("continuous", "stepwise"),
                      max_iter = NULL, cut = 1e-7,
                      robust = c(
                        "none", "huber", "bisquare", "absolute", "median"
                      ),
                      tuning = NULL, adaptive = FALSE) {
  annealing <- rlang::arg_match(annealing)
  robust <- rlang::arg_match(robust)
  check_adaptive_argument(adaptive)
  if (is_adaptive(adaptive) && robust != "none") {
    cli::cli_abort(
      c("The adaptive weights of the variables and the robust updates
         cannot be combined",
        "i" = "Use {.code robust = \"none\"} or {.code adaptive = FALSE}."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  if (is.null(tuning)) {
    tuning <- switch(robust,
      huber = 2,
      bisquare = 7,
      NA_real_
    )
  } else {
    check_number(tuning, positive = TRUE)
  }
  if (is.null(max_iter)) {
    max_iter <- switch(annealing,
      stepwise = 75,
      continuous = 1
    )
  }
  check_count(max_iter)
  check_number(cut)
  structure(
    list(
      annealing = annealing, max_iter = max_iter, cut = cut,
      robust = robust, tuning = tuning, adaptive = adaptive
    ),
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
    multiple = "several dissimilarities",
    contingency = "a contingency table",
    disjunctive = "a disjunctive table",
    kernel = "a kernel matrix",
    nystrom = "a Nystr\u00f6m approximation",
    reduced = "a reduction of vector data"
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
    return(sprintf(
      "Online algorithm, %s presentations, learning rate %s with %s decay.",
      iterations, format(algorithm$learning_rate), algorithm$decay
    ))
  }
  name <- if (inherits(algorithm, "som_median")) "Median" else "Batch"
  description <- if (algorithm$annealing == "continuous") {
    sprintf("%s algorithm, continuous annealing (one epoch per radius)", name)
  } else {
    sprintf(
      "%s algorithm, stepwise annealing (at most %d epoch%s per radius)",
      name, as.integer(algorithm$max_iter),
      if (algorithm$max_iter > 1) "s" else ""
    )
  }
  paste0(description, robust_description(algorithm), ".")
}

#' Code of the robust updates of an algorithm in the compiled code
#'
#' @param algorithm an object of class `"som_algorithm"`.
#' @returns 0 without robust updates (`"none"`, or an algorithm without
#'   robust updates), 1 for `"huber"`, 2 for `"bisquare"`, 3 for
#'   `"absolute"`, 4 for `"median"` (the coordinate-wise medians, which
#'   have no robust weights).
#' @noRd
robust_code <- function(algorithm) {
  robust <- algorithm$robust
  if (is.null(robust)) {
    return(0)
  }
  match(robust, c("none", "huber", "bisquare", "absolute", "median")) - 1
}

#' Describe the robust updates of a batch algorithm
#'
#' @param algorithm an object of class `"som_algorithm"`.
#' @returns A character string, empty without robust updates.
#' @noRd
robust_description <- function(algorithm) {
  robust <- algorithm$robust
  if (is_adaptive(algorithm$adaptive)) {
    if (isTRUE(algorithm$adaptive)) {
      return(", adaptive weights of the variables")
    }
    groups <- length(unique(algorithm$adaptive))
    return(sprintf(", adaptive weights of %d groups of variables", groups))
  }
  if (is.null(robust) || robust == "none") {
    return("")
  }
  switch(robust,
    huber = sprintf(", Huber's robust weights (tuning %s)", algorithm$tuning),
    bisquare = sprintf(
      ", bisquare robust weights (tuning %s)",
      algorithm$tuning
    ),
    absolute = ", absolute robust weights (spatial medians)",
    median = ", coordinate-wise medians"
  )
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
#'   for `"zero_one"`), `normalised` (whether the loops normalise the
#'   influences: only for Heskes' rule, see below), `assignment`, `cut`,
#'   `kernel.int` (the code of the kernel in the compiled code), `kernel.fun`
#'   (the R function of the kernel), `assignment.int` and `keep_history`.
#'
#' With the single assignment rule, the loops always use unnormalised
#' influences, so that `normalised` changes the energy and the distortion
#' of a map, not its training (#116): the normalisation cancels out in the
#' batch updates of the prototypes, but not in the adaptive weights of the
#' variables or of several dissimilarities, in the rounding that breaks the
#' ties of collapsed units, nor in the threshold `cut`.
#' @noRd
model_control <- function(model, keep_history = FALSE) {
  kernel <- switch(model$neighbourhood,
    zero_one = "zeroone",
    model$neighbourhood
  )
  list(
    mode = model$algorithm$annealing, radii = model$radii,
    max.iter = model$algorithm$max_iter, kernel = kernel,
    normalised = model$normalised && model$assignment == "heskes",
    assignment = model$assignment, cut = model$algorithm$cut,
    robust.int = robust_code(model$algorithm),
    tuning = if (is.null(model$algorithm$tuning)) {
      NA_real_
    } else {
      model$algorithm$tuning
    },
    adaptive = model$algorithm$adaptive,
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

#' Radii of Letrémy's annealing schedule
#'
#' @param max the initial radius.
#' @param steps the number of radii.
#' @returns The radii of Letrémy's schedule at the start of each step, from
#'   `max` down to 1 in the first half of the training, then 1/2, then 0
#'   in its last quarter (see the section "Annealing and radii" of
#'   `som_model()`).
#' @noRd
radius_letremy <- function(max, steps) {
  u <- (seq_len(steps) - 1) / steps
  # the tolerance keeps the whole quotients whole
  radii <- pmin(max, ceiling(max / (1 + 4 * (max - 1) * u) - 1e-8))
  radii[u >= 1 / 2] <- 0.5
  radii[u >= 3 / 4] <- 0
  radii
}

#' Check the radii of Letrémy's schedule
#'
#' @param min_radius,max_radius the final and initial radii.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` invisibly, or stops: Letrémy's schedule ends at 0 and
#'   starts at 1 or more.
#' @noRd
check_letremy_radii <- function(min_radius, max_radius,
                                call = rlang::caller_env()) {
  if (min_radius != 0) {
    cli::cli_abort(
      c("Letr\u00e9my's schedule ends at the radius 0",
        "x" = "{.arg min_radius} is {.val {min_radius}}.",
        "i" = "Leave {.arg min_radius} at 0, or use another
          {.arg decrease}."
      ),
      call = call
    )
  }
  if (max_radius < 1) {
    cli::cli_abort(
      c("Letr\u00e9my's schedule starts at a radius of 1 or more",
        "x" = "{.arg max_radius} is {.val {max_radius}}."
      ),
      call = call
    )
  }
  invisible(NULL)
}
