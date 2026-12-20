#' Self-organising maps in tidyclust
#'
#' `som_clust()` specifies a self-organising map as a tidyclust model, with the
#' `"yasomi"` engine: it can then be fitted with
#' [fit()][tidyclust::fit.cluster_spec()] (on a formula, a recipe or in a
#' workflow), predicted, extracted and tuned with [tidyclust::tune_cluster()],
#' as the other tidyclust models. The `"yasomi"` engine builds a [som_model()]
#' on a [som_grid()] and fits it with [fit()][fit.som_model()].
#'
#' The model is registered with tidyclust (through modelenv) when yasomi is
#' loaded, if tidyclust is installed.
#'
#' @section Engine arguments:
#'
#' The arguments of [som_model()] that are not main arguments of
#' `som_clust()` are engine arguments, given with [tidyclust::set_engine()]:
#' `normalised`, `assignment`, `min_radius`, `steps`, `decrease`,
#' `algorithm`, `init`, `scaling`, `factors` and `ordered`, e.g.
#' `set_engine("yasomi", steps = 50, init = som_init_random())`. The
#' defaults are those of [som_model()].
#'
#' @section Clusters:
#'
#' The clusters are the units of the map, labelled `Cluster_1`,
#' `Cluster_2`, ... in the order of the units on the grid (see
#' [som_grid()]): `Cluster_5` is always the fifth unit, unlike the other
#' tidyclust models, which number their clusters by order of first
#' appearance in the data. The empty units are kept as levels of the
#' factors returned by `predict()` and
#' [tidyclust::extract_cluster_assignment()]. The `prefix` argument of
#' `predict()`, [tidyclust::extract_cluster_assignment()] and
#' [tidyclust::extract_centroids()] changes the labels (e.g. `prefix =
#' "Unit_"`), but the silhouette of tidyclust needs the default labels.
#'
#' [tidyclust::extract_centroids()] gives the prototypes of the units in the
#' units of the data, as [tidy()][tidy.som_fit()] (the scaling of the map
#' undone, a factor by the proportions of its levels), and the sums of
#' squares of tidyclust ([tidyclust::sse_within_total()], ...) are computed
#' around them, in the same units. The fitted map itself, with all the
#' tools of yasomi (displays, quality measures), is given by
#' [tidyclust::extract_fit_engine()].
#'
#' Only vector data are supported, since tidyclust passes the predictors as a
#' data frame: the relational and kernel maps are fitted with
#' [fit()][fit.som_model()] directly. The case weights of tidymodels are not
#' supported. The engine codes the factors itself: the factors of a formula,
#' given to [fit()][tidyclust::fit.cluster_spec()] or to a workflow, and
#' those left by a recipe reach [fit()][fit.som_model()], which codes them
#' by the indicators of all their levels, weighted by the engine argument
#' `factors` (see the section "Factors" of [som_model()]); the indicators
#' made by a recipe (e.g. `recipes::step_dummy()`) are numerical variables
#' used as they are.
#'
#' @param mode the mode of the model, `"partition"` (the only one).
#' @param engine the computational engine, `"yasomi"` (the only one).
#' @param xdim,ydim the dimensions of the grid (see [som_grid()]); they are
#'   required to fit the model.
#' @param topology the topology of the grid, `"rectangular"` (the default) or
#'   `"hexagonal"` (see [som_grid()]).
#' @param wrap the edges of the grid that are glued, `"none"` (the default, a
#'   sheet), `"horizontal"` or `"vertical"` (a cylinder) or `"both"` (a
#'   torus) (see [som_grid()]).
#' @param neighbourhood the neighbourhood kernel (see [som_model()]).
#' @param max_radius the initial radius of the neighbourhood (see
#'   [som_model()]).
#' @returns A tidyclust model specification of class
#'   `c("som_clust", "cluster_spec")`.
#' @seealso [xdim()] and the other tuning parameters of `som_clust()`.
#' @family tidyclust
#' @examplesIf rlang::is_installed("tidyclust")
#' library(tidyclust)
#' X <- as.data.frame(scale(iris[1:4]))
#' spec <- som_clust(xdim = 5, ydim = 4, topology = "hexagonal") |>
#'   set_engine("yasomi", steps = 30)
#' spec
#' fitted <- fit(spec, ~., data = X)
#' predict(fitted, X[c(1, 51, 101), ])
#' extract_centroids(fitted)
#' sse_ratio(fitted)
#'
#' # the fitted map, with the tools of yasomi
#' map <- extract_fit_engine(fitted)
#' quantisation_error(map)
#' @export
som_clust <- function(mode = "partition", engine = "yasomi", xdim = NULL,
                      ydim = NULL, topology = NULL, wrap = NULL,
                      neighbourhood = NULL, max_radius = NULL) {
  rlang::check_installed("tidyclust")
  args <- list(
    xdim = rlang::enquo(xdim),
    ydim = rlang::enquo(ydim),
    topology = rlang::enquo(topology),
    wrap = rlang::enquo(wrap),
    neighbourhood = rlang::enquo(neighbourhood),
    max_radius = rlang::enquo(max_radius)
  )
  tidyclust::new_cluster_spec("som_clust",
    args = args, eng_args = NULL, mode = mode, method = NULL, engine = engine
  )
}

#' @param object a `som_clust()` specification.
#' @param parameters a one-row data frame (or tibble) of parameter values,
#'   e.g. from [tune::select_best()].
#' @param fresh whether to replace all the arguments (`TRUE`) or only those
#'   given (`FALSE`, the default).
#' @param ... engine arguments to update, for `update()`; not used by
#'   `format()` and `print()`.
#' @rdname som_clust
#' @export
update.som_clust <- function(object, parameters = NULL, xdim = NULL,
                             ydim = NULL, topology = NULL, wrap = NULL,
                             neighbourhood = NULL, max_radius = NULL,
                             fresh = FALSE, ...) {
  eng_args <- parsnip::update_engine_parameters(
    object$eng_args,
    fresh = fresh, ...
  )
  if (!is.null(parameters)) {
    parameters <- parsnip::check_final_param(parameters)
  }
  args <- list(
    xdim = rlang::enquo(xdim),
    ydim = rlang::enquo(ydim),
    topology = rlang::enquo(topology),
    wrap = rlang::enquo(wrap),
    neighbourhood = rlang::enquo(neighbourhood),
    max_radius = rlang::enquo(max_radius)
  )
  args <- parsnip::update_main_parameters(args, parameters)
  if (fresh) {
    object$args <- args
    object$eng_args <- eng_args
  } else {
    given <- !vapply(args, is_null_argument, logical(1))
    object$args[names(args)[given]] <- args[given]
    if (length(eng_args) > 0) {
      object$eng_args[names(eng_args)] <- eng_args
    }
  }
  tidyclust::new_cluster_spec("som_clust",
    args = object$args, eng_args = object$eng_args, mode = object$mode,
    method = NULL, engine = object$engine
  )
}

#' @param x a `som_clust()` specification.
#' @rdname som_clust
#' @export
format.som_clust <- function(x, ...) {
  main <- spec_argument_texts(x$args)
  engine <- spec_argument_texts(x$eng_args)
  cli::cli_format_method({
    cli::cli_h2("Self-organising map cluster specification ({x$mode})")
    cli::cli_ul()
    if (length(main) > 0) {
      cli::cli_li("Main arguments: {.code {main}}.")
    }
    if (length(engine) > 0) {
      cli::cli_li("Engine arguments: {.code {engine}}.")
    }
    cli::cli_li("Computational engine: {.val {x$engine}}.")
    cli::cli_end()
  })
}

#' @rdname som_clust
#' @export
print.som_clust <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Describe the arguments of a specification
#'
#' @param args a named list of quosures (or values), as the `args` and
#'   `eng_args` components of a tidyclust specification.
#' @returns A character vector of `name = value` for the arguments that are
#'   not `NULL`.
#' @noRd
spec_argument_texts <- function(args) {
  args <- args[!vapply(args, is_null_argument, logical(1))]
  if (length(args) == 0) {
    return(character())
  }
  values <- vapply(args, function(arg) {
    if (rlang::is_quosure(arg)) rlang::quo_text(arg) else rlang::expr_text(arg)
  }, character(1))
  paste(names(args), "=", values)
}

#' Whether an argument of a specification is unset
#'
#' @param arg a quosure, or a value (as set by tune from a parameter set).
#' @returns `TRUE` when `arg` is `NULL` or a quosure of `NULL`.
#' @noRd
is_null_argument <- function(arg) {
  if (rlang::is_quosure(arg)) rlang::quo_is_null(arg) else is.null(arg)
}

#' Engine functions of `som_clust()`
#'
#' The functions that tidyclust calls to fit and predict a [som_clust()]
#' specification with the `"yasomi"` engine. They are exported for
#' tidyclust only: use [tidyclust::fit.cluster_spec()] and `predict()`.
#'
#' @param x a numeric matrix of predictors.
#' @param xdim,ydim,topology,wrap the grid (see [som_grid()]).
#' @param ... the other arguments of [som_model()].
#' @param object a map fitted to vector data.
#' @param new_data a numeric matrix of new predictors.
#' @param prefix the prefix of the cluster labels.
#' @returns `.som_clust_fit_yasomi()` gives the fitted map (see
#'   [fit()][fit.som_model()]), `.som_clust_predict_yasomi()` the factor of
#'   the clusters of the new observations.
#' @keywords internal
#' @export
.som_clust_fit_yasomi <- function(x, xdim = NULL, ydim = NULL,
                                  topology = "rectangular", wrap = "none",
                                  ...) {
  if (is.null(xdim) || is.null(ydim)) {
    # nolint next: object_usage_linter. Used in a cli message.
    missing <- c("xdim", "ydim")[c(is.null(xdim), is.null(ydim))]
    cli::cli_abort(
      c("{.fn som_clust} needs the dimensions of the grid to be fitted",
        "x" = "{.arg {missing}} {?is/are} missing.",
        "i" = "Give {.arg xdim} and {.arg ydim} to {.fn som_clust} or tune
               them."
      ),
      call = call("fit")
    )
  }
  grid <- som_grid(xdim, ydim, topology = topology, wrap = wrap)
  fit(som_model(grid, ...), x)
}

#' @rdname dot-som_clust_fit_yasomi
#' @export
.som_clust_predict_yasomi <- function(object, new_data, prefix = "Cluster_") {
  labels <- unit_labels(object, prefix, call = call("predict"))
  units <- stats::predict(object, new_data)$.unit
  factor(labels[units], levels = labels)
}

#' Labels of the units of a map as clusters
#'
#' @param object a fitted map.
#' @param prefix a string, the prefix of the labels.
#' @param call the environment of the function that the user called.
#' @returns `paste0(prefix, k)` for the units `k` of the map, in grid order.
#' @noRd
unit_labels <- function(object, prefix, call = rlang::caller_env()) {
  if (!rlang::is_string(prefix)) {
    cli::cli_abort(
      c("{.arg prefix} must be a string",
        "x" = "{.arg prefix} is {.obj_type_friendly {prefix}}."
      ),
      call = call
    )
  }
  paste0(prefix, seq_len(object$model$grid$size))
}

#' @exportS3Method tidyclust::extract_cluster_assignment
extract_cluster_assignment.som_fit <- function(object, ...,
                                               prefix = "Cluster_") {
  labels <- unit_labels(object, prefix, call = rlang::current_env())
  tibble::tibble(.cluster = factor(labels[object$unit], levels = labels))
}

#' @exportS3Method tidyclust::extract_fit_summary
extract_fit_summary.som_fit <- function(object, ..., prefix = "Cluster_") {
  call <- rlang::current_env()
  if (!inherits(object, "som_numeric")) {
    abort_not_numerical(object, arg = "object", call = call)
  }
  if (is.null(object$data)) {
    abort_missing_data(
      "The summary of a map",
      "Fit the map with {.code keep_data = TRUE}.",
      call = call
    )
  }
  labels <- unit_labels(object, prefix, call = call)
  size <- length(labels)
  # in the units of the data, as the new data of the metrics of tidyclust
  data <- undo_scaling(completed_data(object), object$scaling)
  prototypes <- undo_scaling(object$prototypes, object$scaling)
  colnames(prototypes) <- prototype_variable_names(prototypes)
  residuals <- rowSums((data - prototypes[object$unit, , drop = FALSE])^2)
  clusters <- factor(labels, levels = labels)
  list(
    cluster_names = clusters,
    centroids = tibble::as_tibble(prototypes),
    n_members = tabulate(object$unit, size),
    sse_within_total_total = vapply(seq_len(size), function(k) {
      sum(residuals[object$unit == k])
    }, numeric(1)),
    sse_total = sum(sweep(data, 2, colMeans(data))^2),
    orig_labels = object$unit,
    cluster_assignments = clusters[object$unit]
  )
}

#' Tuning parameters of a self-organising map
#'
#' dials parameters for tuning the main arguments of [som_clust()] with
#' [tidyclust::tune_cluster()]: the dimensions of the grid (`xdim()`, `ydim()`),
#' its topology (`topology()`), its glued edges (`wrap()`), the neighbourhood
#' kernel (`neighbourhood()`) and its initial radius (`max_radius()`).
#'
#' A grid wraps horizontally only with at least three units per row, and
#' vertically only with at least three rows, an even number of them on a
#' hexagonal grid (see [som_grid()]): when the dimensions of the grid are
#' tuned with `wrap()`, the configurations whose grid cannot wrap as asked
#' fail, and tune reports them.
#'
#' The initial radius is measured in units of the grid (the distance between
#' neighbouring units is 1): when the dimensions of the grid are tuned too,
#' its range should suit the smallest and the largest grids (the default
#' radius of [som_model()] grows with the size of the grid).
#'
#' @param range a two-element vector, the range of the parameter.
#' @param trans a `trans` object of the scales package, or `NULL`.
#' @param values the possible values of the parameter.
#' @returns A dials parameter object.
#' @family tidyclust
#' @examplesIf rlang::is_installed(c("tidyclust", "dials", "tune"))
#' xdim()
#' neighbourhood()
#' max_radius(c(1, 5))
#' tidyclust::extract_parameter_set_dials(
#'   som_clust(xdim = tune::tune(), ydim = tune::tune())
#' )
#' @export
xdim <- function(range = c(2L, 15L), trans = NULL) {
  rlang::check_installed("dials")
  dials::new_quant_param(
    type = "integer", range = range, inclusive = c(TRUE, TRUE),
    trans = trans, label = c(xdim = "Grid columns"), finalize = NULL
  )
}

#' @rdname xdim
#' @export
ydim <- function(range = c(2L, 15L), trans = NULL) {
  rlang::check_installed("dials")
  dials::new_quant_param(
    type = "integer", range = range, inclusive = c(TRUE, TRUE),
    trans = trans, label = c(ydim = "Grid rows"), finalize = NULL
  )
}

#' @rdname xdim
#' @export
topology <- function(values = c("rectangular", "hexagonal")) {
  rlang::check_installed("dials")
  dials::new_qual_param(
    type = "character", values = values,
    label = c(topology = "Grid topology")
  )
}

#' @rdname xdim
#' @export
wrap <- function(values = c("none", "horizontal", "vertical", "both")) {
  rlang::check_installed("dials")
  dials::new_qual_param(
    type = "character", values = values,
    label = c(wrap = "Glued edges")
  )
}

#' @rdname xdim
#' @export
neighbourhood <- function(values = c("gaussian", "linear", "zero_one")) {
  rlang::check_installed("dials")
  dials::new_qual_param(
    type = "character", values = values,
    label = c(neighbourhood = "Neighbourhood kernel")
  )
}

#' @rdname xdim
#' @export
max_radius <- function(range = c(1, 10), trans = NULL) {
  rlang::check_installed("dials")
  dials::new_quant_param(
    type = "double", range = range, inclusive = c(TRUE, TRUE),
    trans = trans, label = c(max_radius = "Initial radius"), finalize = NULL
  )
}

#' Register the `som_clust` model with tidyclust
#'
#' Declares the model, its mode, its `"yasomi"` engine, its fit and predict
#' functions and its tunable arguments in the model environment of
#' modelenv, which tidyclust uses. Does nothing when the model is already
#' registered (e.g. when the package is loaded again).
#'
#' @returns `NULL`, invisibly.
#' @noRd
register_som_clust <- function() {
  if ("som_clust" %in% modelenv::get_model_env()$models) {
    return(invisible())
  }
  modelenv::set_new_model("som_clust")
  modelenv::set_model_mode("som_clust", "partition")
  modelenv::set_model_engine("som_clust", "partition", "yasomi")
  modelenv::set_dependency("som_clust", "partition", "yasomi", "yasomi")
  modelenv::set_fit(
    model = "som_clust", eng = "yasomi", mode = "partition",
    value = list(
      interface = "data.frame",
      data = c(x = "x"),
      protect = "x",
      func = c(pkg = "yasomi", fun = ".som_clust_fit_yasomi"),
      defaults = list()
    )
  )
  modelenv::set_encoding(
    model = "som_clust", eng = "yasomi", mode = "partition",
    options = list(
      # the factors reach the engine, which codes them (#152)
      predictor_indicators = "none",
      compute_intercept = TRUE,
      remove_intercept = TRUE,
      allow_sparse_x = FALSE
    )
  )
  arguments <- c(
    "xdim", "ydim", "topology", "wrap", "neighbourhood", "max_radius"
  )
  for (arg in arguments) {
    modelenv::set_model_arg(
      model = "som_clust", eng = "yasomi", exposed = arg, original = arg,
      func = list(pkg = "yasomi", fun = arg), has_submodel = FALSE
    )
  }
  modelenv::set_pred(
    model = "som_clust", eng = "yasomi", mode = "partition", type = "cluster",
    value = list(
      pre = NULL,
      post = NULL,
      func = c(pkg = "yasomi", fun = ".som_clust_predict_yasomi"),
      # quote(), not rlang::expr(): codetools does not look inside it
      args = list(object = quote(object$fit), new_data = quote(new_data))
    )
  )
  invisible()
}
