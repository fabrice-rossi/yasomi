#' Assign new observations to the units of a self-organising map
#'
#' `predict()` assigns new observations to the units of a fitted
#' self-organising map: each observation goes to the unit of its closest
#' prototype, its best matching unit.
#'
#' The representation of the new observations depends on the type of the
#' map:
#'
#' - a map fitted to vector data takes a matrix or a data frame of new
#'   observations, with the same variables: they are selected by name when
#'   the data used to fit the map had distinct, non-empty column names, each
#'   naming exactly one column of `new_data`, and taken in order otherwise;
#' - a relational map (fitted to dissimilarities) takes the dissimilarities
#'   between the observations used to fit the map (in rows) and the new
#'   observations (in columns), a matrix, for instance a block of
#'   `as.matrix(dist(rbind(training_data, new_observations)))`; the
#'   dissimilarities between the new observations and the prototypes are
#'   given by the relational formula;
#' - a kernel map takes the values of the kernel between the observations
#'   used to fit the map and the new observations, `new_data[i, j]` being
#'   \eqn{K(x_i, y_j)}, where \eqn{x_i} is the i-th training observation and
#'   \eqn{y_j} the j-th new observation, and the squared norms of the new
#'   observations in the feature space of the kernel, \eqn{K(y_j, y_j)}, in
#'   `new_data_norms`;
#' - a map of a Nyström approximation (see [nystrom_data()]) takes the
#'   dissimilarities or the kernel values between the landmarks (in rows)
#'   and the new observations (in columns), from which it computes their
#'   coordinates;
#' - a map of principal coordinates (see [reduced_data()]) takes the new
#'   observations in the original variables, as a numeric matrix or data
#'   frame, or a matrix of the Matrix package, and reduces them on the axes
#'   of the training data.
#'
#' For relational and kernel maps, the squared distances between the
#' observations and the prototypes can be negative, when the
#' dissimilarities are not Euclidean or the kernel is not positive
#' semi-definite: they are replaced by zero, with a warning.
#'
#' A generative topographic mapping (see [fit.gtm_model()]) takes the same
#' representations of new observations as the map of its type of data. Its
#' best matching unit is the unit of largest responsibility, and `predict()`
#' also gives the position of each new observation on the map and its
#' log-likelihood, as [augment()][augment.gtm_fit()] does for the training
#' observations. New observations whose log-likelihood is low are badly
#' represented by the map: compare it with the log-likelihoods of the
#' training observations, e.g. with their 5% quantile.
#'
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @param new_data the new observations, whose representation depends on the
#'   type of the map (see Details).
#' @param new_data_norms the squared norms of the new observations in the
#'   feature space of the kernel (kernel maps only, see Details).
#' @param second_unit whether to give also the second best matching unit of
#'   each observation, the unit of its second closest prototype.
#' @param ... not used.
#' @returns A data frame with one row per new observation and columns
#'
#'   - `.unit`: the index of the best matching unit of the observation;
#'   - `.distance`: the distance between the observation and the prototype of
#'     this unit;
#'   - `.second_unit`: the index of the second best matching unit, when
#'     `second_unit` is `TRUE`;
#'   - for a GTM, `.x` and `.y`, the posterior mean of the observation (see
#'     [posterior_means()]), and `.log_likelihood`, its log-likelihood (see
#'     [logLik()][logLik.gtm_fit()]).
#' @seealso [augment()][augment.som_fit()] to add the units to a data frame,
#'   [quantisation_error()] for the mean of the squared distances.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' train <- sample(nrow(X), 100)
#' model <- som_model(som_grid(5, 5, topology = "hexagonal"))
#'
#' # vector data
#' map <- fit(model, X[train, ])
#' head(predict(map, X[-train, ]))
#'
#' # dissimilarities: between the training and the new observations
#' rmap <- fit(model, dist(X[train, ]))
#' cross <- as.matrix(dist(X))[train, -train]
#' head(predict(rmap, cross, second_unit = TRUE))
#'
#' # linear kernel
#' kmap <- fit(model, as_kernel_matrix(tcrossprod(X[train, ])))
#' head(predict(kmap, tcrossprod(X[train, ], X[-train, ]),
#'   new_data_norms = rowSums(X[-train, ]^2)
#' ))
#'
#' # a GTM: the positions of the new observations and their log-likelihoods
#' gtm <- fit(gtm_model(som_grid(14, 10)), X[train, ])
#' head(predict(gtm, X[-train, ]))
#' @export
predict.som_numeric <- function(object, new_data, ..., second_unit = FALSE) {
  rlang::check_dots_empty()
  new_data_units(object, new_data,
    second_unit = second_unit,
    call = rlang::current_env()
  )
}

#' @rdname predict.som_numeric
#' @export
predict.som_relational <- function(object, new_data, ..., second_unit = FALSE) {
  rlang::check_dots_empty()
  new_data_units(object, new_data,
    second_unit = second_unit,
    call = rlang::current_env()
  )
}

#' @rdname predict.som_numeric
#' @export
predict.som_kernel <- function(object, new_data, new_data_norms, ...,
                               second_unit = FALSE) {
  rlang::check_dots_empty()
  new_data_units(object, new_data, new_data_norms,
    second_unit = second_unit,
    call = rlang::current_env()
  )
}

#' @rdname predict.som_numeric
#' @export
predict.gtm_fit <- function(object, new_data, ..., second_unit = FALSE) {
  call <- rlang::current_env()
  result <- NextMethod()
  ## the method of the maps already warned about the unknown levels
  posterior <- withCallingHandlers(
    gtm_responsibilities(object, new_data, ..., call = call),
    yasomi_warning_novel_level = function(cnd) rlang::cnd_muffle(cnd)
  )
  means <- latent_means(object$model$grid, posterior$responsibilities)
  result$.x <- means$x
  result$.y <- means$y
  result$.log_likelihood <- posterior$log_likelihood
  result
}

#' Assign new observations to the units of a map
#'
#' The computation behind the `predict()` methods, shared with the quality
#' measures so that the errors name the function called by the user.
#'
#' @param object a fitted map (that of a k-means is given by
#'   `kmeans_map()`).
#' @param new_data the new observations, as for `predict()`.
#' @param ... `new_data_norms` for a kernel map, nothing otherwise.
#' @param second_unit whether to find the second best matching units.
#' @param call the environment of the call, for the error messages.
#' @returns The data frame returned by `predict()`.
#' @noRd
new_data_units <- function(object, new_data, ..., second_unit = FALSE,
                           call = rlang::caller_env()) {
  check_flag(second_unit, call = call)
  if (inherits(object, "som_kernel")) {
    return(kernel_units(object, new_data, ...,
      second_unit = second_unit, call = call
    ))
  }
  rlang::check_dots_empty(call = call)
  if (inherits(object, "som_korresp")) {
    abort_korresp_new_data(call)
  }
  if (inherits(object, "som_relational")) {
    return(assignment_frame(
      relational_cross_distances(object, new_data, call = call),
      second_unit
    ))
  }
  new_data <- prepare_new_vectors(object, new_data, call = call)
  if (model_distances(object)) {
    ## the distances of the model of a generalised GTM, or of a GTM with
    ## saliencies
    return(assignment_frame(vector_distances(object, new_data), second_unit))
  }
  if (second_unit) {
    winners <- second_bmu(object$prototypes, new_data)
    unit <- winners[, 1]
  } else {
    unit <- bmu(object$prototypes, new_data)$clusters
  }
  distance <- sqrt(rowSums(
    (new_data - object$prototypes[unit, , drop = FALSE])^2,
    na.rm = TRUE
  ))
  unit_frame(unit, distance, if (second_unit) winners[, 2])
}

#' @rdname new_data_units
#' @param new_data_norms the squared norms of the new observations in the
#'   feature space of the kernel.
#' @noRd
kernel_units <- function(object, new_data, new_data_norms, ..., second_unit,
                         call) {
  rlang::check_dots_empty(call = call)
  assignment_frame(
    kernel_cross_distances(object, new_data, new_data_norms, call = call),
    second_unit
  )
}

#' Squared distances between observations and the prototypes of a map
#'
#' The distances of the quality measures that need every unit (topographic
#' error, energy): Euclidean distances for vector data (those of the model
#' of a generalised GTM, see `mixed_distances()`), the relational formula
#' for dissimilarities, distances in the feature space for kernels.
#'
#' @param object a fitted map.
#' @param new_data new observations, represented as for `predict()`, or
#'   `NULL` for the training data (which must have been kept in the map,
#'   except for a relational map).
#' @param ... `new_data_norms` for a kernel map with new data, nothing
#'   otherwise.
#' @param what the name of the measure, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns A matrix with one row per observation and one column per unit;
#'   the negative squared distances that non-Euclidean dissimilarities or
#'   non positive semi-definite kernels can give are kept.
#' @noRd
observation_distances <- function(object, new_data = NULL, ..., what,
                                  call = rlang::caller_env()) {
  if (!is.null(new_data)) {
    if (inherits(object, "som_kernel")) {
      return(kernel_new_distances(object, new_data, ..., call = call))
    }
    rlang::check_dots_empty(call = call)
    if (inherits(object, "som_korresp")) {
      abort_korresp_new_data(call)
    }
    if (inherits(object, "som_relational")) {
      return(relational_cross_distances(object, new_data, call = call))
    }
    new_data <- prepare_new_vectors(object, new_data,
      arg = "new_data", call = call
    )
    return(vector_distances(object, new_data))
  }
  rlang::check_dots_empty(call = call)
  if (inherits(object, "som_relational")) {
    return(sweep(object$cache$Dalpha, 2, object$cache$nf, "-"))
  }
  if (inherits(object, "som_korresp")) {
    return(korresp_distances(object))
  }
  if (is.null(object$data)) {
    abort_missing_data(paste(what, "without {.arg new_data}"), call = call)
  }
  if (inherits(object, "som_kernel")) {
    sweep(-2 * object$cache$Kp, 2, object$cache$pnorms, "+") +
      diag(object$data)
  } else {
    vector_distances(object, object$data)
  }
}

#' @rdname observation_distances
#' @param new_data_norms the squared norms of the new observations in the
#'   feature space of the kernel.
#' @noRd
kernel_new_distances <- function(object, new_data, new_data_norms, ...,
                                 call) {
  rlang::check_dots_empty(call = call)
  kernel_cross_distances(object, new_data, new_data_norms, call = call)
}

#' Best and second best matching units from squared distances
#'
#' Ties are broken in favour of the first unit.
#'
#' @param distances the squared distances, one row per observation and one
#'   column per unit (see `observation_distances()`).
#' @returns A two-column integer matrix with the best and second best
#'   matching unit of each observation (`NA` for the second one when there
#'   is a single unit).
#' @noRd
winning_units <- function(distances) {
  n <- nrow(distances)
  first <- max.col(-distances, ties.method = "first")
  if (ncol(distances) < 2L) {
    return(cbind(first, NA_integer_, deparse.level = 0))
  }
  distances[cbind(seq_len(n), first)] <- Inf
  cbind(first, max.col(-distances, ties.method = "first"), deparse.level = 0)
}

#' Data frame of the units assigned to observations
#'
#' @param unit the best matching units.
#' @param distance the distances to the prototypes of these units.
#' @param second the second best matching units, or `NULL`.
#' @returns A data frame with columns `.unit`, `.distance` and, when
#'   `second` is not `NULL`, `.second_unit`.
#' @noRd
unit_frame <- function(unit, distance, second = NULL) {
  result <- data.frame(.unit = as.integer(unit), .distance = unname(distance))
  if (!is.null(second)) {
    result$.second_unit <- as.integer(second)
  }
  result
}

#' Assign observations from their squared distances to the prototypes
#'
#' Ties are broken in favour of the first unit, as in the training loops of
#' the relational and kernel maps.
#'
#' @param distances the squared distances, one row per observation and one
#'   column per unit.
#' @param second_unit whether to find the second best matching units.
#' @returns A data frame (see `unit_frame()`); negative squared distances
#'   are replaced by zero, with a warning.
#' @noRd
assignment_frame <- function(distances, second_unit) {
  n <- nrow(distances)
  second <- NULL
  if (second_unit) {
    winners <- ordered_winners(distances)
    unit <- winners[, 1]
    second <- winners[, 2]
  } else {
    unit <- apply(distances, 1, which.min)
  }
  squared <- relational_keep_positive(distances[cbind(seq_len(n), unit)])
  unit_frame(unit, sqrt(squared), second)
}

#' Best and second best matching units, by ordering the distances
#'
#' Ties are broken in favour of the first unit (`order()` is stable), as in
#' the training loops of the relational and kernel maps.
#'
#' @param distances the distances (or quantities in the same order), one
#'   row per observation and one column per unit.
#' @returns A two-column matrix with the best and second best matching
#'   units of each observation; the second is `NA` in a map with a single
#'   unit.
#' @noRd
ordered_winners <- function(distances) {
  if (ncol(distances) < 2L) {
    return(cbind(rep(1L, nrow(distances)), NA_integer_, deparse.level = 0))
  }
  ordered <- apply(distances, 1, order)
  t(ordered[1:2, , drop = FALSE])
}

#' Prepare new vector data for a map
#'
#' @param object a map fitted to vector data.
#' @param new_data a matrix or data frame of new observations; for a map
#'   fitted with a coding (factors or a formula), a data frame with the
#'   variables of the map, coded as the training data (`code_new_data()`).
#' @param scale whether to scale the data as the training data (see the
#'   `scaling` argument of [som_model()]).
#' @param arg the name of the argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns A numeric matrix with the variables of the map, selected by name
#'   when they can be (see `select_by_name()`), scaled as the training data
#'   when `scale` is `TRUE`.
#' @noRd
prepare_new_vectors <- function(object, new_data, scale = TRUE,
                                arg = rlang::caller_arg(new_data),
                                call = rlang::caller_env()) {
  force(arg)
  if (inherits(object, "som_nystrom")) {
    new_data <- nystrom_new_data(object$nystrom, new_data, arg, call)
  }
  if (inherits(object, "som_reduced")) {
    new_data <- reduced_new_data(object$reduction, new_data, arg, call)
  }
  if (!is.null(object$coding)) {
    new_data <- code_new_data(object$coding, new_data, arg, call)
  }
  variables <- colnames(object$prototypes)
  if (select_by_name(variables, colnames(new_data))) {
    new_data <- new_data[, variables, drop = FALSE]
  }
  vectors <- (is.data.frame(new_data) || is.numeric(new_data)) &&
    !inherits(new_data, "dist") && !inherits(new_data, "kernel_matrix")
  if (!vectors) {
    cli::cli_abort(
      c("{.arg {arg}} must be a numeric matrix or data frame",
        "x" = "{.arg {arg}} is {.obj_type_friendly {new_data}}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  new_data <- prepare_data(new_data,
    missing = TRUE, training = FALSE, arg = arg,
    call = call
  )
  check_dimension(new_data, ncol(object$prototypes),
    "one column per variable of the map",
    rows = FALSE, arg = arg, call = call
  )
  if (scale) apply_scaling(new_data, object$scaling) else new_data
}

#' Whether to select the variables of new data by name
#'
#' The names identify the variables (or the dissimilarities) only when
#' those of the map are non-empty, not missing and unique, and each of them
#' names exactly one column (or element) of the new data (#112); otherwise
#' they are taken in order.
#'
#' @param variables the names of the variables of the map (`NULL` when the
#'   training data had none).
#' @param columns the column names of the new data, or the names of its
#'   elements (`NULL` when it has none).
#' @returns `TRUE` or `FALSE`.
#' @noRd
select_by_name <- function(variables, columns) {
  if (is.null(variables) || is.null(columns)) {
    return(FALSE)
  }
  keys <- !anyNA(variables) && all(nzchar(variables)) &&
    !anyDuplicated(variables)
  keys && all(tabulate(match(columns, variables), length(variables)) == 1L)
}

#' Squared distances between new observations and the prototypes
#'
#' `relational_cross_distances()` applies the relational formula to the
#' dissimilarities between the training and the new observations;
#' `kernel_cross_distances()` computes the squared distances in the feature
#' space of the kernel.
#'
#' @param object a relational or kernel map.
#' @param new_data the dissimilarities or the kernel values between the
#'   training observations (in rows) and the new observations (in columns).
#' @param new_data_norms the squared norms of the new observations in the
#'   feature space (kernel maps).
#' @param call the environment of the call, for the error messages.
#' @returns A matrix with one row per new observation and one column per
#'   unit; negative values are kept.
#' @noRd
relational_cross_distances <- function(object, new_data,
                                       call = rlang::caller_env()) {
  new_data <- combine_new_dissimilarities(object, new_data, call)
  check_cross_matrix(object, new_data, "dissimilarities", call = call)
  t(sweep(object$prototypes %*% (new_data^2), 1, object$cache$nf, "-"))
}

#' @rdname relational_cross_distances
#' @noRd
kernel_cross_distances <- function(object, new_data, new_data_norms,
                                   call = rlang::caller_env()) {
  if (missing(new_data_norms)) {
    abort_new_data_norms(call = call)
  }
  check_cross_matrix(object, new_data, "kernel values", call = call)
  if (!is.numeric(new_data_norms) || length(new_data_norms) != ncol(new_data)) {
    cli::cli_abort(
      c("{.arg new_data_norms} must have one value per new observation
        (column of {.arg new_data})",
        "x" = "{.arg new_data_norms} has length
          {.val {length(new_data_norms)}}, expected {.val {ncol(new_data)}}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  n_kp <- object$prototypes %*% new_data
  shifted <- sweep(-2 * n_kp, 1, object$cache$pnorms, "+")
  t(sweep(shifted, 2, new_data_norms, "+"))
}

#' Check a matrix between the training and the new observations
#'
#' @param object a relational or kernel map.
#' @param new_data the matrix to check.
#' @param what what the matrix holds, for the error message.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `NULL`, invisibly; called for its side effect.
#' @noRd
check_cross_matrix <- function(object, new_data, what, arg = "new_data",
                               call = rlang::caller_env()) {
  if (!(is.matrix(new_data) && is.numeric(new_data))) {
    cli::cli_abort(
      c("{.arg {arg}} must be a matrix of {what} between the training and
        the new observations",
        "x" = "{.arg {arg}} is {.obj_type_friendly {new_data}}.",
        "i" = "Give one row per observation used to fit the map and one
          column per new observation."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  check_dimension(new_data, ncol(object$prototypes),
    "one row per observation used to fit the map",
    arg = arg, call = call
  )
  invisible(NULL)
}

#' Distances between the training observations and their prototypes
#'
#' @param object a fitted map (that of a k-means is given by
#'   `kmeans_map()`).
#' @param call the environment of the call, for the error messages.
#' @returns The distance between each training observation and the
#'   prototype of its unit (negative squared distances are replaced by
#'   zero, with a warning).
#' @noRd
training_distances <- function(object, call = rlang::caller_env()) {
  units <- object$unit
  index <- cbind(seq_along(units), units)
  if (inherits(object, "som_relational")) {
    squared <- object$cache$Dalpha[index] - object$cache$nf[units]
  } else if (inherits(object, "som_korresp")) {
    squared <- korresp_distances(object)[index]
  } else {
    if (is.null(object$data)) {
      abort_missing_data(paste("{.fn augment} on a", som_type(object), "map"),
        hint = "Fit the map with {.code keep_data = TRUE}.",
        call = call
      )
    }
    if (inherits(object, "som_kernel")) {
      squared <- diag(object$data) - 2 * object$cache$Kp[index] +
        object$cache$pnorms[units]
    } else {
      squared <- rowSums(
        (object$data - object$prototypes[units, , drop = FALSE])^2,
        na.rm = TRUE
      )
    }
  }
  sqrt(relational_keep_positive(squared))
}
