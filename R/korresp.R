#' Extended profiles of the rows and the columns of a contingency table
#'
#' Describes the rows and the columns of a contingency table in the
#' chi-squared geometry of correspondence analysis, and extends each of
#' them by the mean profile of the other dimension given it (see the
#' section "Contingency tables" of `fit.som_model()`).
#'
#' @param table a two-dimensional contingency table.
#' @param call the environment of the call, for the error messages.
#' @returns A list with components `data`, the extended profiles (the rows,
#'   then the columns of the table, one per row), `weights`, their masses,
#'   `rows` and `columns`, the dimensions of the table, `conditional`, the
#'   conditional distributions of the columns given the rows (`row`, one
#'   row per row of the table) and of the rows given the columns (`column`),
#'   `labels`, the names of the rows and of the columns, and `kind`,
#'   `"table"`.
#' @noRd
korresp_data <- function(table, call) {
  check_contingency_table(table, call)
  counts <- matrix(as.numeric(table), nrow(table), ncol(table))
  p <- counts / sum(counts)
  r <- rowSums(p)
  c <- colSums(p)
  # p[i, j] / (r[i] sqrt(c[j])): Euclidean distances between the rows are
  # chi-squared distances between their profiles; the same for the columns
  rows <- p / r / rep(sqrt(c), each = nrow(p))
  columns <- t(p) / c / rep(sqrt(r), each = ncol(p))
  given_row <- p / r
  given_column <- t(p) / c
  data <- rbind(
    cbind(rows, given_row %*% columns),
    cbind(given_column %*% rows, columns)
  )
  labels <- table_labels(table)
  dimnames(data) <- list(
    c(labels$rows, labels$columns),
    make.unique(c(labels$columns, labels$rows))
  )
  list(
    data = data, weights = c(r, c), rows = nrow(p), columns = ncol(p),
    conditional = list(row = given_row, column = given_column),
    labels = labels, kind = "table"
  )
}

#' Labels of the rows and the columns of a contingency table
#'
#' @param table a two-dimensional contingency table.
#' @returns A list with components `rows` and `columns`, character vectors
#'   (the indices when the table has no names).
#' @noRd
table_labels <- function(table) {
  names <- dimnames(table)
  rows <- names[[1]]
  columns <- names[[2]]
  list(
    rows = if (is.null(rows)) as.character(seq_len(nrow(table))) else rows,
    columns = if (is.null(columns)) {
      as.character(seq_len(ncol(table)))
    } else {
      columns
    }
  )
}

#' Check a contingency table
#'
#' @param table the table.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_contingency_table <- function(table, call) {
  if (length(dim(table)) != 2L) {
    cli::cli_abort(
      c("A contingency table must have two dimensions",
        "x" = "It has {length(dim(table))} dimension{?s}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  counts <- as.numeric(table)
  if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0)) {
    cli::cli_abort(
      "A contingency table must hold finite non-negative counts",
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  margins <- c(rowSums(table), colSums(table))
  if (any(margins == 0)) {
    cli::cli_abort(
      c("The rows and the columns of a contingency table must not be empty",
        "x" = "{sum(rowSums(table) == 0)} row{?s} and
               {sum(colSums(table) == 0)} column{?s} have no count."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  invisible(NULL)
}

#' Fit a self-organising map to a contingency table
#'
#' The method of the internal generic `fit_som()` for contingency tables
#' (KORRESP, see `fit.som_model()`).
#'
#' @inheritParams fit_som
#' @returns A fitted map of class `"som_korresp"`, `"som_numeric"` and
#'   `"som_fit"`.
#' @noRd
#' @export
fit_som.table <- function(data, model, weights, keep_data, keep_history,
                          verbose, call) {
  if (!is.null(weights)) {
    cli::cli_abort(
      c("The rows and the columns of a contingency table are weighted by
         their margins",
        "i" = "Give no {.arg weights}: the counts weight the table."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  check_korresp_model(model, data, "contingency tables", call)
  korresp_fit(korresp_data(data, call), model, keep_history, verbose,
    type = "contingency", call = call
  )
}

#' Refuse the settings that KORRESP and KDISJ do not implement
#'
#' @param model the SOM specification.
#' @param data the data, for the message of the median algorithm.
#' @param what the type of data, for the messages.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_korresp_model <- function(model, data, what, call) {
  if (inherits(model$algorithm, "som_median")) {
    abort_median(data, call)
  }
  if (model$assignment != "single") {
    abort_assignment(model$assignment, what, call = call)
  }
  check_not_robust(model$algorithm, what, call = call)
}

#' Fit KORRESP or KDISJ to the extended vectors of a table
#'
#' @param prepared the list given by `korresp_data()` or `kdisj_data()`.
#' @param model the SOM specification.
#' @param keep_history whether to keep the prototypes of each assignment.
#' @param verbose whether to report the training.
#' @param type the type of the maps whose prototypes can start the
#'   training (see `som_init_given()`).
#' @param class the class of the map before `"som_korresp"`, or `NULL`.
#' @param call the environment of the call, for the error messages.
#' @returns A fitted map of classes `class`, `"som_korresp"`,
#'   `"som_numeric"` and `"som_fit"`.
#' @noRd
korresp_fit <- function(prepared, model, keep_history, verbose, type,
                        class = NULL, call) {
  init <- model$init
  if (identical(init$type, type)) {
    init$type <- "numerical"
  }
  prototypes <- compute_init(init, prepared$data, model$grid,
    prepared$weights,
    call = call
  )$prototypes
  control <- model_control(model, keep_history)
  result <- if (inherits(model$algorithm, "som_online")) {
    online_korresp(model$grid, prepared, prototypes, model, keep_history)
  } else {
    korresp_som(model$grid, prepared, prototypes, control)
  }
  if (verbose) {
    report_training(result$trace, model)
  }
  dimnames(result$prototypes) <- list(NULL, colnames(prepared$data))
  if (!is.null(result$history)) {
    dimnames(result$history) <- list(NULL, colnames(prepared$data), NULL)
  }
  map <- new_som_fit(model, result$prototypes, result$unit, result$trace,
    data = prepared$data, weights = prepared$weights,
    history = result$history, class = c(class, "som_korresp", "som_numeric")
  )
  names(map$unit) <- rownames(prepared$data)
  map$korresp <- list(rows = prepared$rows, columns = prepared$columns)
  map
}

#' Types of the observations of a map of a table
#'
#' @param object a map fitted to a contingency or a disjunctive table.
#' @returns A factor with the type of each observation: `"row"` or
#'   `"column"` for a contingency table, `"individual"` or `"level"` for a
#'   disjunctive table.
#' @noRd
korresp_types <- function(object) {
  types <- if (inherits(object, "som_kdisj")) {
    c("individual", "level")
  } else {
    c("row", "column")
  }
  factor(
    rep(types, c(object$korresp$rows, object$korresp$columns)),
    levels = types
  )
}

#' Parts of the extended profiles of a contingency table
#'
#' @param rows,columns the dimensions of the table.
#' @returns A list with the indices of the rows (`row_obs`) and of the
#'   columns (`column_obs`) among the extended profiles, and of the
#'   coordinates of their profiles (`row_part` and `column_part`).
#' @noRd
korresp_parts <- function(rows, columns) {
  list(
    row_obs = seq_len(rows), column_obs = rows + seq_len(columns),
    row_part = seq_len(columns), column_part = columns + seq_len(rows)
  )
}

#' Best matching units of the rows and the columns of a contingency table
#'
#' The rows are compared with the prototypes on the coordinates of their
#' profiles only, and so are the columns.
#'
#' @param prototypes the prototypes, in the space of the extended profiles.
#' @param prepared the list given by `korresp_data()`.
#' @returns A list with components `unit`, the units of the rows then of
#'   the columns, and `error`, the weighted mean of their squared distances
#'   to the prototypes of their units.
#' @noRd
korresp_bmu <- function(prototypes, prepared) {
  parts <- korresp_parts(prepared$rows, prepared$columns)
  winners <- function(obs, part) {
    cpp_bmu(
      prototypes[, part, drop = FALSE], prepared$data[obs, part, drop = FALSE],
      prepared$weights[obs], yasomi_threads()
    )
  }
  rows <- winners(parts$row_obs, parts$row_part)
  columns <- winners(parts$column_obs, parts$column_part)
  # the rows and the columns have a total weight of 1 each
  list(
    unit = as.integer(c(rows$clusters, columns$clusters)),
    error = (rows$error + columns$error) / 2
  )
}

#' Squared distances between the rows and columns of a table and the
#' prototypes
#'
#' @param object a map fitted to a contingency table.
#' @returns A matrix with one row per row and column of the table and one
#'   column per unit, the squared distances on the coordinates of their
#'   profiles.
#' @noRd
korresp_distances <- function(object) {
  parts <- korresp_parts(object$korresp$rows, object$korresp$columns)
  part_distances <- function(obs, part) {
    t(cross_distances(
      object$prototypes[, part, drop = FALSE],
      object$data[obs, part, drop = FALSE]
    ))^2
  }
  rbind(
    part_distances(parts$row_obs, parts$row_part),
    part_distances(parts$column_obs, parts$column_part)
  )
}

#' Distances along the grid between the units of the rows and the columns
#' of a contingency table
#'
#' @param object a map fitted to a contingency table.
#' @param winners the two-column matrix of the best and second best
#'   matching units of the rows, then of the columns, of the table.
#' @param diagonals whether the diagonal units of a rectangular grid are
#'   neighbours.
#' @returns The length of the shortest path along the prior structure
#'   between the two units of each row of `winners` (see
#'   `prototype_path_lengths()`), the distances between neighbouring
#'   prototypes being computed on the part of the row profiles for the rows
#'   of the table, and on the part of the column profiles for its columns.
#' @noRd
korresp_path_lengths <- function(object, winners, diagonals = FALSE) {
  parts <- korresp_parts(object$korresp$rows, object$korresp$columns)
  lengths <- function(part, units) {
    distances <- c(stats::dist(object$prototypes[, part, drop = FALSE]))
    prototype_path_lengths(
      new_som_prototype_dist(distances, object$model$grid), units, diagonals
    )
  }
  rows <- seq_len(object$korresp$rows)
  c(
    lengths(parts$row_part, winners[rows, , drop = FALSE]),
    lengths(parts$column_part, winners[-rows, , drop = FALSE])
  )
}

#' Abort on new data for a map of a contingency table
#'
#' @param call the environment of the call, for the error message.
#' @returns Nothing: stops.
#' @noRd
abort_korresp_new_data <- function(call) {
  cli::cli_abort(
    c("New data are not implemented for the maps of contingency tables",
      "i" = "{.fn augment} gives the units of the rows and the columns of
             the table."
    ),
    class = "yasomi_error_unsupported",
    call = call
  )
}

#' Batch KORRESP and KDISJ
#'
#' The batch SOM of the extended profiles of the rows and the columns of a
#' contingency table, weighted by their masses, whose rows are assigned on
#' the coordinates of their profiles and the columns on theirs. For a
#' disjunctive table (KDISJ), the individuals are the rows and the levels
#' the columns, and the levels update the second part of the prototypes
#' only (`kdisj_update()`).
#'
#' @param grid the prior structure.
#' @param prepared the list given by `korresp_data()` or `kdisj_data()`.
#' @param prototypes the initial prototypes.
#' @param control the training parameters given by `model_control()`.
#' @returns A list with components `prototypes`, `unit`, `trace` and
#'   `history`.
#' @noRd
korresp_som <- function(grid, prepared, prototypes, control) {
  data <- prepared$data
  weights <- prepared$weights
  units <- grid$size
  assign <- function(state) {
    winners <- korresp_bmu(state$prototypes, prepared)
    c(winners, list(prototypes = state$prototypes))
  }
  update <- function(state, radius) {
    nv <- neighborhood(grid, radius, control$kernel.fun,
      normalised = control$normalised
    )
    if (identical(prepared$kind, "disjunctive")) {
      state$prototypes <- kdisj_update(
        state$prototypes, state$unit, nv, prepared, control$cut
      )
      return(state)
    }
    sums <- nv %*% weighted_unit_sums(data, state$unit, weights, units)
    norms <- drop(nv %*% weighted_counts(state$unit, weights, units))
    updated <- norms > control$cut
    state$prototypes[updated, ] <- (sums / norms)[updated, ]
    state
  }
  result <- batch_schedule(
    control,
    list(unit = rep(1L, nrow(data)), prototypes = as.matrix(prototypes)),
    assign, update
  )
  list(
    prototypes = result$state$prototypes, unit = result$state$unit,
    trace = result$trace, history = result$history
  )
}

#' Online KORRESP and KDISJ
#'
#' Presents alternately a row and a column of the table, drawn according
#' to their masses: a row is extended by the profile of a column drawn
#' from its conditional distribution given the row, and a column by the
#' profile of a row drawn in the same way (Cottrell et al., 2004). The
#' best matching unit of a row is searched on the coordinates of its
#' profile, and all the coordinates of the prototypes are updated. After
#' the presentations of each radius, all the rows and columns are
#' assigned.
#'
#' For a disjunctive table (KDISJ), the individuals and the levels are
#' drawn uniformly. An individual is extended by the column of its rarest
#' level, drawn at random among its rarest levels when several are equally
#' rare. A level is not extended: it updates the second part of the
#' prototypes only.
#'
#' @param grid the prior structure.
#' @param prepared the list given by `korresp_data()` or `kdisj_data()`.
#' @param prototypes the initial prototypes.
#' @param model the SOM specification.
#' @param keep_history whether to keep the prototypes of each assignment.
#' @returns A list with components `prototypes`, `unit`, `trace` and
#'   `history`.
#' @noRd
online_korresp <- function(grid, prepared, prototypes, model, keep_history) {
  control <- model_control(model, keep_history)
  algorithm <- model$algorithm
  parts <- korresp_parts(prepared$rows, prepared$columns)
  data <- prepared$data
  n <- nrow(data)
  schedule <- online_schedule(algorithm, n, grid$size, length(model$radii))
  # odd presentations are rows, even ones columns
  is_row <- seq_len(schedule$iterations) %% 2 == 1
  presented <- integer(schedule$iterations)
  presented[is_row] <- sample.int(prepared$rows, sum(is_row),
    replace = TRUE, prob = prepared$weights[parts$row_obs]
  )
  presented[!is_row] <- sample.int(prepared$columns, sum(!is_row),
    replace = TRUE, prob = prepared$weights[parts$column_obs]
  )
  draw <- function(probabilities) {
    sample.int(length(probabilities), 1L, prob = probabilities)
  }
  disjunctive <- identical(prepared$kind, "disjunctive")
  recorder <- trace_recorder(keep_history)
  unit <- NULL
  prototypes <- as.matrix(prototypes)
  for (k in seq_along(model$radii)) {
    nv <- neighborhood(grid, model$radii[k], control$kernel.fun,
      normalised = control$normalised
    )
    for (t in which(schedule$block == k)) {
      i <- presented[t]
      # the coordinates updated: all but the first part of a level
      updated <- seq_len(ncol(prototypes))
      if (is_row[t]) {
        part <- parts$row_part
        other <- parts$column_obs[if (disjunctive) {
          rarest_level(prepared$rarest[[i]])
        } else {
          draw(prepared$conditional$row[i, ])
        }]
        vector <- c(data[i, part], data[other, parts$column_part])
      } else {
        part <- parts$column_part
        own <- parts$column_obs[i]
        if (disjunctive) {
          vector <- data[own, ]
          updated <- part
        } else {
          other <- parts$row_obs[draw(prepared$conditional$column[i, ])]
          vector <- c(data[other, parts$row_part], data[own, part])
        }
      }
      gaps <- prototypes[, part, drop = FALSE] -
        rep(vector[part], each = grid$size)
      winner <- which.min(rowSums(gaps^2))
      influence <- schedule$rates[t] * nv[winner, ]
      influence[nv[winner, ] <= algorithm$cut] <- 0
      current <- prototypes[, updated, drop = FALSE]
      prototypes[, updated] <- current +
        influence * (rep(vector[updated], each = grid$size) - current)
    }
    assigned <- korresp_bmu(prototypes, prepared)
    recorder$add(k, model$radii[k], sum(schedule$block <= k), assigned$error,
      identical(unit, assigned$unit),
      prototypes = prototypes
    )
    unit <- assigned$unit
  }
  list(
    prototypes = prototypes, unit = unit, trace = recorder$get(),
    history = recorder$history()
  )
}

#' The rarest level of an individual, at random among the ties
#'
#' @param levels the rarest levels of the individual.
#' @returns One of them, drawn at random when there are several.
#' @noRd
rarest_level <- function(levels) {
  if (length(levels) == 1L) levels else levels[sample.int(length(levels), 1L)]
}
