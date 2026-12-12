#' Record the trace of a training loop
#'
#' Creates a recorder for the trace of the R training loops, in the format of
#' the trace returned by `cpp_batch_som()`.
#'
#' @param keep_history whether to keep the prototypes used by each
#'   assignment.
#' @returns A list of three functions: `add(step, radius, iteration, error,
#'   stable, oscillating = FALSE, prototypes = NULL)` records one assignment
#'   of the observations (`iteration` is `NA` for the final assignment) to
#'   `prototypes`, `get()` returns the trace, a data frame with one row per
#'   assignment, and `history()` the prototypes used by the assignments, an
#'   array (units x columns x assignments), or `NULL` when they are not
#'   kept.
#' @noRd
trace_recorder <- function(keep_history = FALSE) {
  rows <- list()
  kept <- list()
  list(
    add = function(step, radius, iteration, error, stable,
                   oscillating = FALSE, prototypes = NULL) {
      rows[[length(rows) + 1L]] <<- data.frame(
        step = step, radius = radius, iteration = iteration,
        error = error, stable = stable, oscillating = oscillating
      )
      if (keep_history) {
        kept[[length(kept) + 1L]] <<- unname(prototypes)
      }
      invisible(NULL)
    },
    get = function() do.call(rbind, rows),
    history = function() {
      if (keep_history) simplify2array(kept, higher = TRUE)
    }
  )
}

#' Report the training of a self-organising map
#'
#' Reports the quantisation error reached with each radius and, in the
#' `"stepwise"` annealing mode, the number of epochs and whether the
#' partition was stable or oscillating, as a message of class
#' `"yasomi_message_training"`.
#'
#' @param trace the training trace, a data frame with columns `step`,
#'   `radius`, `iteration`, `error`, `stable` and optionally `oscillating`.
#' @param model the SOM specification.
#' @returns `NULL`, invisibly.
#' @noRd
report_training <- function(trace, model) {
  if (is.null(trace$oscillating)) {
    trace$oscillating <- FALSE
  }
  online <- inherits(model$algorithm, "som_online")
  continuous <- online || model$algorithm$annealing == "continuous"
  epochs <- trace[!is.na(trace$iteration), ]
  lines <- vapply(split(epochs, epochs$step), function(step) {
    last <- nrow(step)
    epochs <- sprintf("%d epoch%s", last, if (last > 1) "s" else "")
    status <- if (continuous) {
      ""
    } else if (step$stable[last]) {
      paste0(" after ", epochs, " (stable)")
    } else if (step$oscillating[last]) {
      paste0(" after ", epochs, " (oscillating)")
    } else {
      paste0(" after ", epochs, " (not stable)")
    }
    paste0(
      "Radius ", format(step$radius[1], digits = 4), ": error ",
      format(step$error[last], digits = 6), status
    )
  }, character(1))
  # nolint next: object_usage_linter. Used in a cli message.
  mode <- if (online) {
    paste(
      "Online training,", format(max(trace$iteration), big.mark = ","),
      "presentations,"
    )
  } else if (continuous) {
    "Continuous annealing"
  } else {
    "Stepwise annealing"
  }
  # nolint next: object_usage_linter. Used in a cli message.
  neighbourhood <- paste0(
    model$neighbourhood,
    if (model$normalised) " (normalised)" else ""
  )
  # nolint next: object_usage_linter. Used in a cli message.
  final_error <- trace$error[nrow(trace)]
  cli::cli_inform(
    c(
      "i" = "{mode} over {length(model$radii)} radi{?us/i},
        {neighbourhood} neighbourhood, {model$assignment} assignment rule.",
      rlang::set_names(lines, rep("*", length(lines))),
      "v" = "Final quantisation error: {format(final_error, digits = 6)}."
    ),
    class = "yasomi_message_training"
  )
  invisible(NULL)
}
