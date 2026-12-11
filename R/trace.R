#' Record the trace of a training loop
#'
#' Creates a recorder for the trace of the R training loops, in the format of
#' the trace returned by `cpp_batch_som()`.
#'
#' @returns A list of two functions: `add(step, radius, iteration, error,
#'   stable, oscillating = FALSE)` records one assignment of the observations
#'   (`iteration` is `NA` for the final assignment) and `get()` returns the
#'   trace, a data frame with one row per assignment.
#' @noRd
trace_recorder <- function() {
  rows <- list()
  list(
    add = function(step, radius, iteration, error, stable,
                   oscillating = FALSE) {
      rows[[length(rows) + 1L]] <<- data.frame(
        step = step, radius = radius, iteration = iteration,
        error = error, stable = stable, oscillating = oscillating
      )
      invisible(NULL)
    },
    get = function() do.call(rbind, rows)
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
  continuous <- model$algorithm$annealing == "continuous"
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
  mode <- if (continuous) "Continuous" else "Stepwise"
  # nolint next: object_usage_linter. Used in a cli message.
  neighbourhood <- paste0(
    model$neighbourhood,
    if (model$normalised) " (normalised)" else ""
  )
  # nolint next: object_usage_linter. Used in a cli message.
  final_error <- trace$error[nrow(trace)]
  cli::cli_inform(
    c(
      "i" = "{mode} annealing over {length(model$radii)} radi{?us/i},
        {neighbourhood} neighbourhood, {model$assignment} assignment rule.",
      rlang::set_names(lines, rep("*", length(lines))),
      "v" = "Final quantisation error: {format(final_error, digits = 6)}."
    ),
    class = "yasomi_message_training"
  )
  invisible(NULL)
}
