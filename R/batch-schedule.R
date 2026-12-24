#' Annealing schedule of the batch algorithms written in R
#'
#' Runs the assignments and updates of a batch algorithm in the annealing
#' mode given by `control$mode`, with the same sequence as the compiled
#' loop of the numerical SOM (`cpp_batch_som()`): in the `"continuous"`
#' mode, one assignment and one update per radius, then a final
#' assignment; in the `"stepwise"` mode, assignments and updates with each
#' radius until the assignment is stable (at most `control$max.iter`
#' epochs), the update after the last epoch of a radius using the next
#' radius, and a final assignment when the last epoch changed the
#' assignment. As the loops of the relational and kernel SOMs, the
#' `"stepwise"` mode also moves to the next radius when the assignment
#' oscillates (it is the assignment before the previous one), which the
#' trace records in its `oscillating` column.
#'
#' The batch k-means (`control$kmeans`) is a single radius of the
#' `"stepwise"` mode, with the exceptions of the compiled loop: no cluster
#' holds the observations at the start, so that the first assignment always
#' counts as a change; the oscillations are not looked for; and when the
#' last epoch changed the assignment, an update precedes the final
#' assignment.
#'
#' @param control the training parameters given by `model_control()`.
#' @param state the state of the algorithm, a list whose component `unit`
#'   holds the current assignment of the observations (every observation
#'   starts assigned to the first unit, as in the compiled loop).
#' @param assign a function of the state that assigns the observations to
#'   the units and returns a list with components `unit` (the units),
#'   `error` (the quantisation error) and `prototypes` (the prototypes used,
#'   for the history).
#' @param update a function of the state and of a radius that updates the
#'   prototypes and returns the new state.
#' @returns A list with components `state`, the final state, `trace` and
#'   `history` (see `trace_recorder()`).
#' @noRd
batch_schedule <- function(control, state, assign, update) {
  tr <- trace_recorder(control$keep_history)
  continuous <- control$mode == "continuous"
  # one assignment, recorded in the trace; `previous` is the assignment
  # before the current one
  step <- function(epoch, s, radius, iteration) {
    assignment <- assign(epoch$state)
    changed <- !identical(assignment$unit, epoch$state$unit)
    oscillating <- !continuous && !control$kmeans &&
      identical(assignment$unit, epoch$previous)
    tr$add(s, radius, iteration, assignment$error, !changed, oscillating,
      prototypes = assignment$prototypes
    )
    previous <- epoch$state$unit
    epoch$state$unit <- assignment$unit
    list(
      state = epoch$state, previous = previous, changed = changed,
      oscillating = oscillating
    )
  }
  if (control$kmeans) {
    state["unit"] <- list(NULL)
  }
  radii <- control$radii
  steps <- length(radii)
  epoch <- list(state = state, previous = NULL, changed = TRUE)
  if (continuous) {
    for (r in seq_len(steps)) {
      epoch <- step(epoch, r, radii[r], 1L)
      epoch$state <- update(epoch$state, radii[r])
    }
  } else {
    radius <- radii[1]
    for (r in seq_len(steps)) {
      for (iteration in seq_len(control$max.iter)) {
        epoch <- step(epoch, r, radii[r], iteration)
        # when the partition is stable or oscillates, or when the last
        # epoch is reached, the update uses the next radius
        next_radius <- !epoch$changed || epoch$oscillating ||
          iteration == control$max.iter
        if (next_radius) {
          if (r == steps) {
            break
          }
          radius <- radii[r + 1]
        }
        epoch$state <- update(epoch$state, radius)
        if (!epoch$changed || epoch$oscillating) {
          break
        }
      }
    }
  }
  if (epoch$changed && control$kmeans) {
    epoch$state <- update(epoch$state, radius)
  }
  if (epoch$changed || continuous) {
    epoch <- step(epoch, steps, radii[steps], NA_integer_)
  }
  list(state = epoch$state, trace = tr$get(), history = tr$history())
}
