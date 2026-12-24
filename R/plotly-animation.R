## Animation of the training on the projection of som_plotly(type =
## "projection", animate = TRUE) (#92): the prototypes of each assignment,
## kept by fit(keep_history = TRUE), as the frames of plotly.js, with a
## slider of the assignments and buttons to play and pause. plotly R writes
## every number with 17 digits: the positions are coded as integers, from
## which inst/js/plotly-animation.js builds the frames in the page.

#' Check the argument `animate` of `som_plotly()`
#'
#' @param object a fitted map.
#' @param animate whether to animate the training.
#' @param call the environment of the call, for the error messages.
#' @param duration the argument `frame_duration` of `som_plotly()`.
#' @returns `animate`; an error when the map has no history, or when
#'   `duration` is not a positive number.
#' @noRd
check_animation <- function(object, animate, call, duration = 100) {
  check_flag(animate, arg = "animate", call = call)
  check_number(duration, positive = TRUE, arg = "frame_duration", call = call)
  if (animate && is.null(object$history)) {
    cli::cli_abort(
      c("The animation of the training needs the prototypes of each
         assignment",
        "x" = "The map was fitted with {.code keep_history = FALSE}.",
        "i" = "Fit the map with {.code keep_history = TRUE}."
      ),
      class = "yasomi_error_missing_data", call = call
    )
  }
  animate
}

#' Animate the training on the projection
#'
#' @param figure the projection of the map (see `projection_plotly()`).
#' @param object the fitted map, with its history.
#' @param display the projection (see `projection_display()`).
#' @param edges,prototypes the indices (from 1) of the traces of the edges
#'   between neighbouring units (`NA` without edges) and of the prototypes.
#' @param duration the time for which the animation shows each assignment,
#'   in milliseconds, the transition to the next one taking 60% of it
#'   (300 and 200 milliseconds before #179: too slow).
#' @returns The figure, with the data of a frame per assignment of the
#'   training (see `animation_frames()`), built in the page by the script
#'   of `animation_script()`, the range of the axes covering every frame, a
#'   slider of
#'   the assignments below the plot, at the last one (the map fitted), and
#'   buttons below it that play the training from its start and pause it
#'   (beside the slider, they would cover it on a narrow figure).
#' @noRd
with_animation <- function(figure, object, display, edges, prototypes,
                           duration = 100) {
  history <- object$history
  total <- dim(history)[3]
  units <- dim(history)[1]
  shown <- animation_steps(object, total)
  steps <- length(shown)
  projected <- lapply(shown, function(k) {
    display$project(matrix(history[, , k], units))
  })
  ## the axes keep their ranges during the animation
  observations <- display$data[display$data$kind == "observation", ]
  everything <- rbind(
    do.call(rbind, projected), cbind(observations$x, observations$y)
  )
  ranges <- apply(everything, 2, grDevices::extendrange)
  ## the positions on a lattice of a ten-thousandth of the extent of the
  ## plot
  origin <- ranges[1, ]
  step <- max(ranges[2, ] - ranges[1, ]) / 1e4
  coded <- lapply(projected, function(points) {
    list(
      x = I(as.integer(round((points[, 1] - origin[1]) / step))),
      y = I(as.integer(round((points[, 2] - origin[2]) / step)))
    )
  })
  pairs <- if (!is.na(edges)) display$edges
  frames <- list(
    origin = I(origin), step = step, positions = coded,
    from = if (!is.null(pairs)) I(pairs$from - 1L),
    to = if (!is.null(pairs)) I(pairs$to - 1L),
    edges = if (!is.na(edges)) edges - 1L, prototypes = prototypes - 1L
  )
  figure <- htmlwidgets::onRender(figure, animation_script(), data = frames)
  layout <- figure$x$layout
  layout$xaxis$range <- ranges[, 1]
  layout$yaxis$range <- ranges[, 2]
  layout <- fixed_ranges(layout)
  ## the radius of each assignment of a map, or the log-likelihood of
  ## each iteration of a GTM, from the trace of the training
  gtm <- inherits(object, "gtm_fit")
  traced <- nrow(object$trace) == total
  detail <- if (traced && gtm) {
    sprintf(", log-likelihood %.1f", object$trace$log_likelihood[shown])
  } else if (traced && !is.null(object$trace$radius)) {
    paste0(", radius ", format_values(object$trace$radius[shown]))
  }
  labels <- paste0(shown, " of ", total, detail)
  still <- list(
    mode = "immediate", frame = list(duration = 0, redraw = FALSE),
    transition = list(duration = 0)
  )
  ## the labels of the steps are hidden: too many to be read, the current
  ## one is written above the slider
  slider <- list(
    name = "yasomi-training", active = steps - 1L,
    currentvalue = list(
      prefix = if (gtm) "Iteration " else "Assignment ",
      font = list(color = "#444444", size = 13)
    ),
    font = list(color = "rgba(0, 0, 0, 0)"), x = 0, len = 1, y = 0,
    yanchor = "top", pad = list(t = 50),
    steps = lapply(seq_len(steps), function(k) {
      list(
        method = "animate", label = labels[k], value = as.character(k),
        args = list(list(as.character(k)), still)
      )
    })
  )
  buttons <- list(
    type = "buttons", name = "yasomi-play", direction = "left",
    showactive = FALSE, x = 0, y = 0, xanchor = "left", yanchor = "top",
    pad = list(t = 125),
    buttons = list(
      list(
        label = "Play", method = "animate",
        args = list(I(as.character(seq_len(steps))), list(
          mode = "immediate", fromcurrent = FALSE,
          frame = list(duration = duration, redraw = FALSE),
          transition = list(duration = round(0.6 * duration))
        ))
      ),
      list(label = "Pause", method = "animate", args = list(list(NULL), still))
    )
  )
  layout$sliders <- c(layout$sliders, list(slider))
  layout$updatemenus <- c(layout$updatemenus, list(buttons))
  layout$margin <- utils::modifyList(layout$margin %||% list(), list(b = 170))
  figure$x$layout <- layout
  figure
}

#' Steps of the training shown by its animation
#'
#' @param object the fitted map.
#' @param total the number of steps of its history.
#' @returns The steps shown: all the assignments of a self-organising map,
#'   and at most 100 iterations of a GTM, evenly spaced, the first and the
#'   last included (the EM algorithm can take hundreds of them, whose
#'   positions would weigh megabytes in the page).
#' @noRd
animation_steps <- function(object, total) {
  if (!inherits(object, "gtm_fit") || total <= 100L) {
    return(seq_len(total))
  }
  unique(round(seq(1, total, length.out = 100)))
}

#' The frames of the animation, as the page builds them
#'
#' @param frames the data of the frames (see `with_animation()`): `origin`
#'   and `step` of the lattice of the positions, `positions`, the
#'   coordinates of the prototypes of each assignment on the lattice
#'   (lists `x` and `y` of integers), `from` and `to`, the units joined by
#'   the edges (from 0), and the indices of the traces of the `edges` (or
#'   `NULL`) and of the `prototypes` (from 0).
#' @returns The frames of plotly.js, a list with `name`, `data` and
#'   `traces`, as `inst/js/plotly-animation.js` builds them: a reference of
#'   the tests.
#' @noRd
animation_frames <- function(frames) {
  lapply(seq_along(frames$positions), function(k) {
    coded <- frames$positions[[k]]
    x <- frames$origin[1] + frames$step * as.vector(coded$x)
    y <- frames$origin[2] + frames$step * as.vector(coded$y)
    data <- list(list(x = x, y = y))
    if (!is.null(frames$edges)) {
      from <- frames$from + 1L
      to <- frames$to + 1L
      data <- c(list(list(
        x = as.vector(rbind(x[from], x[to], NA)),
        y = as.vector(rbind(y[from], y[to], NA))
      )), data)
    }
    list(
      name = as.character(k), data = data,
      traces = c(frames$edges, frames$prototypes)
    )
  })
}

#' Script of the animation of the training
#'
#' @returns The JavaScript function that adds the frames to the figure,
#'   attached by [htmlwidgets::onRender()] with the data of the frames (see
#'   `with_animation()`).
#' @noRd
animation_script <- function() {
  read_script("plotly-animation.js")
}
