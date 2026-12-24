## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

## the data of the frames of an animated figure, and the frames that the
## page builds from them
animation_hook <- function(figure) {
  hooks <- Filter(
    function(hook) identical(hook$code, animation_script()),
    figure$jsHooks$render
  )
  expect_length(hooks, 1)
  hooks[[1]]$data
}

test_that("som_plotly() animates the training on the projection (#92)", {
  skip_if_not_installed("plotly")
  ## the data of plotly_map(), whose arguments go to som_model()
  map <- plotly_map()
  map <- fit(
    som_model(som_grid(7, 5, topology = "hexagonal")), map$data,
    keep_data = TRUE, keep_history = TRUE
  )
  steps <- dim(map$history)[3]
  display <- projection_display(map, rlang::current_env())
  figure <- som_plotly(map, type = "projection", animate = TRUE)
  built <- plotly_built(figure)
  expect_identical(
    figure_scripts(figure), c(animation_script(), tooltip_script())
  )
  ## a frame per assignment, of the edges and the prototypes, the last one
  ## the map fitted, built in the page from integers
  data <- animation_hook(figure)
  expect_true(all(vapply(data$positions, function(coded) {
    is.integer(coded$x) && is.integer(coded$y)
  }, logical(1))))
  expect_identical(as.vector(data$from), display$edges$from - 1L)
  frames <- animation_frames(data)
  expect_length(frames, steps)
  expect_identical(
    vapply(frames, `[[`, "", "name"), as.character(seq_len(steps))
  )
  traces <- figure$x$data
  edges <- which(vapply(traces, function(trace) {
    identical(trace$mode, "lines")
  }, logical(1)))
  prototypes <- which(vapply(traces, function(trace) {
    identical(trace$marker$size, 6)
  }, logical(1)))
  expect_identical(c(edges, prototypes), 2:3)
  ## on a lattice of a ten-thousandth of the extent of the plot
  range <- figure$x$layout$xaxis$range
  extent <- max(diff(range), diff(figure$x$layout$yaxis$range))
  expect_equal(data$step, extent / 1e4)
  for (k in c(1L, steps)) {
    frame <- frames[[k]]
    expect_identical(frame$traces, c(1L, 2L))
    projected <- display$project(map$history[, , k])
    expect_lte(max(abs(frame$data[[2]]$x - projected[, 1])), data$step / 2)
    expect_lte(max(abs(frame$data[[2]]$y - projected[, 2])), data$step / 2)
    positions <- cbind(frame$data[[2]]$x, frame$data[[2]]$y)
    lines <- segments_trace(grid_edges(map, positions = positions), "")
    expect_identical(frame$data[[1]]$x, lines$x)
    expect_identical(frame$data[[1]]$y, lines$y)
  }
  expect_equal(frames[[steps]]$data[[2]]$x, traces[[3]]$x, tolerance = 1e-3)
  expect_equal(frames[[steps]]$data[[1]]$y, traces[[2]]$y, tolerance = 1e-3)
  ## the axes cover every frame and the observations
  everything <- c(
    unlist(lapply(frames, function(frame) frame$data[[2]]$x)), traces[[1]]$x
  )
  expect_true(range[1] < min(everything) && range[2] > max(everything))
  ## the slider of the assignments at the map fitted, with their radii
  slider <- figure$x$layout$sliders[[1]]
  expect_identical(slider$name, "yasomi-training")
  expect_identical(slider$active, steps - 1L)
  expect_length(slider$steps, steps)
  expect_identical(
    slider$steps[[1]]$label,
    paste0("1 of ", steps, ", radius ", format_values(map$trace$radius[1]))
  )
  expect_identical(slider$steps[[1]]$method, "animate")
  expect_identical(slider$steps[[2]]$args[[1]], list("2"))
  ## play from the start, pause
  buttons <- figure$x$layout$updatemenus[[1]]$buttons
  expect_identical(
    vapply(buttons, `[[`, "", "label"), c("Play", "Pause")
  )
  expect_identical(
    as.vector(buttons[[1]]$args[[1]]), as.character(seq_len(steps))
  )
  expect_false(buttons[[1]]$args[[2]]$fromcurrent)
  ## 100 milliseconds per assignment by default (#179), or as given
  expect_identical(buttons[[1]]$args[[2]]$frame$duration, 100)
  expect_identical(buttons[[1]]$args[[2]]$transition$duration, 60)
  slow <- som_plotly(map,
    type = "projection", animate = TRUE, frame_duration = 400
  )
  play <- slow$x$layout$updatemenus[[1]]$buttons[[1]]$args[[2]]
  expect_identical(play$frame$duration, 400)
  expect_identical(play$transition$duration, 240)
  ## the ranges of the axes stay those given (#179)
  expect_identical(slow$x$layout$xaxis$constrain, "domain")
  expect_identical(slow$x$layout$yaxis$constrain, "domain")
  ## without the data, no trace of the observations; without a trace of
  ## the radii of the assignments, no radius
  map$data <- NULL
  map$trace <- map$trace[-1, ]
  figure <- som_plotly(map, type = "projection", animate = TRUE)
  expect_identical(
    animation_frames(animation_hook(figure))[[1]]$traces, c(0L, 1L)
  )
  expect_identical(
    figure$x$layout$sliders[[1]]$steps[[1]]$label, paste0("1 of ", steps)
  )
  ## a map of one unit has no edges
  single <- fit(
    som_model(som_grid(1, 1)), scale(iris[1:4]),
    keep_history = TRUE
  )
  figure <- som_plotly(single, type = "projection", animate = TRUE)
  data <- animation_hook(figure)
  expect_null(data$edges)
  expect_null(data$from)
  frame <- animation_frames(data)[[1]]
  expect_identical(frame$traces, 1L)
  expect_length(frame$data, 1)
  ## a map of two variables keeps their coordinates
  two <- fit(
    som_model(som_grid(4, 3)), scale(iris[1:2]),
    keep_history = TRUE
  )
  figure <- som_plotly(two, type = "projection", animate = TRUE)
  expect_equal(
    animation_frames(animation_hook(figure))[[1]]$data[[2]]$x,
    unname(two$history[, 1, 1]),
    tolerance = 1e-3
  )
})

test_that("the animation needs the history of the training (#92)", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  expect_snapshot(error = TRUE, {
    som_plotly(map, type = "projection", animate = TRUE)
    som_plotly(map, type = "projection", animate = NA)
    som_plotly(map, type = "projection", frame_duration = 0)
  })
  expect_error(
    som_plotly(map, type = "projection", animate = TRUE),
    class = "yasomi_error_missing_data"
  )
  ## only the projection is animated
  expect_warning(
    figure <- som_plotly(map, animate = TRUE),
    class = "yasomi_warning_unused_argument"
  )
  expect_warning(
    som_plotly(map, frame_duration = 50),
    class = "yasomi_warning_unused_argument"
  )
  expect_identical(figure_scripts(figure), tooltip_script())
  expect_identical(
    figure_scripts(som_plotly(map, type = "projection")), tooltip_script()
  )
})

test_that("som_plotly() replays the training of a GTM (#230)", {
  skip_if_not_installed("plotly")
  data <- gtm_data()
  model <- gtm_model(som_grid(5, 4, topology = "hexagonal"), max_iter = 12)
  map <- suppressWarnings(fit(model, data, keep_history = TRUE))
  steps <- dim(map$history)[3]
  expect_identical(steps, nrow(map$trace))
  display <- projection_display(map, rlang::current_env())
  figure <- som_plotly(map, type = "projection", animate = TRUE)
  expect_no_warning(plotly_built(figure))
  ## a frame per iteration of the EM algorithm, with its log-likelihood
  data_frames <- animation_hook(figure)
  frames <- animation_frames(data_frames)
  expect_length(frames, steps)
  slider <- figure$x$layout$sliders[[1]]
  expect_identical(slider$currentvalue$prefix, "Iteration ")
  expect_identical(slider$active, steps - 1L)
  expect_identical(
    vapply(slider$steps, `[[`, "", "label"),
    sprintf(
      "%d of %d, log-likelihood %.1f", seq_len(steps), steps,
      map$trace$log_likelihood
    )
  )
  for (k in c(1L, steps)) {
    projected <- display$project(map$history[, , k])
    expect_lte(
      max(abs(frames[[k]]$data[[2]]$x - projected[, 1])),
      data_frames$step / 2
    )
  }
  ## a long training shows 100 of its iterations, the first and the last
  ## among them
  expect_identical(animation_steps(map, 100L), 1:100)
  shown <- animation_steps(map, 437L)
  expect_length(shown, 100)
  expect_identical(range(shown), c(1, 437))
  expect_false(is.unsorted(shown, strictly = TRUE))
  expect_identical(
    animation_steps(structure(list(), class = "som_fit"), 437L), 1:437
  )
  long <- map
  long$history <- map$history[, , rep(seq_len(steps), length.out = 250)]
  long$trace <- map$trace[rep(seq_len(steps), length.out = 250), ]
  figure <- som_plotly(long, type = "projection", animate = TRUE)
  slider <- figure$x$layout$sliders[[1]]
  expect_length(slider$steps, 100)
  expect_match(slider$steps[[100]]$label, "^250 of 250, log-likelihood")
  expect_identical(slider$steps[[100]]$value, "100")
  expect_length(animation_frames(animation_hook(figure)), 100)
  ## without the history, an error; another display does not animate
  plain <- suppressWarnings(fit(model, data))
  expect_error(
    som_plotly(plain, type = "projection", animate = TRUE),
    class = "yasomi_error_missing_data"
  )
  expect_warning(
    som_plotly(map, type = "mass", animate = TRUE),
    class = "yasomi_warning_unused_argument"
  )
})
