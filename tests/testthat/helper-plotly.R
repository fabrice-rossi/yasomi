## Helpers of the tests of the plotly displays (test-plotly.R,
## test-plotly-explain.R, test-plotly-super-cluster.R,
## test-plotly-editor.R, test-plotly-selection.R, test-girafe.R and
## test-density.R).

## a map of iris with named observations, and some empty units
plotly_map <- function(..., keep_data = TRUE) {
  X <- scale(iris[1:4])
  rownames(X) <- paste0("flower ", seq_len(nrow(X)), "&")
  fit(som_model(som_grid(7, 5, topology = "hexagonal"), ...), X,
    keep_data = keep_data
  )
}

## the colours of the viridis scale, written from its definition
viridis_ref <- function(values, limits = range(values)) {
  palette <- substr(viridisLite::viridis(256), 1, 7)
  palette[1 + round(255 * (values - limits[1]) / diff(limits))]
}

## the built figure, without warning, and without the marks of plotly R
plotly_built <- function(figure) {
  expect_s3_class(figure, "plotly")
  expect_no_warning(built <- plotly::plotly_build(figure))
  plain <- function(x) {
    if (is.list(x)) {
      x[] <- lapply(x, plain)
    }
    attr(x, "apiSrc") <- NULL
    if (inherits(x, "AsIs")) {
      class(x) <- setdiff(class(x), "AsIs")
    }
    x
  }
  plain(built$x)
}

## the scripts attached to a figure, in order, without that of the touch
## screens, which every figure of som_plotly() has last (#147)
figure_scripts <- function(figure) {
  hooks <- vapply(figure$jsHooks$render, `[[`, "", "code")
  expect_identical(hooks[length(hooks)], touch_script())
  hooks[-length(hooks)]
}

## the traces changed by the highlight of a variable, by their role
highlight_traces <- function(data) {
  marked <- Filter(
    function(trace) !is.null(trace$meta$highlight_role), data$data
  )
  split(marked, vapply(marked, function(trace) trace$meta$highlight_role, ""))
}

## the selection of a linked figure: the script that removes the box of a
## selection, the button that clears it, and red dots that copy neither the
## points selected by plotly nor the keys
expect_linked_selection <- function(figure, linked = TRUE) {
  hooks <- vapply(figure$jsHooks$render, `[[`, "", "code")
  ## the buttons added to those of plotly R
  buttons <- Filter(is.list, figure$x$config$modeBarButtonsToAdd)
  expect_true(all(
    c("hoverclosest", "hovercompare") %in% figure$x$config$modeBarButtonsToAdd
  ))
  if (!linked) {
    expect_false(link_script() %in% hooks)
    expect_length(buttons, 0L)
    return(invisible())
  }
  expect_true(link_script() %in% hooks)
  expect_length(buttons, 1L)
  expect_identical(buttons[[1]]$name, "Clear the selection")
  expect_s3_class(buttons[[1]]$icon, "JS_EVAL")
  expect_s3_class(buttons[[1]]$click, "JS_EVAL")
  expect_match(buttons[[1]]$click, "gd.yasomiLink.clear()", fixed = TRUE)
  ## nulls, which the red dots copy
  selected <- plotly::plotly_build(figure)$x$highlight$selected
  expect_true(all(c("selectedpoints", "key") %in% names(selected)))
  expect_null(selected$selectedpoints)
  expect_null(selected$key)
}

## the traces of a built figure marked as those of a partition, and the
## partition of each
marked_traces <- function(data) {
  marked <- Filter(function(trace) !is.null(trace$meta$partition), data$data)
  list(
    traces = marked,
    partition = vapply(marked, function(trace) trace$meta$partition, 1)
  )
}

## the group written in each tooltip of a trace, NA without one
tooltip_groups <- function(trace) {
  group <- regmatches(
    trace$hovertext, regexec(", group ([^<]*)", trace$hovertext)
  )
  vapply(group, function(match) {
    if (length(match) == 2L) match[2] else NA_character_
  }, "")
}

## the options of the tooltips of som_plotly()
tip_options <- function(tooltip = c("observations", "group", "value", "glyph"),
                        global_scale = FALSE, clock = FALSE) {
  list(
    tooltip = tooltip, glyph = "stars", glyph_size = 120,
    global_scale = global_scale, clock = clock
  )
}

## a map of iris fitted with the species, on a small grid, named flowers
factor_map <- function() {
  flowers <- datasets::iris
  rownames(flowers) <- paste0("flower ", seq_len(nrow(flowers)))
  withr::with_seed(1, fit(
    som_model(
      som_grid(5, 4, topology = "hexagonal"),
      scaling = "unit_variance"
    ),
    flowers,
    formula = ~ Petal.Length + Petal.Width + Species
  ))
}

## the colours of three levels in ggplot2
three_hues <- function() c("#F8766D", "#00BA38", "#619CFF")

## the proportions of the species in the prototypes, clipped to [0, 1]
species_proportions <- function(map) {
  columns <- paste0("Species_", levels(datasets::iris$Species))
  proportions <- as.matrix(tidy(map)[columns])
  pmin(pmax(proportions, 0), 1)
}

## the text of the proportions of the species in a unit, in percent
species_text <- function(proportions, unit) {
  percent <- round(100 * proportions[unit, ])
  shown <- percent > 0
  paste0(
    "<b>Species:</b> ",
    paste(levels(datasets::iris$Species)[shown], paste0(percent[shown], "%"),
      collapse = ", "
    )
  )
}
