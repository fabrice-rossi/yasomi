## Helpers of the tests of the plotly displays (test-plotly.R,
## test-plotly-explain.R, test-plotly-super-cluster.R and
## test-plotly-editor.R).

## a map of iris with named observations, and some empty units
plotly_map <- function(..., keep_data = TRUE) {
  X <- scale(iris[1:4])
  rownames(X) <- paste0("flower ", seq_len(nrow(X)), "&")
  fit(som_model(som_grid(7, 5, topology = "hexagonal"), ...), X,
    keep_data = keep_data
  )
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

## the traces of a built figure marked as those of a partition, and the
## partition of each
## the traces changed by the highlight of a variable, by their role
highlight_traces <- function(data) {
  marked <- Filter(
    function(trace) !is.null(trace$meta$highlight_role), data$data
  )
  split(marked, vapply(marked, function(trace) trace$meta$highlight_role, ""))
}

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
