## Description of the selected observations in the interactive displays:
## the "selection" display of som_plotly(), a figure of the test values of
## the observations selected in the views of a crosstalk group, computed in
## the page by its script (plotly-selection.js, in inst/js).

#' Figure of the description of the selected observations
#'
#' @param object a fitted map.
#' @param values `NULL` for the training variables of a map of vector data,
#'   in their original units, or the variables described, with one row per
#'   training observation (see [describe_units()]).
#' @param link a [crosstalk::SharedData] object of the training
#'   observations.
#' @param call the environment of the call, for the error messages.
#' @returns A plotly figure with a single trace of horizontal bars, empty
#'   until observations are selected, whose `meta$selection` holds what the
#'   script of `selection_script()` needs: the crosstalk group, the keys and
#'   the weights of the observations and the variables (see
#'   `selection_columns()`). The figure is high enough for a bar per
#'   numerical variable and per level.
#' @noRd
selection_plotly <- function(object, values, link, call) {
  if (is.null(link)) {
    cli::cli_abort(
      c("The {.val selection} display needs {.arg link}",
        "i" = "Give the training observations as a {.cls SharedData} object
               of crosstalk, shared with the views where they are selected."
      ),
      call = call
    )
  }
  link <- linked_observations(object, link, call)
  data <- description_data(object, values, call, arg = "values")
  weights <- object$weights %||% rep(1, length(object$unit))
  trace <- list(
    type = "bar", orientation = "h", x = I(numeric()), y = I(character()),
    hoverinfo = "text", hovertext = I(character()),
    marker = list(color = I(character())), showlegend = FALSE,
    meta = list(selection = list(
      group = link$group, keys = I(link$key), weights = I(unname(weights)),
      columns = selection_columns(data)
    ))
  )
  ## the usual threshold of the test values
  threshold <- lapply(c(-2, 2), function(x) {
    list(
      type = "line", xref = "x", yref = "paper", x0 = x, x1 = x, y0 = 0,
      y1 = 1, line = list(color = "#999999", width = 1, dash = "dash")
    )
  })
  ## the title gives the number of observations selected; the script
  ## writes every label, which plotly would otherwise thin out
  layout <- list(
    title = list(
      text = "Select observations in a linked view", x = 0.01,
      xref = "container", xanchor = "left", y = 1, yref = "container",
      yanchor = "top", pad = list(t = 32), font = list(size = 13)
    ),
    xaxis = list(
      title = list(text = "test value"), zeroline = TRUE,
      zerolinecolor = "#666666"
    ),
    yaxis = list(
      type = "category", autorange = "reversed", automargin = TRUE,
      tickmode = "array", tickfont = list(size = 11)
    ),
    shapes = threshold, margin = list(t = 60), hoverlabel = tooltip_style()
  )
  figure <- plotly_figure(list(trace), layout)
  bars <- sum(vapply(data, function(values) {
    if (is.numeric(values)) 1L else nlevels(as.factor(values))
  }, 1L))
  figure$height <- max(400L, 18L * bars + 120L)
  ## the script follows the selection of the group of crosstalk
  figure$dependencies <- c(figure$dependencies, crosstalk::crosstalkLibs())
  htmlwidgets::onRender(figure, selection_script())
}

#' Variables described by the figure of the selected observations
#'
#' @param data a data frame of the variables, one row per training
#'   observation.
#' @returns A list with one element per variable: a list with components
#'   `variable` (its name) and either `values` (a numerical variable) or
#'   `levels` and `codes` (a categorical variable, turned into a factor:
#'   its levels and the index of the level of each observation, from 1),
#'   missing values being `NA` (`null` in the page).
#' @noRd
selection_columns <- function(data) {
  lapply(names(data), function(name) {
    values <- data[[name]]
    if (is.numeric(values)) {
      return(list(variable = name, values = I(unname(as.vector(values)))))
    }
    values <- as.factor(values)
    list(
      variable = name, levels = I(levels(values)),
      codes = I(as.integer(values))
    )
  })
}

#' Script of the figure of the selected observations
#'
#' @returns The JavaScript function, attached by [htmlwidgets::onRender()],
#'   that draws the test values of the observations selected in the group
#'   of crosstalk of the figure.
#' @noRd
selection_script <- function() {
  file <- system.file("js", "plotly-selection.js", package = "yasomi")
  paste(readLines(file, encoding = "UTF-8"), collapse = "\n")
}
