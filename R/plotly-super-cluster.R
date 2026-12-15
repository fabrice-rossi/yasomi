## Interactive displays of super-clusters: the som_plotly() method for the
## super-clusters of super_cluster(), whose slider switches between the
## nested partitions of their tree, built with the displays of R/plotly.R.

#' Interactive displays of super-clusters
#'
#' This method of [som_plotly()] draws the displays of the map of
#' [autoplot.som_super_cluster()] as interactive plotly figures: the
#' borders of the super-clusters are drawn on the map, the cells of the
#' `"hits"` display are coloured by super-cluster (unless `fill` is given),
#' and the tooltip of each unit gives its super-cluster as its group.
#'
#' With several numbers of super-clusters in `k`, a slider below the map
#' switches between the partitions of the tree of the super-clusters (see
#' [super_cluster()]), which are nested: the borders, the colours of the
#' cells and the tooltips follow the number chosen. The partitions are
#' computed beforehand and embedded in the figure, which needs no server.
#' With `link` (see the section "Linked views" of [som_plotly()]), the menu
#' of the groups selects the observations of a super-cluster of the
#' partition shown.
#'
#' @param object super-clusters, an object of class `"som_super_cluster"`
#'   (see [super_cluster()]).
#' @param type the display of the map (see [autoplot.som_super_cluster()]).
#' @param k `NULL` (default) or the numbers of super-clusters among which
#'   the slider switches, whole numbers between 1 and the number of units,
#'   which need the tree of the super-clusters. `NULL` gives the cut of
#'   `object`, without a slider, or, for a tree without a cut, 2 to 10
#'   super-clusters (at most the number of units). The slider starts at the
#'   cut of `object` when it is one of them, at the smallest otherwise.
#' @param ... the options of the display, named arguments of
#'   [som_plotly()][som_plotly.som_fit()] except `borders`: those of the
#'   displays, `link`, `tooltip` and `glyph_size`.
#' @returns A plotly figure (an htmlwidget, see [plotly::plot_ly()]).
#' @seealso [som_plotly()] for the displays of the maps themselves.
#' @family graphical tools
#' @examplesIf requireNamespace("plotly", quietly = TRUE)
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
#' tree <- super_cluster(map)
#' som_plotly(tree)
#' som_plotly(tree, type = "u_matrix", k = 2:6)
#' som_plotly(super_cluster(map, k = 3), type = "components")
#' @examplesIf rlang::is_installed(c("plotly", "crosstalk"))
#'
#' # the menu of the groups selects the flowers of a super-cluster
#' shared <- crosstalk::SharedData$new(iris)
#' crosstalk::bscols(
#'   som_plotly(tree, link = shared),
#'   plotly::plot_ly(shared, x = ~Petal.Length, y = ~Petal.Width) |>
#'     plotly::add_markers()
#' )
#' @export
som_plotly.som_super_cluster <- function(object,
                                         type = c(
                                           "hits", "u_matrix", "components",
                                           "prototypes", "data"
                                         ),
                                         k = NULL,
                                         ...) {
  call <- rlang::current_env()
  type <- match.arg(type)
  labels <- vapply(rlang::enquos(...), argument_label, character(1))
  dots <- list(...)
  given <- rlang::names2(dots)
  allowed <- c(
    setdiff(display_arguments(), "borders"), "link", "tooltip", "glyph_size"
  )
  check_display_dots(given, allowed, "som_plotly.som_fit", call)
  rlang::check_installed("plotly", reason = "to draw interactive displays.")
  partitions <- super_cluster_partitions(object, k, call)
  defaults <- list(
    fill = NULL, form = "mean", variables = NULL, common_scale = FALSE,
    values = NULL, glyph = "lines", global_scale = FALSE, clock = FALSE,
    link = NULL, tooltip = c("observations", "group", "value", "glyph"),
    glyph_size = 120
  )
  options <- utils::modifyList(defaults, dots, keep.null = TRUE)
  options$tooltip <- tooltip_parts(options$tooltip, call = call)
  options$borders <- partitions$clusters[[partitions$start]]
  options$fill_label <- if ("fill" %in% given) labels[["fill"]] else ""
  options$values_label <- if ("values" %in% given) {
    labels[["values"]]
  } else {
    "values"
  }
  ## the cells of the hits are coloured by super-cluster, unless filled
  partitions$fill <- type == "hits" && !("fill" %in% given)
  if (partitions$fill) {
    options$fill_label <- "super-cluster"
  }
  options$partitions <- partitions
  plotly_display(object$map, type, options, c(given, "borders"), call)
}

#' Partitions of the units shown by the displays of super-clusters
#'
#' @param object an object of class `"som_super_cluster"`.
#' @param k the `k` argument of `som_plotly.som_super_cluster()`.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `k`, the numbers of super-clusters in increasing
#'   order, `clusters`, the super-cluster of each unit for each of them, and
#'   `start`, the index of the partition shown first.
#' @noRd
super_cluster_partitions <- function(object, k, call) {
  size <- object$map$model$grid$size
  if (is.null(k)) {
    if (!is.na(object$k)) {
      return(list(k = object$k, clusters = list(object$cluster), start = 1L))
    }
    k <- seq.int(2L, min(10L, size))
  } else {
    if (is.null(object$tree)) {
      cli::cli_abort(
        c("Several numbers of super-clusters need the tree of the
           super-clusters",
          "x" = "The super-clusters were given by the user."
        ),
        call = call
      )
    }
    k <- check_cluster_numbers(k, size, call)
  }
  clusters <- lapply(k, function(n) unname(stats::cutree(object$tree, k = n)))
  start <- match(object$k, k)
  list(k = k, clusters = clusters, start = if (is.na(start)) 1L else start)
}

#' Check numbers of super-clusters
#'
#' @param k the numbers of super-clusters.
#' @param size the number of units of the map.
#' @param call the environment of the call, for the error messages.
#' @returns The distinct numbers, in increasing order, as integers.
#' @noRd
check_cluster_numbers <- function(k, size, call) {
  whole <- is.numeric(k) && length(k) > 0L && !anyNA(k) &&
    all(k >= 1) && all(k == round(k))
  if (!whole) {
    cli::cli_abort(
      "{.arg k} must be whole numbers of super-clusters, at least 1.",
      call = call
    )
  }
  if (any(k > size)) {
    cli::cli_abort(
      c("{.arg k} must not exceed the number of units",
        "x" = "The largest is {.val {max(k)}}, but the map has {.val {size}}
               unit{?s}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  sort(unique(as.integer(k)))
}

#' Traces of the partitions of a map
#'
#' @param traces a list with, for each partition, a list of plotly traces
#'   (`NULL` elements are dropped).
#' @param start the index of the partition shown first.
#' @returns A list of plotly traces, each marked by the index of its
#'   partition, from 0, in `meta$partition`, those of the other partitions
#'   hidden.
#' @noRd
partition_traces <- function(traces, start) {
  marked <- Map(function(partition, index) {
    lapply(compact_list(partition), function(trace) {
      trace$meta <- list(partition = index - 1L)
      if (index != start) {
        trace$visible <- FALSE
      }
      trace
    })
  }, traces, seq_along(traces))
  unlist(marked, recursive = FALSE)
}

#' Labels of the groups of the units, as the menu of the groups lists them
#'
#' @param groups the group of each unit.
#' @returns The labels of the groups present, in their order.
#' @noRd
group_labels <- function(groups) {
  present <- if (is.factor(groups)) {
    levels(droplevels(groups))
  } else {
    sort(unique(groups[!is.na(groups)]))
  }
  format_values(present)
}

#' Slider of the partitions of a map
#'
#' @param figure a plotly figure on the grid, whose traces of the partitions
#'   are marked (see `partition_traces()`).
#' @param partitions the partitions (see `super_cluster_partitions()`).
#' @param menu whether the figure has the menu of the groups, which the
#'   slider leaves on its left.
#' @returns The figure with a slider below the map. Its steps emit only an
#'   event (method "skip"), which the script of `partition_script()` turns
#'   into the display of the partition of the step: its index and the
#'   group of each unit are the arguments of the step, with the groups of
#'   the menu of the groups.
#' @noRd
with_partition_slider <- function(figure, partitions, menu) {
  steps <- Map(function(cluster, k, index) {
    list(
      method = "skip", label = as.character(k), value = as.character(k),
      args = list(list(
        partition = index - 1L, labels = I(format_values(cluster)),
        groups = I(group_labels(cluster))
      ))
    )
  }, partitions$clusters, partitions$k, seq_along(partitions$k))
  slider <- list(
    name = "yasomi-partitions", active = partitions$start - 1L,
    steps = unname(steps), currentvalue = list(prefix = "super-clusters: "),
    x = if (menu) 0.25 else 0, len = if (menu) 0.75 else 1, y = 0,
    yanchor = "top"
  )
  figure$x$layout$sliders <- c(figure$x$layout$sliders, list(slider))
  htmlwidgets::onRender(figure, partition_script())
}

#' Script of the slider of the partitions
#'
#' @returns The JavaScript function, attached by [htmlwidgets::onRender()],
#'   that shows the partition chosen with the slider of the partitions (see
#'   `with_partition_slider()`).
#' @noRd
partition_script <- function() {
  file <- system.file("js", "plotly-partitions.js", package = "yasomi")
  paste(readLines(file, encoding = "UTF-8"), collapse = "\n")
}
