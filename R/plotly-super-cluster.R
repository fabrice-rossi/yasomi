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
#'
#' The colours of the super-clusters convey their proximity, as the colour
#' coding of [colour_code()]: the super-clusters of the finest partition
#' are placed on a line, in the order of the leaves of the tree that puts
#' the closest super-clusters next to each other (Bar-Joseph et al., 2001),
#' half the line being spread evenly and half by the distances between the
#' centroids of the prototypes of consecutive super-clusters. Each
#' super-cluster of a partition takes the hue of the mean position of its
#' units on this line, on a scale of hues from red to violet. A super-cluster
#' keeps its colour from one partition to the next until it is split, the
#' two parts taking colours on either side of its own. Super-clusters given
#' by the user, without a tree, have the colours of [autoplot()].
#' With `link` (see the section "Linked views" of [som_plotly()]), the menu
#' of the groups selects the observations of a super-cluster of the
#' partition shown.
#'
#' With `edit_groups = TRUE` (see the section "Groups defined by hand" of
#' [som_plotly()]), the editor of the groups starts from the super-clusters
#' of the partition shown, in their colours, and starts again from those of
#' another partition when the slider moves: the super-clusters can be
#' corrected by hand, then given back to [super_cluster()] as `clusters`.
#'
#' The super-clusters of a generative topographic mapping are drawn by the
#' displays of [som_plotly.gtm_fit()], the posterior means coloured by
#' super-cluster by default (see [autoplot.som_super_cluster()]). They show
#' one partition: `k` is `NULL` or one number, without a slider, and their
#' groups cannot be edited.
#'
#' @param object super-clusters, an object of class `"som_super_cluster"`
#'   (see [super_cluster()]).
#' @param type the display of the map, or `"bars"` or `"profiles"`, the
#'   charts of the observations of the super-clusters of the cut of
#'   `object` (see [autoplot.som_super_cluster()]), with the tooltips of
#'   [som_plotly()][som_plotly.kmeans_fit()] and the options `data` and
#'   `threshold` in `...`.
#' @param k `NULL` (default) or the numbers of super-clusters among which
#'   the slider switches, whole numbers between 1 and the number of units,
#'   which need the tree of the super-clusters. `NULL` gives the cut of
#'   `object`, without a slider, or, for a tree without a cut, 2 to 10
#'   super-clusters (at most the number of units). The slider starts at the
#'   cut of `object` when it is one of them, at the smallest otherwise.
#' @param ... the options of the display, named arguments of
#'   [som_plotly()][som_plotly.som_fit()] except `borders`: those of the
#'   displays, `link`, `edit_groups`, `tooltip` and `glyph_size`.
#' @returns A plotly figure (an htmlwidget, see [plotly::plot_ly()]).
#' @references Bar-Joseph, Z., Gifford, D. K. and Jaakkola, T. S. (2001)
#'   Fast optimal leaf ordering for hierarchical clustering,
#'   *Bioinformatics*, 17(suppl. 1), S22–S29.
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
#' linked <- crosstalk::bscols(
#'   som_plotly(tree, link = shared),
#'   plotly::plot_ly(shared, x = ~Petal.Length, y = ~Petal.Width) |>
#'     plotly::add_markers()
#' )
#' # a page of both views: printing it opens the viewer or the browser
#' if (interactive()) linked
#' @export
som_plotly.som_super_cluster <- function(object,
                                         type = c(
                                           "hits", "u_matrix", "components",
                                           "prototypes", "data",
                                           "smoothed_hits", "p_matrix",
                                           "u_star_matrix", "gradient",
                                           "bars", "profiles"
                                         ),
                                         k = NULL,
                                         ...) {
  call <- rlang::current_env()
  gtm <- inherits(object$map, "gtm_fit")
  type <- if (gtm) {
    gtm_super_cluster_type(if (!missing(type)) type, trees = FALSE)
  } else {
    match.arg(type)
  }
  labels <- vapply(rlang::enquos(...), argument_label, character(1))
  dots <- list(...)
  given <- rlang::names2(dots)
  if (type %in% c("bars", "profiles")) {
    ## the charts of the cut of the super-clusters: no slider
    if (!is.null(k)) {
      warn_unused_arguments(type, "k", call,
        used = c("data", if (type == "bars") "threshold")
      )
    }
    return(chart_plotly(super_cluster_charts(object, type, dots, call), type))
  }
  if (gtm) {
    return(gtm_super_cluster_plotly(object, type, k, dots, labels, call))
  }
  allowed <- c(
    setdiff(display_arguments(), "borders"), "link", "edit_groups", "tooltip",
    "glyph_size"
  )
  check_display_dots(given, allowed, "som_plotly.som_fit", call)
  rlang::check_installed("plotly", reason = "to draw interactive displays.")
  partitions <- super_cluster_partitions(object, k, call)
  defaults <- list(
    fill = NULL, form = NULL, variables = NULL, planes = NULL, data = NULL,
    common_scale = FALSE, order = "data", values = NULL, glyph = "lines",
    global_scale = FALSE, clock = FALSE, smoothing = 3, radius = NULL,
    sigma = NULL, neighbourhood = "gaussian", link = NULL,
    edit_groups = FALSE,
    tooltip = c("observations", "group", "value", "glyph"), glyph_size = 120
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
  with_touch(
    plotly_display(object$map, type, options, c(given, "borders"), call)
  )
}

#' Interactive display of plotly of the super-clusters of a GTM
#'
#' @param object an object of class `"som_super_cluster"`, whose map is a
#'   GTM.
#' @param type the display.
#' @param k `NULL` or a number of super-clusters.
#' @param dots,labels,call see `gtm_super_cluster_options()`.
#' @returns A plotly figure.
#' @noRd
gtm_super_cluster_plotly <- function(object, type, k, dots, labels, call) {
  if (!is.null(k)) {
    if (length(k) > 1L) {
      cli::cli_abort(
        c("The displays of a GTM show one number of super-clusters",
          "x" = "{.arg k} has {length(k)} values.",
          "i" = "The slider is for the super-clusters of a self-organising
            map."
        ),
        class = "yasomi_error_unsupported",
        call = call
      )
    }
    object$cluster <- super_cluster_partitions(object, k, call)$clusters[[1]]
    object$k <- k
  }
  rlang::check_installed("plotly", reason = "to draw interactive displays.")
  display <- gtm_super_cluster_options(
    object, type, dots, labels, "som_plotly", call
  )
  options <- display$options
  options$tooltip <- tooltip_parts(options$tooltip, call = call)
  with_touch(
    gtm_plotly_display(object$map, type, options, display$given, call)
  )
}

#' Partitions of the units shown by the displays of super-clusters
#'
#' @param object an object of class `"som_super_cluster"`.
#' @param k the `k` argument of `som_plotly.som_super_cluster()`.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `k`, the numbers of super-clusters in increasing
#'   order, `clusters`, the super-cluster of each unit for each of them,
#'   `colours`, the colour of each super-cluster of each of them (see
#'   `partition_colours()`; `NULL` without a tree), and `start`, the index
#'   of the partition shown first.
#' @noRd
super_cluster_partitions <- function(object, k, call) {
  size <- object$map$model$grid$size
  if (is.null(k)) {
    if (!is.na(object$k)) {
      clusters <- list(object$cluster)
      colours <- if (!is.null(object$tree)) {
        partition_colours(object, clusters)
      }
      return(list(
        k = object$k, clusters = clusters, colours = colours, start = 1L
      ))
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
  list(
    k = k, clusters = clusters,
    colours = partition_colours(object, clusters),
    start = if (is.na(start)) 1L else start
  )
}

#' Colours of nested partitions of super-clusters
#'
#' The super-clusters of the finest partition are placed on a line, in the
#' optimal order of the leaves of their tree (see `leaf_order()`), half the
#' line being spread evenly and half by the distances between the
#' centroids of consecutive super-clusters. The colour of a super-cluster
#' of any partition is the hue of the mean position of its units, from red
#' (15 degrees) to violet (285 degrees), a scale that does not wrap.
#'
#' @param object an object of class `"som_super_cluster"` with a tree.
#' @param clusters the super-cluster of each unit for each partition, cuts
#'   of the tree into increasing numbers of super-clusters.
#' @returns A list with, for each partition, the colour of each of its
#'   super-clusters.
#' @noRd
partition_colours <- function(object, clusters) {
  finest <- clusters[[length(clusters)]]
  k <- max(finest)
  members <- split(seq_along(finest), finest)
  ## the distances between the centroids of the prototypes of the
  ## super-clusters, from the squared distances between the prototypes
  squared <- as.matrix(prototype_distances(object$map))^2
  within <- vapply(members, function(units) mean(squared[units, units]), 1)
  pairs <- expand.grid(a = seq_len(k), b = seq_len(k))
  between <- matrix(mapply(function(a, b) {
    mean(squared[members[[a]], members[[b]]])
  }, pairs$a, pairs$b), k, k)
  centroids <- sqrt(pmax(between - outer(within, within, "+") / 2, 0))
  order <- if (k > 1L) {
    leaf_order(super_cluster_merges(object$tree, finest), centroids)
  } else {
    1L
  }
  ## the super-cluster of the first unit at the red end
  if (order[1] > order[k]) {
    order <- rev(order)
  }
  even <- seq(0, 1, length.out = k)
  gaps <- centroids[cbind(order[-k], order[-1])]
  spread <- if (sum(gaps) > 0) c(0, cumsum(gaps)) / sum(gaps) else even
  position <- numeric(k)
  position[order] <- (even + spread) / 2
  units <- position[finest]
  lapply(clusters, function(cluster) {
    mean_position <- vapply(split(units, cluster), mean, 1)
    grDevices::hcl(h = 15 + 270 * unname(mean_position), c = 100, l = 65)
  })
}

#' Tree of the super-clusters of a cut
#'
#' @param tree the hierarchical clustering of the units, an object of class
#'   `"hclust"`.
#' @param finest the super-cluster of each unit in its cut into `k > 1`
#'   super-clusters.
#' @returns The last `k - 1` merges of the tree, which join the
#'   super-clusters: a `(k - 1) x 2` matrix as the `merge` component of
#'   [stats::hclust()] objects, whose leaves (negative) are the
#'   super-clusters and whose positive values refer to these merges.
#' @noRd
super_cluster_merges <- function(tree, finest) {
  merge <- tree$merge
  below <- nrow(merge) + 1L - max(finest)
  top <- merge[seq.int(below + 1L, nrow(merge)), , drop = FALSE]
  relabel <- function(element) {
    if (element > below) {
      return(element - below)
    }
    ## a unit of the subtree below the cut gives its super-cluster
    while (element > 0L) {
      element <- merge[element, 1]
    }
    -finest[-element]
  }
  matrix(vapply(top, relabel, 1L), ncol = 2L)
}

#' Optimal order of the leaves of a tree
#'
#' Among the orders of the leaves of a binary tree (each merge can be
#' flipped), the order that minimises the sum of the distances between
#' consecutive leaves, by the dynamic programming of Bar-Joseph, Gifford
#' and Jaakkola (2001): for each merge, the cost of the best order of its
#' leaves between any two of them on its two sides.
#'
#' @param merge the merges of the tree over `n > 1` leaves, an
#'   `(n - 1) x 2` matrix as the `merge` component of [stats::hclust()]
#'   objects.
#' @param distances the `n x n` matrix of the distances between the leaves.
#' @returns The leaves, in order.
#' @noRd
leaf_order <- function(merge, distances) {
  nodes <- vector("list", nrow(merge))
  for (i in seq_len(nrow(merge))) {
    ## the merges come after those of their subtrees
    parts <- lapply(merge[i, ], function(element) {
      if (element < 0L) {
        list(leaves = -element, cost = matrix(0, 1L, 1L))
      } else {
        nodes[[element]]
      }
    })
    left <- parts[[1]]
    right <- parts[[2]]
    n_left <- length(left$leaves)
    n_right <- length(right$leaves)
    between <- distances[left$leaves, right$leaves, drop = FALSE]
    cost <- matrix(Inf, n_left + n_right, n_left + n_right)
    choice <- array(NA_integer_, c(n_left, n_right, 2L))
    for (a in seq_len(n_left)) {
      for (b in seq_len(n_right)) {
        ## from a to c on the left, then from d to b on the right
        total <- outer(left$cost[a, ], right$cost[, b], "+") + between
        best <- which.min(total)
        cost[a, n_left + b] <- total[best]
        cost[n_left + b, a] <- total[best]
        choice[a, b, ] <- c((best - 1L) %% n_left, (best - 1L) %/% n_left) + 1L
      }
    }
    nodes[[i]] <- list(
      leaves = c(left$leaves, right$leaves), cost = cost, choice = choice,
      n_left = n_left
    )
  }
  ## the order of the leaves of an element from its a-th to its b-th leaf
  path <- function(element, a, b) {
    if (element < 0L) {
      return(-element)
    }
    node <- nodes[[element]]
    if (a > node$n_left) {
      return(rev(path(element, b, a)))
    }
    ends <- node$choice[a, b - node$n_left, ]
    c(
      path(merge[element, 1], a, ends[1]),
      path(merge[element, 2], ends[2], b - node$n_left)
    )
  }
  root <- nodes[[nrow(merge)]]
  size <- length(root$leaves)
  best <- which.min(root$cost) - 1L
  path(nrow(merge), best %% size + 1L, best %/% size + 1L)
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
#' @param script whether the script of `partition_script()` shows the
#'   partitions (the editor of the groups does it otherwise).
#' @returns The figure with a slider below the map. Its steps emit only an
#'   event (method "skip"), which the script of `partition_script()` turns
#'   into the display of the partition of the step: its index and the
#'   group of each unit are the arguments of the step, with the groups of
#'   the menu of the groups and their colours.
#' @noRd
with_partition_slider <- function(figure, partitions, menu, script = TRUE) {
  steps <- Map(
    function(cluster, k, index, colours) {
      state <- list(
        partition = index - 1L, labels = I(format_values(cluster)),
        groups = I(group_labels(cluster))
      )
      if (!is.null(colours)) {
        state$colours <- I(colours)
      }
      list(
        method = "skip", label = as.character(k), value = as.character(k),
        args = list(state)
      )
    }, partitions$clusters, partitions$k, seq_along(partitions$k),
    partitions$colours %||% list(NULL)
  )
  slider <- list(
    name = "yasomi-partitions", active = partitions$start - 1L,
    steps = unname(steps), currentvalue = list(prefix = "super-clusters: "),
    x = if (menu) 0.25 else 0, len = if (menu) 0.75 else 1, y = 0,
    yanchor = "top"
  )
  figure$x$layout$sliders <- c(figure$x$layout$sliders, list(slider))
  if (!script) {
    return(figure)
  }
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
