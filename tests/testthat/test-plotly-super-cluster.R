## the traces of a built figure marked as those of a partition, and the
## partition of each
marked_traces <- function(data) {
  marked <- Filter(function(trace) !is.null(trace$meta$partition), data$data)
  list(
    traces = marked,
    partition = vapply(marked, function(trace) trace$meta$partition, 1)
  )
}

## a trace without the marks of its partition
unmarked <- function(trace) {
  trace$meta <- NULL
  trace$visible <- NULL
  trace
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

test_that("som_plotly() draws the super-clusters of a cut tree", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  clusters <- super_cluster(map, k = 3)
  figure <- som_plotly(clusters)
  data <- plotly_built(figure)
  ## no slider and no script of a slider with a single partition
  expect_null(data$layout$sliders)
  hooks <- vapply(figure$jsHooks$render, `[[`, "", "code")
  expect_false(partition_script() %in% hooks)
  marked <- marked_traces(data)
  expect_true(all(marked$partition == 0))
  expect_true(all(vapply(marked$traces, function(trace) {
    is.null(trace$visible) || isTRUE(trace$visible)
  }, TRUE)))
  ## the cells coloured by super-cluster, then the borders
  cells <- fortify.som_fit(map, type = "hits")
  colours <- partition_colours(clusters, list(clusters$cluster))[[1]]
  levels <- level_traces(cells, factor(clusters$cluster)[cells$unit], colours)
  borders <- borders_trace(grid, clusters$cluster)
  expect_identical(
    lapply(marked$traces, unmarked),
    plotly_built(plotly_figure(c(levels, list(borders)), list()))$data
  )
  expect_identical(data$layout$legend$title$text, "super-cluster")
  ## the tooltips give the super-cluster as the group, not as a value
  hover <- Filter(function(trace) !is.null(trace$hovertext), data$data)
  expect_length(hover, 1L)
  expect_identical(
    unname(tooltip_groups(hover[[1]])), as.character(clusters$cluster)
  )
  expect_false(any(grepl("super-cluster:", hover[[1]]$hovertext)))
  ## a fill given by the user is kept, with its value in the tooltips
  data <- plotly_built(som_plotly(clusters, fill = seq_len(35)))
  marked <- marked_traces(data)
  expect_length(marked$traces, 1L)
  expect_identical(
    unmarked(marked$traces[[1]]),
    plotly_built(plotly_figure(list(borders), list()))$data[[1]]
  )
  hover <- Filter(function(trace) !is.null(trace$hovertext), data$data)
  expect_true(all(grepl("seq_len(35): ", hover[[1]]$hovertext, fixed = TRUE)))
  ## the borders of the other displays
  for (type in c("u_matrix", "components", "prototypes", "data")) {
    data <- plotly_built(som_plotly(clusters, type = type))
    marked <- marked_traces(data)
    expect_length(marked$traces, 1L)
    expect_identical(
      unmarked(marked$traces[[1]])$x,
      plotly_built(plotly_figure(list(borders), list()))$data[[1]]$x
    )
  }
  ## super-clusters given by the user, with the colours of autoplot()
  given <- super_cluster(map, clusters = rep(c("b", "a"), length.out = 35))
  data <- plotly_built(som_plotly(given, type = "u_matrix"))
  expect_length(marked_traces(data)$traces, 1L)
  data <- plotly_built(som_plotly(given))
  fills <- vapply(marked_traces(data)$traces, function(trace) {
    trace$fillcolor %||% NA_character_
  }, "")
  expect_identical(fills[!is.na(fills)], hue_colours(2))
})

test_that("the slider of som_plotly() switches the partitions of the tree", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  grid <- map$model$grid
  tree <- super_cluster(map)
  figure <- som_plotly(tree)
  data <- plotly_built(figure)
  slider <- data$layout$sliders[[1]]
  expect_identical(slider$name, "yasomi-partitions")
  expect_identical(slider$active, 0L)
  expect_identical(c(slider$x, slider$len), c(0, 1))
  ## from 2 to 10 super-clusters by default
  steps <- slider$steps
  expect_identical(vapply(steps, `[[`, "", "label"), as.character(2:10))
  expect_true(all(vapply(steps, `[[`, "", "method") == "skip"))
  cells <- fortify.som_fit(map, type = "hits")
  marked <- marked_traces(data)
  clusters <- lapply(2:10, function(k) unname(stats::cutree(tree$tree, k = k)))
  colours <- partition_colours(tree, clusters)
  for (j in seq_along(steps)) {
    k <- j + 1L
    cluster <- clusters[[j]]
    args <- steps[[j]]$args[[1]]
    expect_identical(args$partition, j - 1L)
    expect_identical(args$labels, as.character(cluster))
    expect_identical(args$groups, as.character(seq_len(k)))
    ## the cells coloured by super-cluster and the borders of the partition,
    ## hidden except those of the first
    traces <- marked$traces[marked$partition == j - 1L]
    levels <- level_traces(cells, factor(cluster)[cells$unit], colours[[j]])
    expected <- c(levels, list(borders_trace(grid, cluster)))
    expect_identical(
      lapply(traces, unmarked),
      plotly_built(plotly_figure(expected, list()))$data
    )
    visible <- vapply(traces, function(trace) isTRUE(trace$visible), TRUE)
    hidden <- vapply(traces, function(trace) isFALSE(trace$visible), TRUE)
    expect_true(if (j == 1L) !any(hidden) else all(hidden))
    expect_false(any(visible))
  }
  ## the tooltips of the first partition, the script of the slider
  hover <- Filter(function(trace) !is.null(trace$hovertext), data$data)
  expect_identical(
    unname(tooltip_groups(hover[[1]])),
    as.character(stats::cutree(tree$tree, k = 2))
  )
  ## the script of the groups writes the groups of the tooltips
  hooks <- vapply(figure$jsHooks$render, `[[`, "", "code")
  expect_lt(match(group_script(), hooks), match(partition_script(), hooks))
  ## numbers given, in any order: the slider starts at the cut of the tree
  cut <- super_cluster(map, k = 3)
  data <- plotly_built(som_plotly(cut, type = "u_matrix", k = c(5, 2, 3, 3)))
  slider <- data$layout$sliders[[1]]
  expect_identical(
    vapply(slider$steps, `[[`, "", "label"), c("2", "3", "5")
  )
  expect_identical(slider$active, 1L)
  marked <- marked_traces(data)
  expect_identical(marked$partition, c(0, 1, 2))
  expect_identical(
    vapply(marked$traces, function(trace) !isFALSE(trace$visible), TRUE),
    c(FALSE, TRUE, FALSE)
  )
  data <- plotly_built(som_plotly(cut, type = "u_matrix", k = 4:6))
  expect_identical(data$layout$sliders[[1]]$active, 0L)
  ## the menu of the component planes still restyles the tooltips, the
  ## first trace
  data <- plotly_built(som_plotly(tree, type = "components", k = 2:4))
  expect_false(is.null(data$data[[1]]$hovertext))
  button <- data$layout$updatemenus[[1]]$buttons[[1]]
  expect_identical(button$args[[3]], list(0L))
  ## a single partition of the tree, and at most one per unit by default
  data <- plotly_built(som_plotly(tree, k = 4))
  expect_null(data$layout$sliders)
  small <- fit(som_model(som_grid(3, 2)), scale(iris[1:4]))
  data <- plotly_built(som_plotly(super_cluster(small), type = "u_matrix"))
  expect_identical(
    vapply(data$layout$sliders[[1]]$steps, `[[`, "", "label"),
    as.character(2:6)
  )
  ## the constrained super-clusters
  contiguous <- super_cluster(map, contiguous = TRUE)
  data <- plotly_built(som_plotly(contiguous, k = 2:4))
  expect_identical(
    data$layout$sliders[[1]]$steps[[3]]$args[[1]]$labels,
    as.character(stats::cutree(contiguous$tree, k = 4))
  )
})

test_that("the slider of som_plotly() changes the groups of a linked map", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("crosstalk")
  map <- plotly_map()
  tree <- super_cluster(map, k = 3)
  flowers <- crosstalk::SharedData$new(iris, group = "flowers")
  figure <- som_plotly(tree, k = 2:5, link = flowers)
  data <- plotly_built(figure)
  linked <- data$data[[length(data$data)]]
  expect_identical(
    linked$meta$groups, as.character(tree$cluster)[map$unit]
  )
  expect_identical(linked$meta$units, unname(map$unit))
  menu <- data$layout$updatemenus[[1]]
  expect_identical(menu$name, "yasomi-groups")
  expect_identical(
    vapply(menu$buttons, `[[`, "", "label"),
    c("no group", paste("group", 1:3))
  )
  ## the slider leaves the menu on its left
  slider <- data$layout$sliders[[1]]
  expect_identical(c(slider$x, slider$len), c(0.25, 0.75))
  hooks <- vapply(figure$jsHooks$render, `[[`, "", "code")
  expect_true(all(c(group_script(), partition_script()) %in% hooks))
  ## a single partition has no units of the observations
  data <- plotly_built(som_plotly(tree, link = flowers))
  linked <- data$data[[length(data$data)]]
  expect_null(linked$meta$units)
})

test_that("som_plotly() checks the options of the super-clusters", {
  skip_if_not_installed("plotly")
  map <- plotly_map()
  tree <- super_cluster(map)
  given <- super_cluster(map, clusters = rep(1:2, length.out = 35))
  expect_snapshot(error = TRUE, {
    som_plotly(tree, k = 36)
    som_plotly(tree, k = c(2, 2.5))
    som_plotly(tree, k = 0)
    som_plotly(tree, k = c(2, NA))
    som_plotly(tree, k = "2")
    som_plotly(tree, k = integer())
    som_plotly(given, k = 2:3)
    som_plotly(tree, borders = 1)
    som_plotly(tree, "hits", 2:3, colour = 1, 4)
  })
  expect_error(
    som_plotly(tree, k = 36),
    class = "yasomi_error_dimension"
  )
  expect_error(som_plotly(tree, type = "dendrogram"))
  ## the options of the displays are checked as for a map
  expect_warning(
    som_plotly(tree, type = "u_matrix", values = iris$Species),
    class = "yasomi_warning_unused_argument"
  )
  expect_error(som_plotly(tree, tooltip = "names"))
})

## every order of the leaves of a tree, by brute force
tree_orders <- function(merge, element = nrow(merge)) {
  if (element < 0) {
    return(list(-element))
  }
  left <- tree_orders(merge, merge[element, 1])
  right <- tree_orders(merge, merge[element, 2])
  orders <- list()
  for (a in left) {
    for (b in right) {
      orders <- c(orders, list(c(a, b), c(b, a)))
    }
  }
  orders
}

## the sum of the distances between consecutive leaves
path_length <- function(order, distances) {
  sum(distances[cbind(order[-length(order)], order[-1])])
}

test_that("leaf_order() finds the optimal order of the leaves of a tree", {
  withr::local_seed(3)
  for (trial in 1:30) {
    n <- 2L + trial %% 7L
    X <- matrix(stats::rnorm(2L * n), n)
    distances <- as.matrix(stats::dist(X))
    method <- c("ward.D2", "average", "single", "complete")[trial %% 4L + 1L]
    tree <- stats::hclust(stats::dist(X), method = method)
    found <- leaf_order(tree$merge, distances)
    expect_setequal(found, seq_len(n))
    expect_true(list(found) %in% tree_orders(tree$merge))
    best <- min(vapply(tree_orders(tree$merge), path_length, 1,
      distances = distances
    ))
    expect_equal(path_length(found, distances), best)
  }
})

test_that("super_cluster_merges() gives the tree of the super-clusters", {
  map <- plotly_map()
  for (contiguous in c(FALSE, TRUE)) {
    tree <- super_cluster(map, contiguous = contiguous)$tree
    finest <- stats::cutree(tree, k = 7)
    top <- super_cluster_merges(tree, finest)
    expect_identical(dim(top), c(6L, 2L))
    ## its cuts give those of the tree of the units
    top_tree <- structure(
      list(merge = top, height = seq_len(6), order = seq_len(7)),
      class = "hclust"
    )
    for (k in 1:7) {
      coarse <- stats::cutree(top_tree, k = k)[finest]
      expect_identical(
        match(coarse, unique(coarse)),
        unname(stats::cutree(tree, k = k))
      )
    }
  }
})

test_that("the colours of the super-clusters convey their proximity", {
  map <- plotly_map()
  tree <- super_cluster(map)
  clusters <- lapply(2:6, function(k) unname(stats::cutree(tree$tree, k = k)))
  colours <- partition_colours(tree, clusters)
  ## a naive version: the centroids of the prototypes, the best order of
  ## the six super-clusters among the permutations whose coarser
  ## super-clusters are contiguous
  finest <- clusters[[5]]
  centroids <- rowsum(map$prototypes, finest) / as.vector(table(finest))
  distances <- as.matrix(stats::dist(centroids))
  permutations <- function(x) {
    if (length(x) <= 1L) {
      return(list(x))
    }
    unlist(lapply(seq_along(x), function(i) {
      lapply(permutations(x[-i]), function(rest) c(x[i], rest))
    }), recursive = FALSE)
  }
  contiguous <- function(order) {
    all(vapply(clusters, function(cluster) {
      ## the coarser super-cluster of each super-cluster, in order
      coarse <- cluster[match(order, finest)]
      length(rle(coarse)$values) == length(unique(coarse))
    }, TRUE))
  }
  candidates <- Filter(contiguous, permutations(1:6))
  lengths <- vapply(candidates, path_length, 1, distances = distances)
  order <- candidates[[which.min(lengths)]]
  if (order[1] > order[6]) {
    order <- rev(order)
  }
  gaps <- distances[cbind(order[-6], order[-1])]
  position <- numeric(6)
  position[order] <- (seq(0, 1, length.out = 6) + c(0, cumsum(gaps)) /
    sum(gaps)) / 2
  for (j in seq_along(clusters)) {
    mean_position <- tapply(position[finest], clusters[[j]], mean)
    expect_identical(
      colours[[j]],
      grDevices::hcl(h = 15 + 270 * as.vector(mean_position), c = 100, l = 65)
    )
  }
  ## a super-cluster that is not split keeps its colour
  for (j in 1:4) {
    for (cluster in seq_len(j + 2L)) {
      units <- clusters[[j + 1L]] == cluster
      parent <- unique(clusters[[j]][units])
      if (sum(clusters[[j]] == parent) == sum(units)) {
        expect_identical(colours[[j + 1L]][cluster], colours[[j]][parent])
      }
    }
  }
  ## a single super-cluster, and a relational map
  expect_length(partition_colours(tree, list(rep(1L, 35)))[[1]], 1L)
  D <- stats::dist(scale(iris[1:4]))
  relational <- fit(som_model(som_grid(5, 4)), D)
  colours <- partition_colours(
    super_cluster(relational),
    lapply(2:4, function(k) {
      unname(stats::cutree(super_cluster(relational)$tree, k = k))
    })
  )
  expect_length(colours[[3]], 4L)
})
