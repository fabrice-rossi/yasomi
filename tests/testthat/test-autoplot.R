## The ggplot2 displays: their data (fortify(), no images), their argument
## checks, and vdiffr snapshots of the plots.

## Skipped on CRAN, to keep its check short: CI and devtools::test() run
## these tests, and the examples and the vignettes draw the displays there.
skip_on_cran()

## areas of the polygons of a data frame, one per group
polygon_areas <- function(data, group) {
  vapply(split(data, data[[group]]), function(polygon) {
    x <- polygon$x
    y <- polygon$y
    abs(sum(x * c(y[-1], y[1]) - c(x[-1], x[1]) * y)) / 2
  }, numeric(1))
}

test_that("the legends name the columns of data frames", {
  label <- function(x) argument_label(rlang::enquo(x))
  data <- list(a = 1)
  i <- 1
  expect_identical(label(data$a), "a")
  expect_identical(label(data$"a"), "a")
  expect_identical(label(data[["a"]]), "a")
  expect_identical(label(data[[i]]), "data[[i]]")
  expect_identical(label(factor(data$a)), "factor(data$a)")
  expect_identical(label(i), "i")
})

test_that("fortify() gives the cells of a grid", {
  skip_if_not_installed("ggplot2")
  grid <- reference_grids()$hex
  expect_equal(ggplot2::fortify(grid), grid_cells(grid))
  values <- seq_len(grid$size)
  cells <- ggplot2::fortify(grid, fill = values)
  expect_equal(cells$fill, values[cells$unit])
  cells <- ggplot2::fortify(grid, fill = rep(c("a", "b"), 6))
  expect_s3_class(cells$fill, "factor")
  expect_snapshot(
    {
      ggplot2::autoplot(grid, fill = 1:3)
      ggplot2::autoplot(grid, fill = matrix(1:12, 3))
      ggplot2::autoplot(grid, labels = NA)
      ggplot2::autoplot(grid, colour = "red")
      ggplot2::autoplot(list())
    },
    error = TRUE
  )
})

test_that("the hit map gives areas proportional to the sizes", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  cells <- ggplot2::fortify(map)
  sizes <- tabulate(map$unit, map$model$grid$size)
  expect_setequal(unique(cells$unit), which(sizes > 0))
  areas <- polygon_areas(cells, "unit")
  full_area <- sqrt(3) / 2
  expect_equal(unname(areas), full_area * sizes[sizes > 0] / max(sizes))
  expect_equal(cells$size, sizes[cells$unit])
  fill <- factor(rep(1:3, 4))
  expect_equal(ggplot2::fortify(map, fill = fill)$fill, fill[cells$unit])
  expect_equal(ggplot2::fortify(map), ggplot2::fortify(map, type = "hits"))
  # a level of no unit keeps its key with drop = FALSE
  plot <- ggplot2::autoplot(map, fill = factor(fill, levels = 1:4))
  expect_true(plot$layers[[2]]$show.legend)
})

test_that("the u-matrix display uses the prototype distances", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric", grid = "rect")
  pd <- prototype_distances(map)
  for (form in c("mean", "full", "smooth")) {
    expect_equal(
      ggplot2::fortify(map, type = "u_matrix", form = form),
      ggplot2::fortify(pd, form = form)
    )
  }
  cells <- ggplot2::fortify(pd)
  um <- u_matrix(pd)
  expect_equal(unique(cells$distance), um$distance)
  full <- ggplot2::fortify(pd, form = "full")
  expect_equal(
    unname(polygon_areas(full, "cell")),
    rep(0.25, nrow(u_matrix(pd, form = "full")))
  )
  expect_equal(sum(!is.na(unique(full[c("cell", "unit")])$unit)), 9)
  smooth <- ggplot2::fortify(pd, form = "smooth")
  expect_equal(smooth, distance_surface(pd, nx = 31, ny = 31))
  for (form in c("mean", "full", "smooth")) {
    expect_s3_class(ggplot2::autoplot(pd, form = form), "ggplot")
  }
  expect_error(ggplot2::autoplot(pd, colour = "red"), class = "rlib_error_dots")
})

test_that("the smooth u-matrix takes the width of its kernel (#206)", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric", grid = "rect")
  pd <- prototype_distances(map)
  wide <- distance_surface(pd, nx = 31, ny = 31, sigma = 1)
  expect_equal(ggplot2::fortify(pd, form = "smooth", sigma = 1), wide)
  expect_equal(
    ggplot2::fortify(map, type = "u_matrix", form = "smooth", sigma = 1),
    wide
  )
  expect_equal(
    ggplot2::fortify(pd, form = "smooth", sigma = NULL),
    ggplot2::fortify(pd, form = "smooth")
  )
  ## a wider kernel smooths the differences between neighbours
  narrow <- ggplot2::fortify(pd, form = "smooth")
  expect_lt(stats::sd(wide$distance), stats::sd(narrow$distance))
  expect_s3_class(ggplot2::autoplot(pd, form = "smooth", sigma = 1), "ggplot")
  expect_no_warning(
    ggplot2::autoplot(map, type = "u_matrix", form = "smooth", sigma = 1)
  )
  expect_snapshot(error = TRUE, {
    ggplot2::fortify(pd, form = "smooth", sigma = 0)
    ggplot2::autoplot(map, type = "u_matrix", form = "smooth", sigma = "a")
  })
})

test_that("the component planes can be ordered by their correlations", {
  skip_if_not_installed("ggplot2")
  # two groups of correlated variables, interleaved
  data <- withr::with_seed(5, {
    u <- stats::rnorm(200)
    v <- stats::rnorm(200)
    X <- cbind(u, v, u, v, u, v) + matrix(stats::rnorm(1200, sd = 0.3), 200)
    colnames(X) <- c("u1", "v1", "u2", "v2", "u3", "v3")
    X
  })
  map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), data)
  expect_equal(
    levels(ggplot2::fortify(map, type = "components")$variable),
    colnames(data)
  )
  planes <- ggplot2::fortify(map, type = "components", order = "correlation")
  ordered <- levels(planes$variable)
  # the planes of each group are side by side
  groups <- substr(ordered, 1, 1)
  expect_equal(sum(groups[-1] != groups[-6]), 1)
  # the best of the orders of the leaves of the tree, by brute force
  distances <- 1 - stats::cor(map$prototypes)
  tree <- stats::hclust(stats::as.dist(distances), method = "average")
  leaf_orders <- function(node) {
    if (node < 0) {
      return(list(-node))
    }
    left <- leaf_orders(tree$merge[node, 1])
    right <- leaf_orders(tree$merge[node, 2])
    orders <- list()
    for (l in left) {
      for (r in right) {
        orders <- c(orders, list(c(l, r), c(r, l)))
      }
    }
    orders
  }
  orders <- leaf_orders(nrow(tree$merge))
  costs <- vapply(orders, function(o) {
    sum(distances[cbind(o[-6], o[-1])])
  }, numeric(1))
  best <- orders[[which.min(costs)]]
  if (best[1] > best[6]) {
    best <- rev(best)
  }
  expect_equal(ordered, colnames(data)[best])
  expect_equal(planes$value[planes$variable == "u2"], ggplot2::fortify(
    map,
    type = "components", variables = "u2"
  )$value)
  # the order of the variables selected
  selected <- levels(ggplot2::fortify(map,
    type = "components", variables = c("v1", "u1", "v2"),
    order = "correlation"
  )$variable)
  expect_setequal(selected, c("v1", "u1", "v2"))
  expect_true(selected[2] != "u1")
  # two planes keep their order; a constant plane is placed
  expect_equal(levels(ggplot2::fortify(map,
    type = "components", variables = c("v1", "u1"), order = "correlation"
  )$variable), c("v1", "u1"))
  constant <- fit(
    som_model(som_grid(6, 5, topology = "hexagonal")),
    cbind(data, w = 1)
  )
  expect_setequal(levels(ggplot2::fortify(constant,
    type = "components", order = "correlation"
  )$variable), c(colnames(data), "w"))
  # the displays of the super-clusters order them too
  clusters <- super_cluster(map, k = 2)
  expect_equal(levels(ggplot2::fortify(clusters,
    type = "components", order = "correlation"
  )$variable), ordered)
  expect_snapshot(
    ggplot2::autoplot(map, type = "components", order = "random"),
    error = TRUE
  )
})

test_that("the component planes rescale each variable", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  data <- ggplot2::fortify(map, type = "components")
  expect_equal(levels(data$variable), paste0("V", 1:4))
  first <- data[data$variable == "V2" & !duplicated(data[c("unit", "variable")]), ]
  expect_equal(first$value, unname(map$prototypes[, 2]))
  expect_equal(range(first$relative), c(0, 1))
  selected <- ggplot2::fortify(map, type = "components", variables = c(3, 1))
  expect_equal(levels(selected$variable), c("V3", "V1"))
  expect_equal(
    ggplot2::fortify(map, type = "components", variables = "V3"),
    ggplot2::fortify(map, type = "components", variables = 3)
  )
  # a constant variable is in the middle of the scale
  constant <- fit(
    som_model(reference_grids()$hex),
    cbind(reference_data()$train, 1)
  )
  data <- ggplot2::fortify(constant, type = "components", variables = 5)
  expect_equal(unique(data$relative), 0.5)
  expect_snapshot(
    {
      ggplot2::autoplot(map, type = "components", variables = "petals")
      ggplot2::autoplot(map, type = "components", variables = 5)
      ggplot2::autoplot(map, type = "components", variables = list(1))
      ggplot2::autoplot(map, type = "components", common_scale = "yes")
      ggplot2::autoplot(fit_reference_map("relational"), type = "components")
    },
    error = TRUE
  )
})

test_that("the glyphs stay inside the cells", {
  skip_if_not_installed("ggplot2")
  for (grid in c("hex", "rect")) {
    map <- fit_reference_map("numeric", grid = grid)
    pts <- map$model$grid$pts
    height <- if (grid == "rect") 0.45 else 0.33
    lines <- ggplot2::fortify(map, type = "prototypes")
    expect_equal(nrow(lines), 4 * map$model$grid$size)
    expect_true(all(abs(lines$x - pts[lines$unit, 1]) <= 0.4 + 1e-12))
    expect_true(all(abs(lines$y - pts[lines$unit, 2]) <= height + 1e-12))
    stars <- ggplot2::fortify(map, type = "prototypes", glyph = "stars")
    expect_equal(nrow(stars), 4 * map$model$grid$size)
    radius <- sqrt((stars$x - pts[stars$unit, 1])^2 +
      (stars$y - pts[stars$unit, 2])^2)
    expect_true(all(radius <= 0.5 + 1e-12))
    bars <- ggplot2::fortify(map, type = "prototypes", glyph = "bars")
    expect_true(all(abs(bars$xmin - pts[bars$unit, 1]) <= 0.4 + 1e-12))
    expect_true(all(bars$xmax > bars$xmin))
    expect_true(all(bars$ymax >= bars$ymin))
  }
})

test_that("a single variable gives one centred bar per unit", {
  skip_if_not_installed("ggplot2")
  one <- fit(
    som_model(reference_grids()$rect),
    reference_data()$train[, 1, drop = FALSE]
  )
  pts <- one$model$grid$pts
  bars <- ggplot2::fortify(one, type = "prototypes", glyph = "bars")
  expect_equal(nrow(bars), one$model$grid$size)
  expect_equal((bars$xmin + bars$xmax) / 2, pts[bars$unit, 1])
  expect_equal(bars$xmax - bars$xmin, rep(0.72, nrow(bars)))
})

test_that("the glyphs scale the variables separately or globally", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  height <- 0.33
  centre <- map$model$grid$pts[, 2]
  lines <- ggplot2::fortify(map, type = "prototypes")
  scaled <- (lines$y - centre[lines$unit] + height) / (2 * height)
  for (variable in levels(lines$variable)) {
    expect_equal(range(scaled[lines$variable == variable]), c(0, 1))
  }
  global <- ggplot2::fortify(map, type = "prototypes", global_scale = TRUE)
  scaled <- (global$y - centre[global$unit] + height) / (2 * height)
  expect_equal(
    scaled,
    as.vector(t(map$prototypes) - min(map$prototypes)) /
      diff(range(map$prototypes))
  )
  values <- matrix(seq_len(2 * map$model$grid$size), ncol = 2)
  given <- ggplot2::fortify(map, type = "prototypes", values = values)
  expect_equal(levels(given$variable), c("V1", "V2"))
  expect_equal(
    ggplot2::fortify(map, type = "prototypes", values = as.data.frame(values)),
    given
  )
})

test_that("the stars turn as a clock with clock = TRUE", {
  skip_if_not_installed("ggplot2")
  for (grid in c("hex", "rect")) {
    map <- fit_reference_map("numeric", grid = grid)
    pts <- map$model$grid$pts
    for (type in c("prototypes", "data")) {
      stars <- ggplot2::fortify(map, type = type, glyph = "stars")
      clock <- ggplot2::fortify(map,
        type = type, glyph = "stars",
        clock = TRUE
      )
      # the mirror image of the default star across the first diagonal
      expect_equal(clock$x - pts[clock$unit, 1], stars$y - pts[stars$unit, 2])
      expect_equal(clock$y - pts[clock$unit, 2], stars$x - pts[stars$unit, 1])
    }
    # the first variable at the top, the second one to its right
    clock <- ggplot2::fortify(map,
      type = "prototypes", glyph = "stars",
      clock = TRUE
    )
    radius <- sqrt((clock$x - pts[clock$unit, 1])^2 +
      (clock$y - pts[clock$unit, 2])^2)
    first <- clock$variable == levels(clock$variable)[1]
    expect_equal(clock$x[first], pts[clock$unit[first], 1])
    expect_equal(
      clock$y[first] - pts[clock$unit[first], 2],
      radius[first]
    )
    second <- clock$variable == levels(clock$variable)[2]
    expect_equal(
      clock$x[second] - pts[clock$unit[second], 1],
      radius[second] * sin(2 * pi / 4)
    )
  }
  # the displays of the super-clusters pass it on
  expect_equal(
    ggplot2::fortify(super_cluster(map, k = 2),
      type = "prototypes", glyph = "stars", clock = TRUE
    ),
    clock
  )
})

test_that("the bars of more than 12 variables have no legend", {
  skip_if_not_installed("ggplot2")
  skip_if(utils::packageVersion("ggplot2") < "3.5.0")
  map <- fit_reference_map("numeric")
  legend <- function(variables) {
    values <- matrix(seq_len(12 * variables), nrow = 12)
    plot <- ggplot2::autoplot(map,
      type = "prototypes", glyph = "bars",
      values = values
    )
    ggplot2::get_guide_data(plot, "fill")
  }
  expect_equal(nrow(legend(12)), 12)
  expect_null(legend(13))
})

test_that("the data display gives one glyph per observation", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  data <- ggplot2::fortify(map, type = "data")
  expect_equal(max(data$group), nrow(map$data))
  expect_equal(data$unit[!duplicated(data$group)], map$unit)
  values <- rnorm(length(map$unit))
  one <- ggplot2::fortify(map, type = "data", values = values)
  # a dash per observation
  expect_equal(nrow(one), 2 * length(map$unit))
})

test_that("a factor gives the counts of its levels on a common scale", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  classes <- factor(rep(c("a", "b", "c"), length.out = length(map$unit)))
  bars <- ggplot2::fortify(map, type = "data", values = classes)
  counts <- table(factor(map$unit, levels = 1:12), classes)
  used <- unname(which(rowSums(counts) > 0))
  expect_equal(unique(bars$unit), used)
  heights <- (bars$ymax - bars$ymin) / (2 * 0.33)
  expect_equal(heights, as.vector(t(counts[used, ])) / max(counts))
  expect_equal(levels(bars$variable), c("a", "b", "c"))
  expect_equal(
    ggplot2::fortify(map, type = "data", values = as.character(classes)),
    bars
  )
  expect_equal(
    ggplot2::fortify(map, type = "data", values = data.frame(classes)),
    bars
  )
  lines <- ggplot2::fortify(map,
    type = "data", values = classes,
    glyph = "lines"
  )
  expect_equal(nrow(lines), nrow(bars))
  ## relational and kernel maps display given values
  rmap <- fit_reference_map("relational")
  expect_equal(
    ggplot2::fortify(rmap, type = "data", values = classes)$unit,
    rep(unname(which(rowSums(table(factor(rmap$unit, 1:12), classes)) > 0)),
      each = 3
    )
  )
})

test_that("the glyph displays check their data", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  kmap <- fit_reference_map("kernel")
  lean <- fit(map$model, reference_data()$train, keep_data = FALSE)
  expect_snapshot(
    {
      ggplot2::autoplot(kmap, type = "prototypes")
      ggplot2::autoplot(kmap, type = "data")
      ggplot2::autoplot(lean, type = "data")
      ggplot2::autoplot(map, type = "data", glyph = "bars")
      ggplot2::autoplot(map, type = "data", values = 1:3)
      ggplot2::autoplot(map, type = "data", values = factor(1:3))
      ggplot2::autoplot(map, type = "data", values = list(1, 2))
      ggplot2::autoplot(map, type = "prototypes", values = matrix(1, 3, 2))
      ggplot2::autoplot(map,
        type = "prototypes",
        values = data.frame(a = letters[1:12])
      )
      ggplot2::autoplot(map, type = "prototypes", global_scale = 1)
      ggplot2::autoplot(map, type = "prototypes", glyph = "stars", clock = NA)
      ggplot2::autoplot(map, type = "prototypes", glyph = "pies")
    },
    error = TRUE
  )
})

test_that("the projection shows the map in the data space", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  data <- ggplot2::fortify(map, type = "projection")
  expect_equal(table(data$kind)[["observation"]], nrow(map$data))
  expect_equal(table(data$kind)[["prototype"]], 12)
  # the axes are oriented so that the largest absolute score of the
  # observations along each of them is positive
  signs <- function(scores) {
    apply(scores, 2, function(score) sign(score[which.max(abs(score))]))
  }
  pca <- stats::prcomp(map$data)
  expect_equal(
    as.matrix(data[data$kind == "prototype", c("x", "y")]),
    sweep(
      stats::predict(pca, map$prototypes)[, 1:2], 2, signs(pca$x[, 1:2]), "*"
    ),
    ignore_attr = TRUE
  )
  # scale() leaves attributes that mislead predict() on the PCA
  scaled <- fit(map$model, scale(reference_data()$train))
  data <- ggplot2::fortify(scaled, type = "projection")
  scores <- stats::prcomp(scale(reference_data()$train))$x[, 1:2]
  expect_equal(
    as.matrix(data[data$kind == "observation", c("x", "y")]),
    sweep(scores, 2, signs(scores), "*"),
    ignore_attr = TRUE
  )
  two <- fit(som_model(reference_grids()$rect), reference_data()$train[, 1:2])
  data <- ggplot2::fortify(two, type = "projection")
  expect_equal(
    as.matrix(data[data$kind == "prototype", c("x", "y")]),
    two$prototypes,
    ignore_attr = TRUE
  )
  lean <- fit(map$model, reference_data()$train, keep_data = FALSE)
  expect_equal(
    unique(ggplot2::fortify(lean, type = "projection")$kind),
    "prototype"
  )
  lean_two <- fit(two$model, reference_data()$train[, 1:2], keep_data = FALSE)
  data <- ggplot2::fortify(lean_two, type = "projection")
  expect_equal(unique(data$kind), "prototype")
  expect_equal(
    as.matrix(data[, c("x", "y")]), lean_two$prototypes,
    ignore_attr = TRUE
  )
  one <- fit(
    som_model(reference_grids()$rect),
    reference_data()$train[, 1, drop = FALSE]
  )
  expect_snapshot(
    {
      ggplot2::autoplot(one, type = "projection")
      ggplot2::autoplot(fit_reference_map("relational"), type = "projection")
    },
    error = TRUE
  )
})

test_that("the polygons of the u-matrix show the distances (#23)", {
  skip_if_not_installed("ggplot2")
  for (grid in c("hex", "rect")) {
    map <- fit_reference_map("numeric", grid = grid)
    sg <- map$model$grid
    pd <- prototype_distances(map)
    polygons <- ggplot2::fortify(pd, form = "polygon")
    expect_identical(polygons, ggplot2::fortify(map,
      type = "u_matrix",
      form = "polygon"
    ))
    n_directions <- if (grid == "hex") 6 else 4
    expect_equal(nrow(polygons), sg$size * n_directions)
    expect_equal(polygons$distance, u_matrix(map)$distance[polygons$unit])
    # naive: the vertex towards each neighbour
    D <- as.matrix(pd)
    G <- as.matrix(dist(sg$pts))
    neighbour <- abs(G - 1) < 1e-8
    range <- range(D[neighbour & upper.tri(G)])
    for (unit in seq_len(sg$size)) {
      vertices <- polygons[polygons$unit == unit, c("x", "y")]
      offsets <- sweep(as.matrix(vertices), 2, sg$pts[unit, ])
      shrinks <- numeric()
      for (other in which(neighbour[unit, ])) {
        step <- sg$pts[other, ] - sg$pts[unit, ]
        shrink <- (D[unit, other] - range[1]) / diff(range)
        shrinks <- c(shrinks, shrink)
        expected <- step * 0.5 * (1 - 0.9 * shrink)
        found <- abs(offsets[, 1] - expected[1]) < 1e-8 &
          abs(offsets[, 2] - expected[2]) < 1e-8
        expect_identical(sum(found), 1L)
      }
      # the directions without a neighbour use the mean
      radii <- unname(sqrt(rowSums(offsets^2)))
      expect_equal(
        sort(radii),
        sort(c(
          0.5 * (1 - 0.9 * shrinks),
          rep(0.5 * (1 - 0.9 * mean(shrinks)), n_directions - length(shrinks))
        ))
      )
    }
  }
  # equal distances give full polygons
  flat <- fit(som_model(reference_grids()$rect), matrix(1, 20, 2))
  polygons <- ggplot2::fortify(flat, type = "u_matrix", form = "polygon")
  expect_equal(
    unname(polygon_areas(polygons, "cell")),
    rep(0.5, 9)
  )
  # a single unit has no neighbour
  single <- fit(som_model(som_grid(1, 1)), reference_data()$train)
  polygons <- ggplot2::fortify(single, type = "u_matrix", form = "polygon")
  expect_equal(polygons$x, c(1.5, 1, 0.5, 1))
  expect_equal(polygons$y, c(1, 1.5, 1, 0.5))
})

test_that("the prototypes are placed by multidimensional scaling (#23)", {
  skip_if_not_installed("ggplot2")
  for (type in c("numeric", "relational", "kernel")) {
    map <- fit_reference_map(type)
    data <- ggplot2::fortify(map, type = "mds")
    expect_named(data, c("unit", "x", "y", "size"))
    expect_identical(data$size, tabulate(map$unit, map$model$grid$size))
    reference <- stats::cmdscale(prototype_distances(map), k = 2)
    expect_equal(abs(as.matrix(data[c("x", "y")])), abs(reference),
      ignore_attr = TRUE
    )
    # the point farthest along each axis has a positive coordinate
    expect_gt(data$x[which.max(abs(data$x))], 0)
    expect_gt(data$y[which.max(abs(data$y))], 0)
  }
  map <- fit_reference_map("numeric")
  # the Euclidean case is the PCA of the prototypes
  pca <- stats::prcomp(map$prototypes)
  data <- ggplot2::fortify(map, type = "mds")
  expect_equal(abs(as.matrix(data[c("x", "y")])), abs(pca$x[, 1:2]),
    ignore_attr = TRUE
  )
  expect_equal(
    classical_scaling(prototype_distances(map))$share,
    pca$sdev[1:2]^2 / sum(pca$sdev^2)
  )
  filled <- ggplot2::fortify(map, type = "mds", fill = letters[1:12])
  expect_identical(levels(filled$fill), letters[1:12])
  plot <- ggplot2::autoplot(map, type = "mds", fill = letters[1:12])
  expect_no_error(ggplot2::ggplot_build(plot))
  expect_identical(classical_scaling(dist(rep(0, 3)))$share, c(0, 0))
  small <- fit(som_model(som_grid(2, 1)), reference_data()$train)
  expect_snapshot(ggplot2::autoplot(small, type = "mds"), error = TRUE)
  expect_warning(
    ggplot2::autoplot(map, type = "mds", form = "full"),
    class = "yasomi_warning_unused_argument"
  )
})

test_that("the arguments of other displays are ignored with a warning", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  expect_snapshot({
    plot <- ggplot2::autoplot(map, glyph = "stars")
    plot <- ggplot2::autoplot(map,
      type = "projection", form = "full",
      variables = 1
    )
    plot <- ggplot2::autoplot(map, type = "u_matrix", fill = 1:12)
    plot <- ggplot2::autoplot(map, type = "prototypes", clock = TRUE)
  })
  expect_warning(ggplot2::autoplot(map, glyph = "stars"),
    class = "yasomi_warning_unused_argument"
  )
  expect_warning(
    ggplot2::autoplot(map, type = "data", glyph = "lines", clock = TRUE),
    class = "yasomi_warning_unused_argument"
  )
  expect_snapshot(ggplot2::autoplot(map, colour = "red"), error = TRUE)
})

test_that("the displays on the grid draw borders between groups of units", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  groups <- rep(1:3, each = 4)
  borders <- grid_borders(map, groups)
  for (type in c("hits", "u_matrix", "components", "prototypes", "data")) {
    plot <- ggplot2::autoplot(map, type = type, borders = groups)
    layer <- plot$layers[[length(plot$layers)]]
    expect_s3_class(layer$geom, "GeomSegment")
    expect_identical(layer$data, borders)
    expect_identical(layer$aes_params$linewidth, 1)
    expect_identical(
      ggplot2::fortify(map, type = type, borders = groups),
      ggplot2::fortify(map, type = type)
    )
  }
  expect_warning(
    ggplot2::autoplot(map, type = "projection", borders = groups),
    class = "yasomi_warning_unused_argument"
  )
  expect_snapshot(ggplot2::autoplot(map, borders = 1:3), error = TRUE)
  # thinner on wider maps
  expect_identical(border_width(som_grid(15, 4)), 1)
  expect_equal(border_width(som_grid(30, 4)), 15 / 30)
  expect_identical(border_width(som_grid(80, 50, topology = "hexagonal")), 0.4)
})

test_that("the glyphs of a single variable are dashes and rays", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  grid <- map$model$grid
  values <- seq_along(map$unit)
  lines <- ggplot2::fortify(map, type = "data", values = values)
  expect_identical(nrow(lines), 2L * length(values))
  # two points per observation, at the same height, across the box
  first <- lines[c(TRUE, FALSE), ]
  second <- lines[c(FALSE, TRUE), ]
  expect_identical(first$group, seq_along(values))
  expect_identical(second$group, seq_along(values))
  expect_equal(first$y, second$y)
  expect_equal(second$x - first$x, rep(0.8, length(values)))
  expect_equal((first$x + second$x) / 2, grid$pts[map$unit, 1])
  # a ray from the centre of the unit
  stars <- ggplot2::fortify(map, type = "data", values = values, glyph = "stars")
  first <- stars[c(TRUE, FALSE), ]
  expect_equal(first$x, grid$pts[map$unit, 1])
  expect_equal(first$y, grid$pts[map$unit, 2])
  # the prototypes of a map of a single variable
  single <- fit(som_model(grid), reference_data()$train[, 1, drop = FALSE])
  prototypes <- ggplot2::fortify(single, type = "prototypes")
  expect_equal(nrow(prototypes), 2 * grid$size)
  skip_if_not_installed("vdiffr")
  vdiffr::expect_doppelganger(
    "data single variable",
    ggplot2::autoplot(map, type = "data", values = values)
  )
})

test_that("the displays on the grid draw the observations (#153)", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  grid <- map$model$grid
  n <- length(map$unit)
  classes <- factor(rep(c("a", "b", "c"), length.out = n))
  # the fills of the cells, in shades of grey
  is_grey <- function(plot) {
    fills <- unlist(lapply(seq_along(plot$layers), function(i) {
      ggplot2::layer_data(plot, i)$fill
    }))
    rgb <- grDevices::col2rgb(fills[!is.na(fills)])
    length(rgb) > 0 && all(rgb[1, ] == rgb[2, ] & rgb[2, ] == rgb[3, ])
  }
  cases <- list(
    list(type = "hits"),
    list(type = "hits", fill = seq_len(grid$size)),
    list(type = "u_matrix"),
    list(type = "u_matrix", form = "full"),
    list(type = "u_matrix", form = "polygon"),
    list(type = "u_matrix", form = "smooth"),
    list(type = "components"),
    list(type = "components", common_scale = TRUE),
    list(type = "smoothed_hits"),
    list(type = "p_matrix"),
    list(type = "u_star_matrix")
  )
  for (case in cases) {
    draw <- function(...) do.call(ggplot2::autoplot, c(list(map), case, ...))
    # the cells of the plain hit map are grey already
    if (!identical(case, list(type = "hits"))) {
      expect_false(is_grey(draw()))
    }
    plot <- draw(list(values = classes))
    expect_true(is_grey(plot))
    # an outline and a point per observation, spread around its unit
    last <- length(plot$layers)
    outline <- ggplot2::layer_data(plot, last - 1)
    points <- ggplot2::layer_data(plot, last)
    outline <- outline[outline$PANEL == 1, ]
    points <- points[points$PANEL == 1, ]
    radius <- if (identical(case$form, "full")) 0.2 else 0.35
    spread <- spread_positions(unname(map$unit), grid$pts, radius)
    expect_equal(points$x, spread[, 1])
    expect_equal(points$y, spread[, 2])
    expect_equal(outline[c("x", "y")], points[c("x", "y")])
    expect_true(all(outline$colour == "black"))
    expect_true(all(outline$size > points$size))
    # one colour per level
    expect_length(unique(points$colour), 3)
    expect_true(all(tapply(points$colour, classes, function(colours) {
      length(unique(colours)) == 1
    })))
    # the data of the display do not change
    expect_identical(
      do.call(ggplot2::fortify, c(list(map), case, list(values = classes))),
      do.call(ggplot2::fortify, c(list(map), case))
    )
  }
  # numbers on the viridis scale, the missing ones not drawn
  numbers <- seq_len(n) / n
  numbers[2] <- NA
  plot <- ggplot2::autoplot(map, type = "u_matrix", values = numbers)
  points <- ggplot2::layer_data(plot, length(plot$layers))
  expect_identical(nrow(points), n - 1L)
  expect_identical(toupper(substr(points$colour[n - 1], 1, 7)), "#FDE725")
  expect_identical(plot$labels$colour, "numbers")
  # the points are smaller on wider maps and in crowded units
  wide <- som_grid(40, 30)
  expect_lt(
    observation_size(wide, rep(1:10, 10), 0.35),
    observation_size(grid, rep(1:10, 10), 0.35)
  )
  expect_lt(
    observation_size(grid, rep(1:2, 10), 0.35),
    observation_size(grid, 1:2, 0.35)
  )
  expect_identical(observation_size(grid, 1, 0.35), 2)
  expect_identical(observation_size(wide, rep(1, 100), 0.2), 0.4)
  # the smooth u-matrix of a sphere
  # the data of test-sphere.R
  data <- withr::with_seed(2, matrix(rnorm(300), 100, 3) %*% diag(3:1))
  sphere <- fit(som_model(som_sphere(3)), data)
  plot <- ggplot2::autoplot(sphere,
    type = "u_matrix", form = "smooth",
    values = rep(c("a", "b"), length.out = nrow(data))
  )
  expect_true(is_grey(plot))
  # over the borders, also those of the super-clusters
  plot <- ggplot2::autoplot(map, values = classes, borders = rep(1:3, 4))
  geoms <- vapply(plot$layers, function(layer) class(layer$geom)[1], "")
  expect_identical(
    unname(utils::tail(geoms, 3)), c("GeomSegment", "GeomPoint", "GeomPoint")
  )
  clusters <- super_cluster(map, k = 3)
  plot <- ggplot2::autoplot(clusters, type = "u_matrix", values = classes)
  expect_s3_class(plot$layers[[length(plot$layers)]]$geom, "GeomPoint")
  # the other displays ignore the values
  expect_warning(
    ggplot2::autoplot(map, type = "gradient", values = classes),
    class = "yasomi_warning_unused_argument"
  )
  expect_snapshot(
    {
      ggplot2::autoplot(map, type = "u_matrix", values = 1:3)
      ggplot2::autoplot(map, type = "u_matrix", values = cbind(1:n, 1:n))
    },
    error = TRUE
  )
  # som_girafe() draws them under its interactive layer, som_plotly() not
  skip_if_not_installed("ggiraph")
  plot <- som_girafe(map, type = "u_matrix", values = classes, ggplot = TRUE)
  geoms <- vapply(plot$layers, function(layer) class(layer$geom)[1], "")
  expect_identical(sum(geoms == "GeomPoint"), 2L)
  skip_if_not_installed("plotly")
  expect_warning(
    som_plotly(map, type = "u_matrix", values = classes),
    class = "yasomi_warning_unused_argument"
  )
})

test_that("fortify() describes the Pareto front (#110)", {
  skip_if_not_installed("ggplot2")
  data <- reference_data()
  model <- som_model(reference_grids()$hex, steps = 10)
  spread <- function(map) -sum(apply(map$prototypes, 2, stats::sd))
  tune <- som_tune(model, data$train,
    min_radius = seq(0, 1.5, by = 0.25), criterion = kaski_lagus_error,
    measures = list("organisation", "kaski_lagus_error", spread = spread)
  )
  results <- tune$results
  # the measures, the criterion drawn once
  measures <- ggplot2::fortify(tune)
  expect_identical(levels(measures$measure), c(
    "quantisation error", "Kaski and Lagus' error",
    "organisation of the prototypes", "spread"
  ))
  expect_equal(measures$value, c(
    results$quantisation_error, results$criterion, results$organisation,
    results$spread
  ))
  # the front in the plane of two objectives
  front <- ggplot2::fortify(tune, type = "pareto")
  expect_named(front, c(
    "fit", "setting", "run", "x", "y", "pareto", "staircase", "best"
  ))
  expect_equal(front$x, results$criterion)
  expect_equal(front$y, results$organisation)
  expect_identical(front$pareto, results$pareto)
  expect_identical(which(front$best), tune$best_index)
  for (objectives in list(
    c("criterion", "organisation"), c("organisation", "spread"),
    c("spread", "quantisation_error")
  )) {
    plane <- ggplot2::fortify(tune, type = "pareto", objectives = objectives)
    values <- as.matrix(results[objectives])
    values[, objectives == "organisation"] <-
      -values[, objectives == "organisation"]
    expect_identical(
      plane$staircase,
      colSums(dominance_ref(values)) == 0
    )
    # the staircase is a part of the front of all the objectives
    expect_true(all(plane$pareto[plane$staircase]))
  }
  # with two objectives, the staircase is the front
  two <- som_tune(model, data$train,
    min_radius = seq(0, 1.5, by = 0.25), measures = "organisation"
  )
  plane <- ggplot2::fortify(two, type = "pareto")
  expect_identical(plane$staircase, plane$pareto)
  # a parameter that is not numerical has discrete colours
  kernels <- som_tune(model, data$train,
    neighbourhood = c("gaussian", "linear"), measures = "organisation"
  )
  plane <- ggplot2::fortify(kernels, type = "pareto")
  expect_identical(levels(plane$setting), c("gaussian", "linear"))
  built <- ggplot2::ggplot_build(ggplot2::autoplot(kernels, type = "pareto"))
  expect_true(built$plot$scales$get_scales("colour")$is_discrete())
  expect_snapshot(error = TRUE, {
    ggplot2::autoplot(som_tune(model, data$train), type = "pareto")
    ggplot2::autoplot(tune, type = "pareto", objectives = "spread")
    ggplot2::autoplot(tune, type = "pareto", objectives = c("spread", "size"))
    ggplot2::autoplot(tune,
      type = "pareto", objectives = c("spread", "spread")
    )
  })
})

test_that("fortify() describes the tuning results", {
  skip_if_not_installed("ggplot2")
  data <- reference_data()
  grid <- reference_grids()$hex
  model <- som_model(grid, steps = 10)
  radii <- seq(2, 3, length.out = 3)
  tune <- som_tune(model, data$train,
    max_radius = radii,
    criterion = kaski_lagus_error
  )
  tuned <- ggplot2::fortify(tune)
  expect_equal(
    levels(tuned$measure),
    c("quantisation error", "Kaski and Lagus' error")
  )
  expect_equal(tuned$setting, rep(radii, 2))
  expect_equal(
    tuned$value,
    c(tune$results$quantisation_error, tune$results$criterion)
  )
  expect_equal(which(tuned$best), tune$best_index + c(0, 3))
  two <- som_tune(model, data$train,
    max_radius = radii[1:2], steps = c(5, 10)
  )
  # the first parameter on the axis, the others in colours
  tuned <- ggplot2::fortify(two)
  expect_equal(tuned$setting, rep(radii[1:2], 2))
  expect_equal(tuned$group, factor(rep(c(5, 10), each = 2)))
  three <- som_tune(model, data$train,
    neighbourhood = c("linear", "gaussian"), max_radius = radii[1:2],
    steps = c(5, 10)
  )
  tuned <- ggplot2::fortify(three)
  expect_equal(
    tuned$setting[1:4],
    factor(rep(c("linear", "gaussian"), 2), levels = c("linear", "gaussian"))
  )
  expect_equal(
    as.character(tuned$group[1:8]),
    paste0("max_radius = ", rep(radii[1:2], each = 2), ", steps = ",
      rep(c(5, 10), each = 4)
    )
  )
  # the settings of the Pareto display combine them
  pareto <- som_tune(model, data$train,
    max_radius = radii[1:2], steps = c(5, 10), measures = "organisation"
  )
  setting <- ggplot2::fortify(pareto, type = "pareto")$setting
  expect_s3_class(setting, "factor")
  expect_equal(as.character(setting[1]), "max_radius = 2, steps = 5")
  kernels <- som_tune(model, data$train,
    neighbourhood = c("linear", "gaussian")
  )
  expect_equal(
    ggplot2::fortify(kernels)$setting,
    factor(c("linear", "gaussian"), levels = c("linear", "gaussian"))
  )
  runs <- som_tune(model, data$train,
    n_init = 2,
    init = som_init_random()
  )
  expect_equal(ggplot2::fortify(runs)$setting, 1:2)
})

test_that("the maps have equal scales on both axes (#45)", {
  skip_if_not_installed("ggplot2")
  map <- fit_reference_map("numeric")
  plots <- list(
    ggplot2::autoplot(map$model$grid),
    ggplot2::autoplot(map),
    ggplot2::autoplot(map, type = "u_matrix", form = "smooth"),
    ggplot2::autoplot(map, type = "components"),
    ggplot2::autoplot(map, type = "data"),
    ggplot2::autoplot(map, type = "projection")
  )
  for (plot in plots) {
    expect_equal(plot$coordinates$ratio, 1)
  }
})

test_that("the labels display writes the observations in their cells", {
  skip_if_not_installed("ggplot2")
  data <- scale(as.matrix(iris[1:40, 1:4]))
  rownames(data) <- paste0("o", 1:40)
  map <- fit(som_model(som_grid(4, 3)), data)
  labels <- ggplot2::fortify(map, type = "labels")
  expect_named(labels, c("label", "observation", "unit", "x", "y"))
  expect_identical(labels$observation, seq_len(40))
  expect_identical(labels$unit, map$unit)
  expect_identical(labels$label, rownames(data))
  # the labels of a unit are spread in its cell, around its centre
  grid <- map$model$grid
  centres <- tapply(labels$y, labels$unit, mean)
  units <- as.integer(names(centres))
  expect_equal(unname(c(centres)), unname(grid$pts[units, 2]))
  expect_equal(labels$x, unname(grid$pts[map$unit, 1]))
  expect_lte(max(abs(labels$y - grid$pts[map$unit, 2])), 0.35 + 1e-12)
  custom <- ggplot2::fortify(map, type = "labels", values = map$unit * 2)
  expect_identical(custom$label, as.character(map$unit * 2))
  # the missing and empty labels are skipped
  some <- ifelse(seq_len(40) %% 4 == 0, rownames(data), "")
  some[1] <- NA
  sparse <- ggplot2::fortify(map, type = "labels", values = some)
  expect_identical(sparse$observation, seq(4L, 40L, by = 4L))
  expect_identical(sparse$label, rownames(data)[sparse$observation])
  single <- sparse[!duplicated(sparse$unit) &
    !(sparse$unit %in% sparse$unit[duplicated(sparse$unit)]), ]
  expect_equal(single$y, unname(grid$pts[single$unit, 2]))
  # without names, the observations are numbered
  unnamed <- map
  unnamed$data <- NULL
  expect_identical(
    ggplot2::fortify(unnamed, type = "labels")$label,
    as.character(seq_along(map$unit))
  )
  expect_snapshot(
    ggplot2::autoplot(map, type = "labels", values = 1:3),
    error = TRUE
  )
  # the labels of dissimilarities and of kernel matrices
  cities <- suppressWarnings(fit(som_model(som_grid(3, 2)), eurodist))
  expect_identical(
    ggplot2::fortify(cities, type = "labels")$label,
    labels(eurodist)
  )
  kernel <- fit(
    som_model(som_grid(3, 2)),
    as_kernel_matrix(eurodist, spectrum = "clip")
  )
  expect_identical(
    ggplot2::fortify(kernel, type = "labels")$label,
    labels(eurodist)
  )
  skip_if_not_installed("vdiffr")
  vdiffr::expect_doppelganger(
    "labels",
    ggplot2::autoplot(map, type = "labels")
  )
})

test_that("the displays are drawn", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  for (grid in c("hex", "rect")) {
    map <- fit_reference_map("numeric", grid = grid)
    sg <- map$model$grid
    plot <- function(...) ggplot2::autoplot(...)
    vdiffr::expect_doppelganger(paste("grid", grid), plot(sg))
    vdiffr::expect_doppelganger(
      paste("grid", grid, "fill labels"),
      plot(sg, fill = seq_len(sg$size), labels = TRUE)
    )
    vdiffr::expect_doppelganger(paste("hits", grid), plot(map))
    vdiffr::expect_doppelganger(
      paste("hits", grid, "fill"),
      plot(map, fill = factor(rep(1:3, length.out = sg$size)))
    )
    for (form in c("mean", "full", "polygon")) {
      vdiffr::expect_doppelganger(
        paste("u-matrix", grid, form),
        plot(map, type = "u_matrix", form = form)
      )
    }
    vdiffr::expect_doppelganger(
      paste("components", grid),
      plot(map, type = "components")
    )
    vdiffr::expect_doppelganger(
      paste("components", grid, "common"),
      plot(map, type = "components", common_scale = TRUE, variables = 1:2)
    )
    for (glyph in c("lines", "stars", "bars")) {
      vdiffr::expect_doppelganger(
        paste("prototypes", grid, glyph),
        plot(map, type = "prototypes", glyph = glyph)
      )
    }
    for (glyph in c("lines", "stars")) {
      vdiffr::expect_doppelganger(
        paste("data", grid, glyph),
        plot(map, type = "data", glyph = glyph)
      )
    }
    vdiffr::expect_doppelganger(
      paste("prototypes", grid, "clock"),
      plot(map, type = "prototypes", glyph = "stars", clock = TRUE)
    )
    classes <- factor(rep(c("a", "b", "c"), length.out = length(map$unit)))
    vdiffr::expect_doppelganger(
      paste("u-matrix", grid, "observations"),
      plot(map, type = "u_matrix", values = classes)
    )
    vdiffr::expect_doppelganger(
      paste("hits", grid, "observations"),
      plot(map, values = seq_along(map$unit))
    )
    vdiffr::expect_doppelganger(
      paste("data", grid, "factor"),
      plot(map, type = "data", values = classes)
    )
    vdiffr::expect_doppelganger(
      paste("projection", grid),
      plot(map, type = "projection")
    )
    vdiffr::expect_doppelganger(paste("mds", grid), plot(map, type = "mds"))
  }
  vdiffr::expect_doppelganger(
    "prototypes bars crowded",
    ggplot2::autoplot(fit_reference_map("numeric"),
      type = "prototypes", glyph = "bars", global_scale = TRUE,
      values = outer(1:12, 1:16, function(unit, j) sin(unit + j / 3))
    )
  )
  vdiffr::expect_doppelganger(
    "mds fill",
    ggplot2::autoplot(fit_reference_map("relational"),
      type = "mds", fill = rep(1:3, 4)
    )
  )
  data <- reference_data()
  tune <- som_tune(som_model(reference_grids()$hex, steps = 10), data$train,
    max_radius = seq(2, 3, length.out = 3), criterion = kaski_lagus_error
  )
  vdiffr::expect_doppelganger("tuning", ggplot2::autoplot(tune))
  front <- som_tune(som_model(reference_grids()$hex, steps = 10), data$train,
    min_radius = seq(0, 1.5, by = 0.25),
    measures = c("organisation", "topographic_error")
  )
  vdiffr::expect_doppelganger("tuning measures", ggplot2::autoplot(front))
  two <- withr::with_seed(1, som_tune(
    som_model(reference_grids()$hex, steps = 10), data$train,
    max_radius = c(2, 2.5, 3), min_radius = c(0, 0.5), folds = 3
  ))
  vdiffr::expect_doppelganger("tuning two parameters", ggplot2::autoplot(two))
  gtm <- without_coarse_warning(som_tune(
    gtm_model(som_grid(8, 8)), data$train,
    basis = list(som_grid(2, 2), som_grid(3, 3, topology = "hexagonal")),
    width = c(1, 2)
  ))
  vdiffr::expect_doppelganger("tuning a gtm", ggplot2::autoplot(gtm))
  vdiffr::expect_doppelganger(
    "pareto front",
    ggplot2::autoplot(front, type = "pareto")
  )
  vdiffr::expect_doppelganger(
    "pareto front maximised",
    ggplot2::autoplot(front,
      type = "pareto",
      objectives = c("organisation", "topographic_error")
    )
  )
})

test_that("the smooth u-matrix is drawn", {
  # isoband starts each contour polygon at the first point it meets in a
  # std::unordered_map, whose order depends on the C++ standard library: the
  # same polygons start elsewhere with libc++ (macOS) than with libstdc++
  skip_on_os("mac")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  for (grid in c("hex", "rect")) {
    map <- fit_reference_map("numeric", grid = grid)
    vdiffr::expect_doppelganger(
      paste("u-matrix", grid, "smooth"),
      ggplot2::autoplot(map, type = "u_matrix", form = "smooth")
    )
  }
})
