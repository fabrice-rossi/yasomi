## Component planes chosen by a formula, with summaries per unit of the
## observations (#153), checked against naive computations per unit.

## a map of the flowers on a small grid, a few units empty
planes_map <- function(...) {
  withr::with_seed(1, fit(
    som_model(som_grid(6, 5, topology = "hexagonal"), ...),
    scale(datasets::iris[1:4])
  ))
}

## the values of the plane of a term, one per unit
plane_of <- function(data, label) {
  rows <- data[data$variable == label, ]
  rows <- rows[!duplicated(rows$unit), ]
  stats::setNames(rows$value, rows$unit)
}

## the heights of the bars of a plane, one per bar
bar_heights <- function(bars) {
  as.vector(tapply(bars$y, bars$group, function(y) max(y) - min(y)))
}

## a naive summary per unit, NA for the empty units
naive_units <- function(map, values, summary) {
  units <- factor(map$unit, levels = seq_len(map$model$grid$size))
  vapply(split(seq_along(values), units), function(rows) {
    if (length(rows) == 0L) NA_real_ else summary(rows)
  }, numeric(1), USE.NAMES = FALSE)
}

test_that("planes show prototypes and summaries per unit (#153)", {
  skip_if_not_installed("ggplot2")
  map <- planes_map()
  iris <- datasets::iris
  expect_true(any(tabulate(map$unit, map$model$grid$size) == 0L))
  # width is not a training variable, unlike Sepal.Width
  frame <- data.frame(iris, width = iris$Sepal.Width)
  data <- ggplot2::fortify(map,
    type = "components", data = frame,
    planes = ~ Petal.Length + width + log(width) + median(Sepal.Width) +
      n()
  )
  expect_identical(
    levels(data$variable),
    c("Petal.Length", "width", "log(width)", "median(Sepal.Width)", "n()")
  )
  expect_true(all(data$kind == "value"))
  units <- seq_len(map$model$grid$size)
  # a training variable: its prototypes
  expect_equal(
    unname(plane_of(data, "Petal.Length")[as.character(units)]),
    unname(map$prototypes[, "Petal.Length"])
  )
  # other variables: summaries of the observations of each unit
  width <- iris$Sepal.Width
  check_plane <- function(label, expected) {
    values <- plane_of(data, label)
    expect_equal(unname(values), expected[as.integer(names(values))])
  }
  check_plane("width", naive_units(map, width, function(r) {
    mean(width[r])
  }))
  check_plane("log(width)", naive_units(map, width, function(r) {
    mean(log(width[r]))
  }))
  check_plane("median(Sepal.Width)", naive_units(map, width, function(r) {
    stats::median(width[r])
  }))
  check_plane("n()", naive_units(map, width, length))
  # every unit is drawn, the empty ones without value
  expect_setequal(data$unit, units)
  empty <- which(tabulate(map$unit, length(units)) == 0L)
  expect_true(all(is.na(data$value[data$unit %in% empty &
    data$variable == "n()"])))
  # the relative values are rescaled plane by plane
  relative <- data$relative[data$variable == "n()"]
  expect_equal(range(relative, na.rm = TRUE), c(0, 1))
  # a numerical plot, as without planes
  plot <- ggplot2::autoplot(map,
    type = "components", data = iris, planes = ~ Petal.Length + n()
  )
  expect_s3_class(plot, "ggplot")
  expect_false(inherits(plot, "patchwork"))
})

test_that("the summaries of the planes use the weights of the map (#153)", {
  skip_if_not_installed("ggplot2")
  weights <- rep(c(1, 2, 3), 50)
  map <- withr::with_seed(1, fit(
    som_model(som_grid(6, 5, topology = "hexagonal")),
    scale(datasets::iris[1:4]),
    weights = weights
  ))
  width <- datasets::iris$Sepal.Width
  frame <- data.frame(datasets::iris, width = width)
  data <- ggplot2::fortify(map,
    type = "components", data = frame,
    planes = ~ width + weighted.mean(width, .weights) + n() +
      counts(Species)
  )
  expected <- naive_units(map, width, function(r) {
    sum(weights[r] * width[r]) / sum(weights[r])
  })
  for (label in c("width", "weighted.mean(width, .weights)")) {
    values <- plane_of(data, label)
    expect_equal(unname(values), expected[as.integer(names(values))])
  }
  totals <- naive_units(map, width, function(r) sum(weights[r]))
  values <- plane_of(data, "n()")
  expect_equal(unname(values), totals[as.integer(names(values))])
  setosa <- naive_units(map, width, function(r) {
    sum(weights[r][datasets::iris$Species[r] == "setosa"])
  })
  values <- plane_of(data, "Species: setosa")
  expect_equal(unname(values), setosa[as.integer(names(values))])
})

test_that("planes summarise the levels of factors (#153)", {
  skip_if_not_installed("ggplot2")
  map <- planes_map()
  grid <- map$model$grid
  species <- datasets::iris$Species
  # missing levels are not counted
  species[c(1, 60)] <- NA
  frame <- data.frame(species = species)
  table <- table(factor(map$unit, levels = seq_len(grid$size)), species)
  totals <- rowSums(table)
  empty <- totals == 0
  data <- ggplot2::fortify(map,
    type = "components", data = frame,
    planes = ~ main(species) + props(species) + counts(species) +
      bars(species)
  )
  # the main level, its cell shrunk to the proportion of the level
  main <- data[data$variable == "main(species)", ]
  expect_true(all(main$kind == "main"))
  first <- main[!duplicated(main$unit), ]
  expected <- colnames(table)[max.col(table, ties.method = "first")]
  expect_identical(first$level, expected[first$unit])
  proportion <- apply(table, 1, max) / totals
  expect_equal(first$value, unname(proportion[first$unit]))
  expect_setequal(first$unit, which(!empty))
  shrunk <- grid_cells(grid, scale = sqrt(ifelse(empty, NA, proportion)))
  expect_equal(main[c("unit", "x", "y")], shrunk, ignore_attr = TRUE)
  # one plane per level, its proportion or its count
  for (level in levels(species)) {
    label <- paste0("species: ", level)
    rows <- data[data$variable == label & data$kind == "value", ]
    expect_identical(nrow(rows), 2L * nrow(grid_cells(grid)))
    props <- rows[seq_len(nrow(grid_cells(grid))), ]
    counts <- rows[-seq_len(nrow(grid_cells(grid))), ]
    expected <- table[, level] / totals
    expected[empty] <- NA
    expect_equal(props$value, unname(expected[props$unit]))
    expected <- table[, level]
    expected[empty] <- NA
    expect_equal(counts$value, unname(as.numeric(expected[counts$unit])))
  }
  # the bars of the counts, four corners each
  bars <- data[data$variable == "bars(species)", ]
  expect_true(all(bars$kind == "bars"))
  corners <- bars[!duplicated(bars$group), ]
  expect_identical(nrow(bars), 4L * nrow(corners))
  expect_identical(nrow(corners), sum(table > 0))
  cells <- cbind(corners$unit, match(corners$level, colnames(table)))
  expect_equal(corners$value, as.numeric(table[cells]))
  # the heights of the bars proportional to the counts, from 0
  heights <- bar_heights(bars)
  expect_equal(
    unname(heights) / max(heights), corners$value / max(corners$value)
  )
  # every level keeps its key, even when no unit has it as main level
  rare <- factor(rep("a", 150), levels = c("a", "b"))
  plot <- ggplot2::autoplot(map,
    type = "components", data = data.frame(rare), planes = ~ main(rare)
  )
  expect_identical(ggplot2::get_guide_data(plot, "fill")$.label, c("a", "b"))
  # a single plane is a plot, whose legend a figure can collect
  expect_false(inherits(plot, "patchwork"))
  # a factor given by itself: its bars up to six levels, or as form says
  data <- ggplot2::fortify(map,
    type = "components", data = frame, planes = ~species
  )
  expect_true(all(data$kind == "bars"))
  data <- ggplot2::fortify(map,
    type = "components", data = frame, planes = ~species, form = "main"
  )
  expect_true(all(data$kind == "main"))
  # its main level beyond six levels
  frame$length <- cut(datasets::iris$Sepal.Length, 7)
  data <- ggplot2::fortify(map,
    type = "components", data = frame, planes = ~length
  )
  expect_true(all(data$kind == "main"))
  # characters and logicals are levels
  frame$long <- datasets::iris$Petal.Length > 4
  data <- ggplot2::fortify(map,
    type = "components", data = frame, planes = ~ props(long)
  )
  expect_identical(
    levels(data$variable), c("long: FALSE", "long: TRUE")
  )
})

test_that("planes can rebalance the levels of factors (#157)", {
  skip_if_not_installed("ggplot2")
  map <- planes_map()
  grid <- map$model$grid
  # two levels of 50 and 100 flowers, and weights
  group <- ifelse(datasets::iris$Species == "setosa", "setosa", "other")
  frame <- data.frame(group = group)
  table <- table(factor(map$unit, levels = seq_len(grid$size)), group)
  totals <- colSums(table)
  balanced <- sweep(unclass(table), 2L, mean(totals) / totals, "*")
  empty <- rowSums(table) == 0
  data <- ggplot2::fortify(map,
    type = "components", data = frame,
    planes = ~ main(group, balanced = TRUE) + counts(group, TRUE) +
      bars(group, balanced = TRUE)
  )
  main <- data[data$variable == "main(group, balanced = TRUE)", ]
  first <- main[!duplicated(main$unit), ]
  expected <- colnames(table)[max.col(balanced, ties.method = "first")]
  expect_identical(first$level, expected[first$unit])
  expect_equal(
    first$value,
    unname((apply(balanced, 1, max) / rowSums(balanced))[first$unit])
  )
  # the counts of the levels as if they weighed the same
  for (level in colnames(table)) {
    counts <- plane_of(data, paste0("group: ", level, " (balanced)"))
    expected <- balanced[, level]
    expected[empty] <- NA
    expect_equal(unname(counts), unname(expected[as.integer(names(counts))]))
    expect_equal(sum(counts, na.rm = TRUE), 75)
  }
  bars <- data[data$variable == "bars(group, balanced = TRUE)", ]
  corners <- bars[!duplicated(bars$group), ]
  cells <- cbind(corners$unit, match(corners$level, colnames(table)))
  expect_equal(corners$value, unname(balanced[cells]))
  # levels of equal totals are unchanged
  species <- data.frame(species = datasets::iris$Species)
  expect_identical(
    ggplot2::fortify(map,
      type = "components", data = species,
      planes = ~ main(species, balanced = TRUE)
    )[c("unit", "level", "value")],
    ggplot2::fortify(map,
      type = "components", data = species, planes = ~ main(species)
    )[c("unit", "level", "value")]
  )
  # the option is evaluated in the environment of the formula
  option <- TRUE
  expect_identical(
    ggplot2::fortify(map,
      type = "components", data = frame, planes = ~ main(group, option)
    )$level,
    main$level
  )
})

test_that("planes draw several kinds with patchwork (#153)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  map <- planes_map()
  iris <- datasets::iris
  groups <- super_cluster(map, k = 3)$cluster
  plot <- ggplot2::autoplot(map,
    type = "components", data = iris,
    planes = ~ Petal.Length + main(Species) + n() + bars(Species),
    borders = groups, common_scale = TRUE
  )
  expect_s3_class(plot, "patchwork")
  expect_length(plot, 4L)
  # the borders over every plane
  for (k in 1:4) {
    geoms <- vapply(plot[[k]]$layers, function(layer) {
      class(layer$geom)[1]
    }, "", USE.NAMES = FALSE)
    expect_identical(geoms[length(geoms)], "GeomSegment")
  }
  # the numerical planes share their scale
  limits <- function(plot) {
    built <- ggplot2::ggplot_build(plot)
    built$plot$scales$get_scales("fill")$get_limits()
  }
  expect_equal(limits(plot[[1]]), limits(plot[[3]]))
  # the observations over every plane, the numerical ones in grey
  plot <- ggplot2::autoplot(map,
    type = "components", data = iris,
    planes = ~ Petal.Length + main(Species), values = iris$Species
  )
  for (k in 1:2) {
    layers <- plot[[k]]$layers
    expect_s3_class(layers[[length(layers)]]$geom, "GeomPoint")
  }
  fills <- ggplot2::layer_data(plot[[1]], 1)$fill
  rgb <- grDevices::col2rgb(fills)
  expect_true(all(rgb[1, ] == rgb[2, ] & rgb[2, ] == rgb[3, ]))
  # the numerical planes reordered by correlation in their places
  data <- ggplot2::fortify(map,
    type = "components", data = iris, order = "correlation",
    planes = ~ Sepal.Width + main(Species) + Petal.Length + Sepal.Length
  )
  values <- map$prototypes[, c("Sepal.Width", "Petal.Length", "Sepal.Length")]
  expected <- colnames(values)[correlation_order(values)]
  expect_identical(
    levels(data$variable),
    c(expected[1], "main(Species)", expected[2:3])
  )
  skip_if_not_installed("vdiffr")
  vdiffr::expect_doppelganger(
    "planes of several kinds",
    ggplot2::autoplot(map,
      type = "components", data = iris,
      planes = ~ Petal.Length + median(Sepal.Width) + main(Species) +
        bars(Species),
      borders = groups
    )
  )
})

test_that("planes take the variables of the training data (#153)", {
  skip_if_not_installed("ggplot2")
  # the training data in their units, the factors of the formula decoded
  map <- withr::with_seed(1, fit(
    som_model(som_grid(5, 4), scaling = "unit_variance"),
    datasets::iris,
    formula = ~ Sepal.Length + Sepal.Width + Species
  ))
  data <- ggplot2::fortify(map,
    type = "components",
    planes = ~ mean(Sepal.Length) + Species + main(Species)
  )
  values <- plane_of(data, "mean(Sepal.Length)")
  expected <- naive_units(map, datasets::iris$Sepal.Length, function(r) {
    mean(datasets::iris$Sepal.Length[r])
  })
  expect_equal(unname(values), expected[as.integer(names(values))])
  # a factor of the formula: the bars of its prototypes
  expect_identical(
    levels(data$variable), c("mean(Sepal.Length)", "Species", "main(Species)")
  )
  expect_true(all(data$kind[data$variable == "Species"] == "bars"))
  # an indicator of a level: its column of the prototypes
  data <- ggplot2::fortify(map,
    type = "components", planes = ~Species_setosa
  )
  expect_equal(
    plane_of(data, "Species_setosa")[as.character(1:20)],
    map$prototypes[, "Species_setosa"],
    ignore_attr = TRUE
  )
  # a relational map, with the variables given
  relational <- withr::with_seed(1, fit(
    som_model(som_grid(4, 3)), dist(scale(datasets::iris[1:4]))
  ))
  data <- ggplot2::fortify(relational,
    type = "components", data = datasets::iris,
    planes = ~ Petal.Length + main(Species)
  )
  values <- plane_of(data, "Petal.Length")
  expected <- naive_units(
    relational, datasets::iris$Petal.Length,
    function(r) mean(datasets::iris$Petal.Length[r])
  )
  expect_equal(unname(values), expected[as.integer(names(values))])
})

test_that("planes check their formula and their data (#153)", {
  skip_if_not_installed("ggplot2")
  map <- planes_map()
  iris <- datasets::iris
  components <- function(...) {
    ggplot2::fortify(map, type = "components", data = iris, ...)
  }
  expect_snapshot(error = TRUE, {
    components(planes = "Petal.Length")
    components(planes = y ~ Petal.Length)
    components(planes = ~ log(main(Species)))
    components(planes = ~ range(Sepal.Width))
    components(planes = ~ as.character(Species[1]))
    components(planes = ~ Sepal.Width[1:3])
    components(planes = ~ props(Species[1:3]))
    components(planes = ~ main(Species, weighted = TRUE))
    components(planes = ~ main())
    components(planes = ~ props(Species, balanced = NA))
    components(planes = ~ mean(unknown))
    components(planes = ~Petal.Length, variables = "Petal.Length")
    ggplot2::fortify(map, type = "components", data = iris)
    ggplot2::fortify(map,
      type = "components", data = iris[1:10, ], planes = ~ n()
    )
  })
  expect_error(
    components(planes = ~ range(Sepal.Width)),
    class = "yasomi_error_dimension"
  )
  # parentheses group terms, not planes
  data <- components(planes = ~ (Petal.Length + (n())))
  expect_identical(levels(data$variable), c("Petal.Length", "n()"))
  # the data of a relational map must be given
  relational <- withr::with_seed(1, fit(
    som_model(som_grid(4, 3)), dist(scale(iris[1:4]))
  ))
  expect_error(
    ggplot2::fortify(relational, type = "components", planes = ~ n()),
    class = "yasomi_error_unsupported"
  )
  # the other displays ignore the planes
  expect_warning(
    ggplot2::autoplot(map, data = iris),
    class = "yasomi_warning_unused_argument"
  )
  expect_warning(
    ggplot2::fortify(map, type = "u_matrix", planes = ~Petal.Length),
    class = "yasomi_warning_unused_argument"
  )
})

test_that("maps fitted with factors have a plane per variable (#153)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  iris <- datasets::iris
  iris$length <- cut(iris$Sepal.Length, 7)
  map <- withr::with_seed(1, fit(
    som_model(som_grid(5, 4), scaling = "unit_variance"),
    iris,
    formula = ~ Petal.Length + Petal.Width + Species + length
  ))
  proportions <- tidy(map)
  data <- ggplot2::fortify(map, type = "components")
  expect_identical(
    levels(data$variable),
    c("Petal.Length", "Petal.Width", "Species", "length")
  )
  # numerical variables: their prototypes, as without factors
  expect_equal(
    plane_of(data, "Petal.Width")[as.character(1:20)],
    map$prototypes[, "Petal.Width"],
    ignore_attr = TRUE
  )
  # a factor of three levels: bars of the proportions of its levels in the
  # prototypes, on a scale from 0 to 1
  species <- paste0("Species_", levels(iris$Species))
  bars <- data[data$variable == "Species", ]
  expect_true(all(bars$kind == "bars"))
  corners <- bars[!duplicated(bars$group), ]
  expected <- as.matrix(proportions[species])
  cells <- cbind(corners$unit, match(corners$level, levels(iris$Species)))
  expect_equal(corners$value, unname(expected[cells]))
  heights <- bar_heights(bars)
  top <- 2 * glyph_half_height(map$model$grid$topology)
  expect_equal(unname(heights), corners$value * top)
  # a factor of seven levels: its main level, the cell sized by its share
  main <- data[data$variable == "length", ]
  expect_true(all(main$kind == "main"))
  first <- main[!duplicated(main$unit), ]
  expected <- as.matrix(proportions[paste0("length_", levels(iris$length))])
  largest <- max.col(expected, ties.method = "first")
  expect_identical(first$level, levels(iris$length)[largest][first$unit])
  expect_equal(first$value, unname(apply(expected, 1, max))[first$unit])
  expect_setequal(first$unit, 1:20)
  # the planes of the levels
  data <- ggplot2::fortify(map,
    type = "components", variables = "Species", form = "props"
  )
  expect_identical(
    levels(data$variable), paste0("Species: ", levels(iris$Species))
  )
  values <- plane_of(data, "Species: virginica")[as.character(1:20)]
  expect_equal(unname(values), proportions$Species_virginica)
  # the variables by name or index, the numerical ones in a facet plot
  data <- ggplot2::fortify(map, type = "components", variables = c(4, 1))
  expect_identical(levels(data$variable), c("length", "Petal.Length"))
  plot <- ggplot2::autoplot(map, type = "components", variables = 1:2)
  expect_false(inherits(plot, "patchwork"))
  expect_snapshot(
    ggplot2::fortify(map, type = "components", variables = "Species_setosa"),
    error = TRUE
  )
  # a variable of several columns: one plane per column
  poly_map <- withr::with_seed(1, fit(
    som_model(som_grid(3, 2)), datasets::iris,
    formula = ~ poly(Petal.Length, 2) + Species
  ))
  data <- ggplot2::fortify(poly_map, type = "components", variables = 1)
  expect_identical(
    levels(data$variable), colnames(poly_map$prototypes)[1:2]
  )
  # one plot per plane otherwise, with the borders
  groups <- super_cluster(map, k = 3)$cluster
  plot <- ggplot2::autoplot(map, type = "components", borders = groups)
  expect_s3_class(plot, "patchwork")
  expect_length(plot, 4L)
  skip_if_not_installed("vdiffr")
  vdiffr::expect_doppelganger("planes of a map fitted with factors", plot)
})

test_that("the planes of a factor clip the prototypes to [0, 1] (#153)", {
  skip_if_not_installed("ggplot2")
  map <- withr::with_seed(1, fit(
    som_model(som_grid(3, 2), factors = "raw"),
    datasets::iris,
    formula = ~ Petal.Length + Species
  ))
  # a prototype out of the simplex
  species <- paste0("Species_", levels(datasets::iris$Species))
  map$prototypes[1, species] <- c(1.2, -0.1, -0.1)
  data <- ggplot2::fortify(map, type = "components", variables = "Species")
  bars <- data[data$unit == 1, ]
  heights <- bar_heights(bars)
  top <- 2 * glyph_half_height(map$model$grid$topology)
  expect_equal(unname(heights), top)
  data <- ggplot2::fortify(map,
    type = "components", variables = "Species", form = "main"
  )
  first <- data[data$unit == 1, ][1, ]
  expect_identical(first$level, "setosa")
  expect_equal(first$value, 1)
})

test_that("the displays of super-clusters take the planes (#153)", {
  skip_if_not_installed("ggplot2")
  map <- planes_map()
  clusters <- super_cluster(map, k = 3)
  iris <- datasets::iris
  # the planes of the map, `data` being the second argument of fortify()
  data <- ggplot2::fortify(clusters,
    type = "components", planes = ~ mean(Sepal.Width), data = iris
  )
  expect_identical(
    data,
    ggplot2::fortify(map,
      type = "components", planes = ~ mean(Sepal.Width), data = iris
    )
  )
  # with the borders of the super-clusters
  plot <- ggplot2::autoplot(clusters,
    type = "components", planes = ~ mean(Sepal.Width), data = iris
  )
  expect_s3_class(plot, "ggplot")
  expect_length(plot$layers, 2L)
})
