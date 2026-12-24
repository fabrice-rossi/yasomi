explain_data <- function() {
  X <- scale(as.matrix(iris[1:4]))
  X[c(3, 70), 2] <- NA
  weights <- withr::with_seed(5, stats::runif(150, 0.5, 2))
  map <- fit(som_model(som_grid(4, 3)), X, weights = weights)
  list(X = X, weights = weights, map = map)
}

# Naive test values of a numerical variable in groups of observations
naive_test_values <- function(x, group, w) {
  keep <- !is.na(x)
  x <- x[keep]
  group <- group[keep]
  w <- w[keep]
  n <- sum(w)
  overall <- sum(w * x) / n
  s2 <- sum(w * (x - overall)^2) / n
  groups <- sort(unique(group))
  t(vapply(groups, function(g) {
    in_g <- group == g
    n_g <- sum(w[in_g])
    mean_g <- sum(w[in_g] * x[in_g]) / n_g
    within <- sum(w[in_g] * (x[in_g] - mean_g)^2) / n_g
    test <- (mean_g - overall) / sqrt(s2 / n_g * (n - n_g) / (n - 1))
    c(group = g, mean = mean_g, test = test, dispersion = sqrt(within / s2))
  }, numeric(4)))
}

test_that("the units are described by test values (#66)", {
  d <- explain_data()
  description <- describe_units(d$map)
  expect_s3_class(description, "som_description")
  expect_named(description, c(
    "group", "size", "variable", "level", "mean", "overall", "deviation",
    "test_value", "p_value", "dispersion"
  ))
  expect_identical(attr(description, "group_name"), "unit")
  # in the original units of the data, missing values ignored
  original <- undo_scaling(d$X, NULL)
  for (variable in colnames(d$X)) {
    naive <- naive_test_values(original[, variable], d$map$unit, d$weights)
    rows <- description[description$variable == variable, ]
    rows <- rows[order(rows$group), ]
    expect_equal(rows$group, naive[, "group"])
    expect_equal(rows$mean, naive[, "mean"])
    expect_equal(rows$test_value, naive[, "test"])
    expect_equal(rows$dispersion, naive[, "dispersion"])
    # the difference to the overall mean, in overall standard deviations
    observed <- !is.na(original[, variable])
    x <- original[observed, variable]
    w <- d$weights[observed]
    overall <- sum(w * x) / sum(w)
    expect_equal(
      rows$deviation,
      unname(naive[, "mean"] - overall) / sqrt(sum(w * (x - overall)^2) / sum(w))
    )
    expect_equal(rows$p_value, 2 * pnorm(-abs(naive[, "test"])))
  }
  expect_equal(
    unique(description[c("group", "size")])$size,
    unname(c(tapply(d$weights, d$map$unit, sum)))
  )
  # sorted by group and decreasing test value
  expect_false(is.unsorted(description$group))
  for (group in unique(description$group)) {
    expect_false(is.unsorted(-description$test_value[description$group == group]))
  }
  # scaled maps are described in the original units
  raw <- as.matrix(iris[1:4])
  scaled <- fit(som_model(som_grid(4, 3), scaling = "unit_variance"), raw)
  plain <- fit(som_model(som_grid(4, 3)), scale(raw))
  expect_identical(scaled$unit, plain$unit)
  scaled_description <- describe_units(scaled)
  expect_equal(
    scaled_description$test_value, describe_units(plain)$test_value
  )
  expect_equal(
    scaled_description$overall[scaled_description$variable == "Sepal.Length"][1],
    mean(iris$Sepal.Length)
  )
})

test_that("super-clusters and categorical variables are described (#66)", {
  d <- explain_data()
  clusters <- super_cluster(d$map, k = 3)
  by_cluster <- describe_units(d$map, clusters = clusters)
  # the same description from the clusters of the units, which are then
  # called groups in the titles of the displays
  from_vector <- describe_units(d$map, clusters = clusters$cluster)
  expect_identical(attr(from_vector, "group_name"), "group")
  attr(from_vector, "group_name") <- attr(by_cluster, "group_name")
  expect_identical(by_cluster, from_vector)
  group <- clusters$cluster[d$map$unit]
  naive <- naive_test_values(d$X[, 1], group, d$weights)
  rows <- by_cluster[by_cluster$variable == "Sepal.Length", ]
  expect_equal(rows$test_value[order(rows$group)], naive[, "test"])
  # factor clusters keep the order of their levels, empty ones dropped
  labels <- factor(c("b", "a", "c")[clusters$cluster], levels = c("z", "c", "b", "a"))
  by_factor <- describe_units(d$map, clusters = labels)
  expect_identical(unique(by_factor$group), c("c", "b", "a"))
  # the levels of a categorical variable are described by indicators
  species <- describe_units(d$map, iris["Species"], clusters)
  expect_setequal(unique(species$level), levels(iris$Species))
  expect_true(all(is.na(species$dispersion)))
  setosa <- naive_test_values(as.numeric(iris$Species == "setosa"), group, d$weights)
  rows <- species[species$level == "setosa", ]
  expect_equal(rows$mean[order(rows$group)], setosa[, "mean"])
  expect_equal(rows$test_value[order(rows$group)], setosa[, "test"])
  # character and logical vectors, given weights, a constant variable
  vector <- describe_units(d$map, as.character(iris$Species), weights = rep(1, 150))
  expect_identical(unique(vector$variable), "variable")
  constant <- describe_units(d$map, data.frame(one = rep(1, 150), big = iris$Sepal.Width > 3))
  expect_true(all(constant$test_value[constant$variable == "one"] == 0))
  expect_true(all(is.na(constant$dispersion[constant$variable == "one"])))
  expect_setequal(
    unique(constant$level[constant$variable == "big"]), c("FALSE", "TRUE")
  )
  # unnamed variables
  unnamed <- fit(som_model(som_grid(3, 2)), unname(d$X))
  expect_identical(
    sort(unique(describe_units(unnamed)$variable)),
    paste0("V", 1:4)
  )
  # the maps of dissimilarities need variables
  relational <- fit(som_model(som_grid(3, 2)), dist(iris[1:40, 1:4]))
  expect_no_error(describe_units(relational, iris$Species[1:40]))
  expect_snapshot(describe_units(relational), error = TRUE)
  lean <- fit(som_model(som_grid(3, 2)), d$X, keep_data = FALSE)
  expect_error(describe_units(lean), class = "yasomi_error_missing_data")
  expect_snapshot(describe_units(d$map, iris[1:10, ]), error = TRUE)
  expect_snapshot(describe_units(d$map, clusters = 1:3), error = TRUE)
})

test_that("the importance of the variables is measured by permutation (#66)", {
  d <- explain_data()
  withr::local_seed(11)
  importance <- variable_importance(d$map, n_perm = 3)
  expect_s3_class(importance, "som_importance")
  expect_false(is.unsorted(-importance$changed))
  # the naive computation, with the same permutations
  withr::local_seed(11)
  reference <- predict(d$map, d$X)$.unit
  error <- quantisation_error(d$map, new_data = d$X, weights = d$weights)
  naive <- t(vapply(seq_len(4), function(j) {
    scores <- vapply(1:3, function(r) {
      permuted <- d$X
      permuted[, j] <- d$X[sample.int(150), j]
      unit <- predict(d$map, permuted)$.unit
      c(
        sum(d$weights * (unit != reference)) / sum(d$weights),
        quantisation_error(d$map, permuted, weights = d$weights) / error - 1
      )
    }, numeric(2))
    c(rowMeans(scores), apply(scores, 1, sd))
  }, numeric(4)))
  rownames(naive) <- colnames(d$X)
  naive <- naive[importance$variable, ]
  expect_equal(importance$changed, unname(naive[, 1]))
  expect_equal(importance$error_increase, unname(naive[, 2]))
  expect_equal(importance$changed_sd, unname(naive[, 3]))
  expect_equal(importance$error_increase_sd, unname(naive[, 4]))
  # new data, without names
  unnamed <- fit(som_model(som_grid(3, 2)), unname(d$X[, 1:2]))
  withr::local_seed(2)
  on_new <- variable_importance(unnamed, unname(d$X[1:50, 1:2]), n_perm = 2)
  expect_setequal(on_new$variable, c("V1", "V2"))
  # errors
  expect_error(
    variable_importance(fit(som_model(som_grid(3, 2)), dist(iris[1:20, 1:4]))),
    class = "yasomi_error_unsupported"
  )
  lean <- fit(som_model(som_grid(3, 2)), d$X, keep_data = FALSE)
  expect_error(variable_importance(lean), class = "yasomi_error_missing_data")
  expect_error(variable_importance(d$map, n_perm = 0))
})

test_that("the association of variables with the map is tested (#66)", {
  d <- explain_data()
  noise <- withr::with_seed(3, stats::rnorm(150))
  data <- data.frame(
    species = iris$Species, petal = iris$Petal.Length, noise = noise,
    constant = 1, single = factor(rep("a", 150))
  )
  data$petal[5] <- NA
  withr::local_seed(4)
  association <- som_association(d$map, data, n_perm = 99)
  expect_named(
    association, c("variable", "type", "association", "chance", "p_value")
  )
  # the mean association under the permutations
  expect_true(all(association$chance >= 0 & association$chance <= 1))
  expect_lt(association$chance[1], association$association[1])
  expect_identical(association$chance[4:5], c(0, 0))
  expect_identical(
    association$type,
    c("categorical", "numerical", "numerical", "numerical", "categorical")
  )
  # the correlation ratio and Cramér's V
  unit <- factor(d$map$unit)
  keep <- !is.na(data$petal)
  w <- d$weights[keep]
  petal <- data$petal[keep]
  fitted <- ave(w * petal, unit[keep], FUN = sum) /
    ave(w, unit[keep], FUN = sum)
  total <- sum(w * (petal - weighted.mean(petal, w))^2)
  expect_equal(
    association$association[2],
    sum(w * (fitted - weighted.mean(petal, w))^2) / total
  )
  table <- xtabs(d$weights ~ unit + iris$Species)
  chi2 <- suppressWarnings(chisq.test(table, correct = FALSE))$statistic
  expect_equal(
    association$association[1],
    unname(sqrt(chi2 / (sum(d$weights) * 2)))
  )
  expect_identical(association$association[4:5], c(0, 0))
  expect_identical(association$p_value[1:2], c(0.01, 0.01))
  expect_gt(association$p_value[3], 0.05)
  expect_identical(association$p_value[4:5], c(1, 1))
  # an unweighted map
  plain <- fit(som_model(som_grid(4, 3)), d$X)
  withr::local_seed(4)
  unweighted <- som_association(plain, data["noise"], n_perm = 9)
  expect_equal(
    unweighted$association,
    som_association(plain, data["noise"],
      weights = rep(2, 150), n_perm = 1
    )$association
  )
  # the super-clusters
  clusters <- super_cluster(d$map, k = 3)
  by_cluster <- som_association(d$map, data[1:2], clusters, n_perm = 9)
  expect_lt(by_cluster$association[2], association$association[2])
  expect_error(som_association(d$map, data, n_perm = -1))
})

#' The largest font sizes of blocks of labels, by bisection over all the
#' units
naive_block_scales <- function(pts, members, others, half, corners) {
  vapply(members, function(unit) {
    centre <- pts[unit, ]
    fits <- function(size) {
      inside <- all(centre - size * half >= corners[1, ]) &&
        all(centre + size * half <= corners[2, ])
      covered <- others &
        abs(pts[, 1] - centre[1]) < size * half[1] + 0.5 &
        abs(pts[, 2] - centre[2]) < size * half[2] + 0.5
      inside && !any(covered)
    }
    low <- 0
    high <- 100
    for (step in 1:60) {
      middle <- (low + high) / 2
      if (fits(middle)) low <- middle else high <- middle
    }
    low
  }, numeric(1))
}

test_that("the labels of a region fill its widest part", {
  for (topology in c("rectangular", "hexagonal")) {
    grid <- som_grid(12, 8, topology = topology)
    pts <- unname(grid$pts)
    # the four left columns and the top row, and the rest
    top <- abs(pts[, 2] - max(pts[, 2])) < 1e-8
    groups <- ifelse(pts[, 1] < 3.9 | top, 1L, 2L)
    corners <- rbind(apply(pts, 2, min) - 0.5, apply(pts, 2, max) + 0.5)
    for (g in 1:2) {
      members <- which(groups == g)
      for (half in list(c(0.3, 0.1), c(0.05, 0.4))) {
        expect_equal(
          block_scales(pts, members, groups != g, half, corners),
          naive_block_scales(pts, members, groups != g, half, corners),
          tolerance = 1e-8
        )
      }
    }
  }
  # on a wide map, the labels of the narrow region are smaller
  for (topology in c("rectangular", "hexagonal")) {
    grid <- som_grid(40, 20, topology = topology)
    pts <- unname(grid$pts)
    top <- abs(pts[, 2] - max(pts[, 2])) < 1e-8
    groups <- ifelse(pts[, 1] < 3.9 | top, 1L, 2L)
    labels <- c("+first", "+second", "-third", "+wide")
    placed <- region_labels(c(1, 1, 1, 2), labels, grid, groups)
    # the block of the first region is in its columns, not in its arm
    expect_true(all(pts[placed$unit[1:3], 1] < 3.9))
    expect_false(top[placed$unit[1]])
    expect_identical(placed$x[1:3], rep(pts[placed$unit[1], 1], 3))
    expect_equal(mean(placed$y[1:3]), pts[placed$unit[1], 2])
    expect_true(all(diff(placed$y[1:3]) < 0))
    expect_identical(placed$size[1:3], rep(placed$size[1], 3))
    # the larger region has larger labels
    expect_gt(placed$size[4], placed$size[1])
    expect_true(all(placed$size >= 1.5 & placed$size <= 3.5))
  }
  # a region without neighbours is bounded by the map only
  grid <- som_grid(3, 2)
  expect_equal(
    block_scales(grid$pts, 1:6, rep(FALSE, 6), c(1, 1), rbind(c(0, 0), c(3, 2))),
    pmin(
      grid$pts[, 1], 3 - grid$pts[, 1], grid$pts[, 2], 2 - grid$pts[, 2]
    )
  )
})

test_that("the descriptions are drawn (#66)", {
  skip_if_not_installed("ggplot2")
  d <- explain_data()
  description <- describe_units(d$map)
  labels <- ggplot2::fortify(description, n = 1, threshold = 3)
  expect_named(
    labels, c("group", "label", "sign", "test_value", "unit", "x", "y", "size")
  )
  expect_lte(max(table(labels$group)), 1)
  expect_true(all(abs(labels$test_value) >= 3))
  expect_identical(labels$unit, as.integer(labels$group))
  expect_identical(
    labels$label,
    paste0(
      ifelse(labels$test_value > 0, "+", "-"),
      description$variable[match(
        paste(labels$group, labels$test_value),
        paste(description$group, description$test_value)
      )]
    )
  )
  # the labels of a super-cluster are written in one of its units
  clusters <- super_cluster(d$map, k = 3)
  by_cluster <- describe_units(d$map, iris["Species"], clusters)
  cluster_labels <- ggplot2::fortify(by_cluster, n = 3)
  expect_true(all(grepl("^[+-]Species=", cluster_labels$label)))
  expect_identical(
    unname(clusters$cluster[cluster_labels$unit]),
    as.integer(cluster_labels$group)
  )
  expect_true(all(cluster_labels$size >= 1.5 & cluster_labels$size <= 3.5))
  heatmap <- ggplot2::fortify(by_cluster, type = "heatmap")
  expect_identical(
    levels(heatmap$label), rev(paste0("Species=", levels(iris$Species)))
  )
  expect_identical(levels(heatmap$group), c("1", "2", "3"))
  # the bars of the deviations, one panel per group
  expect_identical(attr(by_cluster, "group_name"), "super-cluster")
  bars <- ggplot2::fortify(by_cluster, type = "bars", threshold = 3)
  expect_identical(levels(bars$label), levels(heatmap$label))
  sizes <- unique(by_cluster[c("group", "size")])
  expect_identical(
    levels(bars$panel),
    sprintf(
      "super-cluster %d (%s)", sizes$group,
      vapply(sizes$size, format, character(1), digits = 3)
    )
  )
  expect_identical(as.integer(bars$panel), match(bars$group, sizes$group))
  expect_identical(bars$sign == "above", bars$deviation > 0)
  expect_identical(bars$marked, abs(bars$test_value) >= 3)
  expect_equal(bars$deviation, by_cluster$deviation)
  # the units
  expect_match(
    levels(ggplot2::fortify(description[
      description$group %in% 1:2,
    ], type = "bars")$panel),
    "^unit [12] \\("
  )
  # renamed variables
  renamed <- by_cluster
  renamed$variable <- "S"
  expect_identical(
    levels(ggplot2::fortify(renamed, type = "heatmap")$label),
    rev(unique(paste0("S=", renamed$level)))
  )
  # a subset of the rows is drawn, not a data frame without the map
  second <- description[description$group == 2, ]
  expect_identical(
    ggplot2::fortify(second, n = 1, threshold = 3)$label,
    labels$label[labels$group == 2]
  )
  stripped <- description
  attr(stripped, "grid") <- NULL
  expect_snapshot(ggplot2::autoplot(stripped), error = TRUE)
  importance <- withr::with_seed(1, variable_importance(d$map, n_perm = 2))
  bars <- ggplot2::fortify(importance, measure = "error_increase")
  expect_identical(bars$importance, importance$error_increase)
  skip_if_not_installed("vdiffr")
  vdiffr::expect_doppelganger("description units", ggplot2::autoplot(description))
  vdiffr::expect_doppelganger(
    "description clusters",
    ggplot2::autoplot(describe_units(d$map, clusters = clusters), n = 3)
  )
  vdiffr::expect_doppelganger(
    "description heatmap",
    ggplot2::autoplot(by_cluster, type = "heatmap")
  )
  vdiffr::expect_doppelganger(
    "description bars",
    ggplot2::autoplot(
      describe_units(d$map, clusters = clusters),
      type = "bars"
    )
  )
  vdiffr::expect_doppelganger("importance", ggplot2::autoplot(importance))
})
