# The observations of a GTM belong to its units and to their super-clusters
# with probabilities (#230): the descriptions, the associations and the
# super-clusters against naive versions written here.

#' Indicators of the groups of the observations
#' @noRd
group_indicators <- function(group, levels) {
  indicators <- outer(group, levels, "==") * 1
  indicators[is.na(indicators)] <- 0
  indicators
}

#' Descriptions of a variable in groups with probabilities, group by group
#' @noRd
naive_description <- function(x, memberships, weights) {
  observed <- !is.na(x)
  n <- sum(weights[observed])
  overall <- sum((weights * x)[observed]) / n
  variance <- sum((weights * (x - overall)^2)[observed]) / n
  rows <- lapply(seq_len(ncol(memberships)), function(g) {
    p <- (weights * memberships[, g])[observed]
    size <- sum(p)
    mean <- sum(p * x[observed]) / size
    spread <- sum(p * (x[observed] - mean)^2) / size
    test <- (mean - overall) / sqrt(variance / size * (n - size) / (n - 1))
    data.frame(
      mean = mean, deviation = (mean - overall) / sqrt(variance),
      test_value = test, dispersion = sqrt(spread / variance)
    )
  })
  do.call(rbind, rows)
}

#' Correlation ratio with probabilities, from the sums of squares within
#' the groups
#' @noRd
naive_ratio <- function(x, memberships, weights) {
  observed <- !is.na(x)
  x <- x[observed]
  w <- weights[observed]
  memberships <- memberships[observed, , drop = FALSE]
  total <- sum(w * (x - sum(w * x) / sum(w))^2)
  within <- sum(vapply(seq_len(ncol(memberships)), function(g) {
    p <- w * memberships[, g]
    if (sum(p) > 0) sum(p * (x - sum(p * x) / sum(p))^2) else 0
  }, double(1)))
  1 - within / total
}

#' Cramér's V of the table of the sums of the probabilities
#' @noRd
naive_cramer <- function(x, memberships, weights) {
  observed <- !is.na(x)
  table <- crossprod(
    (weights * memberships)[observed, , drop = FALSE],
    group_indicators(as.character(x[observed]), levels(x))
  )
  table <- table[rowSums(table) > 0, colSums(table) > 0, drop = FALSE]
  expected <- outer(rowSums(table), colSums(table)) / sum(table)
  chi2 <- sum((table - expected)^2 / expected)
  sqrt(chi2 / (sum(table) * (min(dim(table)) - 1)))
}

#' A GTM of the iris flowers, with variables to describe it
#' @noRd
groups_gtm <- function(..., keep_data = TRUE) {
  x <- scale(as.matrix(iris[1:4]))
  map <- without_coarse_warning(fit(
    gtm_model(som_grid(8, 6, topology = "hexagonal"), ...), x,
    keep_data = keep_data
  ))
  withr::local_seed(230)
  others <- data.frame(
    noise = rnorm(150), species = iris$Species,
    letter = factor(sample(letters[1:3], 150, replace = TRUE))
  )
  others$noise[c(4, 80)] <- NA
  others$letter[c(9, 120, 121)] <- NA
  list(map = map, x = x, others = others)
}

test_that("groups with probabilities 0 and 1 are described as groups", {
  withr::local_seed(1)
  n <- 60
  x <- rnorm(n)
  x[c(3, 17)] <- NA
  group <- sample(c(2, 5, 9), n, replace = TRUE)
  weights <- runif(n, 0.5, 2)
  levels <- c(2, 5, 9)
  memberships <- group_indicators(group, levels)
  hard <- describe_variable(x, group, weights)
  soft <- describe_memberships(x, memberships, levels, weights)
  expect_equal(soft, hard)
  # a group without observed value has no row
  x[group == 5] <- NA
  expect_equal(
    describe_memberships(x, memberships, levels, weights),
    describe_variable(x, group, weights)
  )
  # a constant variable
  constant <- describe_memberships(rep(1, n), memberships, levels, weights)
  expect_identical(constant$test_value, rep(0, 3))
  expect_identical(constant$deviation, rep(0, 3))
  expect_true(all(is.na(constant$dispersion)))
})

test_that("the associations with probabilities 0 and 1 are those of groups", {
  withr::local_seed(2)
  n <- 80
  x <- rnorm(n)
  x[c(5, 6)] <- NA
  f <- factor(sample(c("a", "b", "c", "d"), n, replace = TRUE))
  f[c(11, 40)] <- NA
  f[f == "d"] <- NA
  group <- sample(1:5, n, replace = TRUE)
  weights <- runif(n, 0.5, 2)
  memberships <- group_indicators(group, 1:5)
  orders <- cbind(seq_len(n), replicate(6, sample.int(n)))
  ratios <- membership_association(x, memberships, weights, orders)
  cramers <- membership_association(f, memberships, weights, orders)
  for (p in seq_len(ncol(orders))) {
    # each observation gets the values and the weight of another one
    moved <- orders[, p]
    observed <- !is.na(x[moved])
    expect_equal(
      ratios[p],
      correlation_ratio(
        x[moved][observed], group[observed], weights[moved][observed]
      )
    )
    observed <- !is.na(f[moved])
    expect_equal(
      cramers[p],
      cramer_v(f[moved][observed], group[observed], weights[moved][observed])
    )
  }
  # constant variables, a single level, a single group
  expect_identical(
    membership_association(rep(1, n), memberships, weights, orders),
    rep(0, 7)
  )
  single <- factor(rep("a", n))
  expect_identical(
    membership_association(single, memberships, weights, orders), rep(0, 7)
  )
  expect_identical(
    membership_association(
      f, matrix(1, n, 1), weights, orders
    ),
    rep(0, 7)
  )
  # the permutations are handled by blocks
  expect_identical(lengths(permutation_blocks(10, 5)), c(`1` = 5L))
  blocks <- permutation_blocks(1500000, 5)
  expect_identical(unname(unlist(blocks)), 1:5)
  expect_length(blocks, 5)
})

test_that("the super-clusters of a GTM have probabilities", {
  d <- groups_gtm()
  clusters <- super_cluster(d$map, k = 3)
  r <- responsibilities(d$map)
  probabilities <- responsibilities(clusters)
  expected <- vapply(1:3, function(g) {
    rowSums(r[, clusters$cluster == g, drop = FALSE])
  }, double(150))
  expect_equal(probabilities, expected, ignore_attr = TRUE)
  expect_identical(colnames(probabilities), c("1", "2", "3"))
  expect_identical(rownames(probabilities), rownames(r))
  expect_equal(rowSums(probabilities), rep(1, 150), ignore_attr = TRUE)
  # new observations
  new <- d$x[c(1, 51, 101, 120), ] + 0.1
  expect_equal(
    responsibilities(clusters, new),
    responsibilities(d$map, new) %*% group_indicators(clusters$cluster, 1:3),
    ignore_attr = TRUE
  )
  predicted <- predict(clusters, new)
  new_probabilities <- responsibilities(clusters, new)
  expect_identical(predicted$.super_cluster, max.col(new_probabilities))
  expect_equal(predicted$.probability, apply(new_probabilities, 1, max))
  expect_equal(
    predicted[c(".unit", ".x", ".y")],
    predict(d$map, new)[c(".unit", ".x", ".y")]
  )
  expect_named(
    predict(clusters, new, second_unit = TRUE),
    c(
      ".unit", ".distance", ".second_unit", ".x", ".y", ".log_likelihood",
      ".super_cluster", ".probability"
    )
  )
  # the super-cluster of an observation is its most probable one
  labels <- max.col(probabilities, ties.method = "first")
  expect_identical(super_cluster_labels(clusters), labels)
  expect_identical(
    summary(clusters)$clusters$observations, tabulate(labels, 3)
  )
  groups <- observation_groups(d$map, clusters, rlang::current_env())
  expect_identical(groups$group, labels)
  expect_equal(groups$memberships, probabilities)
  # a self-organising map keeps the super-clusters of its units
  som <- fit(som_model(som_grid(5, 4)), d$x)
  som_clusters <- super_cluster(som, k = 3)
  expect_identical(
    super_cluster_labels(som_clusters), som_clusters$cluster[som$unit]
  )
  expect_named(
    predict(som_clusters, new), c(".unit", ".distance", ".super_cluster")
  )
  expect_null(
    observation_groups(som, som_clusters, rlang::current_env())$memberships
  )
  expect_error(responsibilities(som_clusters), "must be a fitted GTM")
  expect_error(responsibilities(super_cluster(d$map)), "not cut")
})

test_that("the most probable super-cluster is not always that of the unit", {
  # the most probable unit of the first observation is a super-cluster on
  # its own, and holds less than half of its probability
  d <- groups_gtm()
  map <- d$map
  r <- responsibilities(map)
  alone <- rep("others", ncol(r))
  alone[map$unit[1]] <- "alone"
  clusters <- super_cluster(map, clusters = alone)
  own <- clusters$cluster[map$unit[1]]
  expect_lt(r[1, map$unit[1]], 0.5)
  expect_false(super_cluster_labels(clusters)[1] == own)
  first <- predict(clusters, d$x[1, , drop = FALSE])
  expect_false(first$.super_cluster == own)
  expect_equal(first$.probability, 1 - r[1, map$unit[1]], ignore_attr = TRUE)
})

test_that("the groups of a GTM are described with their probabilities", {
  d <- groups_gtm()
  map <- d$map
  clusters <- super_cluster(map, k = 4)
  probabilities <- responsibilities(clusters)
  weights <- rep(c(1, 2, 0.5), 50)
  for (w in list(NULL, weights)) {
    description <- describe_units(map, d$others, clusters, weights = w)
    w <- w %||% rep(1, 150)
    expect_equal(
      description$size[match(1:4, description$group)],
      colSums(w * probabilities),
      ignore_attr = TRUE
    )
    noise <- description[description$variable == "noise", ]
    noise <- noise[order(noise$group), ]
    expected <- naive_description(d$others$noise, probabilities, w)
    expect_equal(noise$mean, expected$mean)
    expect_equal(noise$deviation, expected$deviation)
    expect_equal(noise$test_value, expected$test_value)
    expect_equal(noise$dispersion, expected$dispersion)
    setosa <- description[which(description$level == "setosa"), ]
    setosa <- setosa[order(setosa$group), ]
    expected <- naive_description(
      as.numeric(d$others$species == "setosa"), probabilities, w
    )
    expect_equal(setosa$mean, expected$mean)
    expect_equal(setosa$test_value, expected$test_value)
    expect_true(all(is.na(setosa$dispersion)))
  }
  expect_identical(attr(description, "group_name"), "super-cluster")
  # the training variables
  ones <- rep(1, 150)
  trained <- describe_units(map, clusters = clusters)
  width <- trained[trained$variable == "Petal.Width", ]
  width <- width[order(width$group), ]
  expect_equal(
    width$mean,
    naive_description(d$x[, "Petal.Width"], probabilities, ones)$mean
  )
  # every unit of positive probability is a group
  r <- responsibilities(map)
  units <- describe_units(map, d$others["noise"])
  expect_identical(units$group, as.numeric(which(colSums(r) > 0)))
  expect_equal(units$size, colSums(r)[units$group], ignore_attr = TRUE)
  expect_equal(
    units$test_value,
    naive_description(d$others$noise, r[, units$group], rep(1, 150))$
      test_value
  )
  # clusters given as a vector, some units in no group
  given <- clusters$cluster
  given[given == 4] <- NA
  partial <- describe_units(map, d$others["noise"], given)
  expect_identical(sort(unique(partial$group)), c(1, 2, 3))
  expect_equal(
    partial$mean[order(partial$group)],
    naive_description(d$others$noise, probabilities[, 1:3], rep(1, 150))$mean
  )
  # and as a factor
  named <- factor(c("a", "b", "c", "d")[clusters$cluster])
  by_name <- describe_units(map, d$others["noise"], named)
  expect_identical(sort(unique(by_name$group)), c("a", "b", "c", "d"))
  by_number <- describe_units(map, d$others["noise"], clusters)
  expect_equal(
    by_name$test_value[order(by_name$group)],
    by_number$test_value[order(by_number$group)]
  )
})

test_that("the association with a GTM uses its probabilities", {
  d <- groups_gtm()
  map <- d$map
  r <- responsibilities(map)
  clusters <- super_cluster(map, k = 3)
  probabilities <- responsibilities(clusters)
  weights <- rep(c(1, 2, 0.5), 50)
  association <- withr::with_seed(
    3, som_association(map, d$others, n_perm = 19)
  )
  expect_named(
    association, c("variable", "type", "association", "chance", "p_value")
  )
  ones <- rep(1, 150)
  expect_equal(association$association, c(
    naive_ratio(d$others$noise, r, ones),
    naive_cramer(d$others$species, r, ones),
    naive_cramer(d$others$letter, r, ones)
  ))
  # the permutations, drawn in the same order
  permuted <- withr::with_seed(3, {
    vapply(1:19, function(p) {
      moved <- sample.int(150)
      c(
        naive_ratio(d$others$noise[moved], r, ones),
        naive_cramer(d$others$species[moved], r, ones),
        naive_cramer(d$others$letter[moved], r, ones)
      )
    }, double(3))
  })
  expect_equal(association$chance, rowMeans(permuted))
  expect_equal(
    association$p_value,
    (1 + rowSums(permuted >= association$association - 1e-12)) / 20
  )
  expect_identical(association$p_value[2], 0.05)
  expect_gt(association$p_value[1], 0.05)
  # super-clusters and weights
  by_cluster <- withr::with_seed(
    3,
    som_association(map, d$others, clusters, n_perm = 9, weights = weights)
  )
  expect_equal(by_cluster$association, c(
    naive_ratio(d$others$noise, probabilities, weights),
    naive_cramer(d$others$species, probabilities, weights),
    naive_cramer(d$others$letter, probabilities, weights)
  ))
  # the probabilities lower the association of a variable unrelated to
  # the map with its many units
  hard <- group_indicators(map$unit, seq_len(ncol(r)))
  expect_lt(
    association$association[1],
    0.75 * naive_ratio(d$others$noise, hard, ones)
  )
})

test_that("a self-organising map is described by its units, as before", {
  x <- scale(as.matrix(iris[1:4]))
  map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), x)
  association <- withr::with_seed(
    4, som_association(map, iris["Species"], n_perm = 9)
  )
  expect_named(
    association, c("variable", "type", "association", "chance", "p_value")
  )
  permuted <- withr::with_seed(4, {
    vapply(1:9, function(p) {
      cramer_v(iris$Species, map$unit[sample.int(150)], rep(1, 150))
    }, double(1))
  })
  expect_equal(association$chance, mean(permuted))
  expect_lt(association$chance, association$association)
})

test_that("the probabilities of a GTM need its training data", {
  d <- groups_gtm(keep_data = FALSE)
  clusters <- super_cluster(d$map, k = 3)
  expect_error(
    describe_units(d$map, d$others, clusters),
    class = "yasomi_error_missing_data"
  )
  expect_error(
    som_association(d$map, d$others, n_perm = 9),
    "keep_data = TRUE",
    class = "yasomi_error_missing_data"
  )
  expect_error(
    responsibilities(clusters),
    class = "yasomi_error_missing_data"
  )
  # new observations do not need them
  expect_equal(
    rowSums(responsibilities(clusters, d$x[1:5, ])), rep(1, 5),
    ignore_attr = TRUE
  )
  # the units of the observations are kept: nothing else is needed without
  # super-clusters
  groups <- observation_groups(d$map, NULL, rlang::current_env())
  expect_identical(groups$group, seq_len(48)[d$map$unit])
  expect_null(groups$memberships)
})

test_that("the GTM of dissimilarities is described with its probabilities", {
  d <- groups_gtm()
  map <- without_negative_warning(without_coarse_warning(fit(
    gtm_model(som_grid(8, 6, topology = "hexagonal")), dist(d$x)
  )))
  clusters <- super_cluster(map, k = 3)
  probabilities <- responsibilities(clusters)
  expect_equal(rowSums(probabilities), rep(1, 150), ignore_attr = TRUE)
  description <- describe_units(map, d$others["noise"], clusters)
  expect_equal(
    description$mean[order(description$group)],
    naive_description(d$others$noise, probabilities, rep(1, 150))$mean
  )
})
