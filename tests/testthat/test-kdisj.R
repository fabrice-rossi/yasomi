#' A survey of 40 individuals in two groups
#'
#' The small individuals are red or blue and mostly square or round, the
#' large ones green or yellow and mostly triangular or star-shaped; the
#' oval shape and the flag are shared.
#'
#' @returns A data frame of three characters and a logical, the individuals
#'   named `i1` to `i40`.
#' @noRd
kdisj_survey <- function() {
  i <- seq_len(40)
  small <- i <= 20
  data.frame(
    size = ifelse(small, "small", "large"),
    colour = ifelse(small,
      c("red", "blue")[i %% 2 + 1], c("green", "yellow")[i %% 2 + 1]
    ),
    shape = ifelse(small,
      c("square", "circle", "square", "oval")[i %% 4 + 1],
      c("triangle", "star", "triangle", "oval")[i %% 4 + 1]
    ),
    flag = i %% 3 == 0,
    row.names = paste0("i", i)
  )
}

#' The complete disjunctive table of a data frame, computed naively
#'
#' @param data a data frame of characters or logicals.
#' @returns The 0/1 matrix of the indicators, the levels of each variable
#'   sorted.
#' @noRd
naive_disjunctive <- function(data) {
  blocks <- lapply(names(data), function(name) {
    values <- as.character(data[[name]])
    levels <- sort(unique(values), method = "radix")
    indicators <- sapply(levels, function(level) as.double(values == level))
    colnames(indicators) <- paste0(name, "_", levels)
    indicators
  })
  do.call(cbind, blocks)
}

#' The extended vectors of KDISJ, computed naively
#'
#' @param data a data frame of characters or logicals.
#' @returns A list with the extended vectors `extended` (individuals, then
#'   levels), the corrected table `corrected`, the weights and the rarest
#'   levels of each individual.
#' @noRd
naive_kdisj_data <- function(data) {
  D <- naive_disjunctive(data)
  n <- nrow(D)
  m <- ncol(D)
  K <- ncol(data)
  b <- colSums(D)
  corrected <- D
  for (j in seq_len(m)) {
    corrected[, j] <- D[, j] / sqrt(K * b[j])
  }
  rarest <- list()
  extension <- matrix(0, n, n)
  for (i in seq_len(n)) {
    held <- which(D[i, ] == 1)
    rarest[[i]] <- held[b[held] == min(b[held])]
    for (j in rarest[[i]]) {
      extension[i, ] <- extension[i, ] + corrected[, j] / length(rarest[[i]])
    }
  }
  extended <- rbind(
    cbind(corrected, extension),
    cbind(matrix(NA, m, m), t(corrected))
  )
  list(
    extended = extended, corrected = corrected,
    weights = c(rep(1 / n, n), rep(1 / m, m)), rarest = rarest, n = n,
    m = m
  )
}

#' Assign the individuals and the levels on their own parts, naively
#'
#' @param prepared the list of `naive_kdisj_data()`.
#' @param prototypes the prototypes.
#' @returns A list with the unit of each individual and level, and the
#'   error, the mean of the weighted errors of the individuals and of the
#'   levels.
#' @noRd
naive_kdisj_assign <- function(prepared, prototypes) {
  n <- prepared$n
  m <- prepared$m
  total <- n + m
  distances <- matrix(0, total, nrow(prototypes))
  for (k in seq_len(total)) {
    part <- if (k <= n) seq_len(m) else m + seq_len(n)
    for (u in seq_len(nrow(prototypes))) {
      distances[k, u] <- sum(
        (prepared$extended[k, part] - prototypes[u, part])^2
      )
    }
  }
  unit <- apply(distances, 1, which.min)
  best <- distances[cbind(seq_len(total), unit)]
  w <- prepared$weights
  error <- (sum(w[1:n] * best[1:n]) + sum(w[-(1:n)] * best[-(1:n)])) / 2
  list(unit = unit, error = error)
}

#' Naive batch KDISJ (continuous annealing)
#'
#' @param model the SOM specification.
#' @param data a data frame of characters or logicals.
#' @returns A list with the extended vectors, the prototypes, the units and
#'   the errors.
#' @noRd
naive_kdisj <- function(model, data) {
  prepared <- naive_kdisj_data(data)
  n <- prepared$n
  m <- prepared$m
  w <- prepared$weights
  individuals <- prepared$extended[1:n, ]
  levels <- t(prepared$corrected)
  prototypes <- unname(compute_init(model$init, prepared$extended,
    model$grid, w,
    call = NULL
  )$prototypes)
  errors <- double(0)
  for (radius in model$radii) {
    a <- naive_kdisj_assign(prepared, prototypes)
    errors <- c(errors, a$error)
    h <- neighborhood(model$grid, radius, kernel_gaussian, normalised = FALSE)
    from_individuals <- h[, a$unit[1:n]] * rep(w[1:n], each = nrow(h))
    from_levels <- h[, a$unit[-(1:n)]] * rep(w[-(1:n)], each = nrow(h))
    first <- rowSums(from_individuals)
    second <- first + rowSums(from_levels)
    for (u in seq_len(nrow(prototypes))) {
      if (first[u] > model$algorithm$cut) {
        prototypes[u, 1:m] <- colSums(
          from_individuals[u, ] * individuals[, 1:m]
        ) / first[u]
      }
      if (second[u] > model$algorithm$cut) {
        prototypes[u, m + 1:n] <- (
          colSums(from_individuals[u, ] * individuals[, m + 1:n]) +
            colSums(from_levels[u, ] * levels)
        ) / second[u]
      }
    }
  }
  final <- naive_kdisj_assign(prepared, prototypes)
  list(
    extended = prepared$extended, prototypes = prototypes,
    unit = final$unit, errors = c(errors, final$error)
  )
}

#' Naive online KDISJ, with the draws of the compiled version
#'
#' @param model the SOM specification, with the online algorithm.
#' @param data a data frame of characters or logicals.
#' @returns The final prototypes.
#' @noRd
naive_online_kdisj <- function(model, data) {
  prepared <- naive_kdisj_data(data)
  n <- prepared$n
  m <- prepared$m
  grid <- model$grid
  prototypes <- unname(compute_init(model$init, prepared$extended, grid,
    prepared$weights,
    call = NULL
  )$prototypes)
  schedule <- online_schedule(
    model$algorithm, n + m, grid$size,
    length(model$radii)
  )
  is_row <- seq_len(schedule$iterations) %% 2 == 1
  presented <- integer(schedule$iterations)
  presented[is_row] <- sample.int(n, sum(is_row),
    replace = TRUE, prob = rep(1 / n, n)
  )
  presented[!is_row] <- sample.int(m, sum(!is_row),
    replace = TRUE, prob = rep(1 / m, m)
  )
  for (k in seq_along(model$radii)) {
    h <- neighborhood(grid, model$radii[k], kernel_gaussian,
      normalised = FALSE
    )
    for (t in which(schedule$block == k)) {
      i <- presented[t]
      if (is_row[t]) {
        tied <- prepared$rarest[[i]]
        level <- if (length(tied) > 1) tied[sample.int(length(tied), 1)] else tied
        x <- c(prepared$corrected[i, ], prepared$corrected[, level])
        part <- seq_len(m)
        updated <- seq_len(m + n)
      } else {
        x <- c(rep(NA, m), prepared$corrected[, i])
        part <- m + seq_len(n)
        updated <- part
      }
      distances <- vapply(seq_len(grid$size), function(u) {
        sum((x[part] - prototypes[u, part])^2)
      }, double(1))
      winner <- which.min(distances)
      for (u in seq_len(grid$size)) {
        if (h[winner, u] > model$algorithm$cut) {
          rate <- schedule$rates[t] * h[winner, u]
          prototypes[u, updated] <- prototypes[u, updated] +
            rate * (x[updated] - prototypes[u, updated])
        }
      }
    }
  }
  prototypes
}

test_that("a survey is described by its disjunctive table (#180)", {
  survey <- kdisj_survey()
  survey$size <- factor(survey$size, levels = c("tiny", "small", "large"))
  table <- disjunctive_table(survey)
  expect_s3_class(table, "disjunctive_table")
  # the levels of a factor in its order, without the unused ones; the
  # characters and logicals sorted
  expected <- naive_disjunctive(kdisj_survey())
  expected <- expected[, c(
    "size_small", "size_large", colnames(expected)[-(1:2)]
  )]
  rownames(expected) <- paste0("i", 1:40)
  expect_identical(table$indicators, expected)
  expect_identical(
    table$variable,
    rep(c("size", "colour", "shape", "flag"), c(2, 4, 5, 2))
  )
  expect_identical(table$level[1:2], c("small", "large"))
  # a formula selects and transforms the variables
  cut_table <- disjunctive_table(mtcars, ~ factor(cyl) + cut(mpg, 2))
  expect_identical(unique(cut_table$variable), c("factor(cyl)", "cut(mpg, 2)"))
  expect_identical(rowSums(cut_table$indicators), rep(2, 32),
    ignore_attr = TRUE
  )
  expect_snapshot(table)
})

test_that("disjunctive tables are checked (#180)", {
  survey <- kdisj_survey()
  expect_snapshot(disjunctive_table(as.matrix(survey)), error = TRUE)
  expect_snapshot(disjunctive_table(mtcars[1:3]), error = TRUE)
  missing <- survey
  missing$colour[3] <- NA
  expect_snapshot(disjunctive_table(missing), error = TRUE)
  expect_error(
    disjunctive_table(survey[0]),
    class = "yasomi_error_dimension"
  )
  expect_error(
    disjunctive_table(survey, y ~ size),
    class = "yasomi_error_unsupported"
  )
})

test_that("the individuals and the levels have the geometry of KDISJ (#180)", {
  survey <- kdisj_survey()
  prepared <- kdisj_data(disjunctive_table(survey))
  naive <- naive_kdisj_data(survey)
  expect_equal(prepared$data, naive$extended, ignore_attr = TRUE)
  expect_equal(prepared$weights, naive$weights)
  expect_identical(prepared$rarest, lapply(naive$rarest, unname))
  # some individuals have several rarest levels, averaged
  expect_true(any(lengths(prepared$rarest) > 1))
  # every level has the squared norm 1 / K, and two levels are at the
  # squared distance 2 / K (1 - n_jl / sqrt(b_j b_l))
  D <- naive_disjunctive(survey)
  levels <- t(naive$corrected)
  expect_equal(unname(rowSums(levels^2)), rep(1 / 4, 13))
  b <- colSums(D)
  ochiai <- crossprod(D) / sqrt(outer(b, b))
  expect_equal(
    unname(as.matrix(dist(levels))^2),
    unname(2 / 4 * (1 - ochiai))
  )
})

test_that("KDISJ maps the individuals and the levels of a survey (#180)", {
  survey <- kdisj_survey()
  table <- disjunctive_table(survey)
  for (annealing in c("continuous", "stepwise")) {
    model <- som_model(som_grid(4, 3), algorithm = som_batch(annealing))
    map <- fit(model, table, keep_history = TRUE)
    expect_s3_class(map, c("som_kdisj", "som_korresp", "som_numeric"))
    expect_named(map$unit, c(paste0("i", 1:40), colnames(table$indicators)))
    if (annealing == "continuous") {
      naive <- naive_kdisj(model, survey)
      expect_equal(map$data, naive$extended, ignore_attr = TRUE)
      expect_equal(map$prototypes, naive$prototypes, ignore_attr = TRUE)
      expect_identical(unname(map$unit), as.integer(naive$unit))
      expect_equal(map$trace$error, naive$errors)
    }
    expect_equal(quantisation_error(map), map$trace$error[nrow(map$trace)])
    expect_equal(
      training_quality(map)$quantisation_error,
      map$trace$error
    )
  }
  # the levels of the small individuals are near them on the map
  distances <- map$model$grid$dist
  small <- map$unit[paste0("i", 1:20)]
  large <- map$unit[paste0("i", 21:40)]
  red <- map$unit["colour_red"]
  expect_lt(mean(distances[red, small]), mean(distances[red, large]))
  triangle <- map$unit["shape_triangle"]
  expect_lt(mean(distances[triangle, large]), mean(distances[triangle, small]))
})

test_that("the online KDISJ presents individuals and levels (#180)", {
  survey <- kdisj_survey()
  table <- disjunctive_table(survey)
  model <- som_model(som_grid(3, 2), algorithm = som_online(iterations = 400))
  map <- withr::with_seed(3, fit(model, table))
  naive <- withr::with_seed(3, naive_online_kdisj(model, survey))
  expect_equal(map$prototypes, naive, ignore_attr = TRUE)
  expect_identical(nrow(map$trace), length(model$radii))
  expect_equal(quantisation_error(map), map$trace$error[nrow(map$trace)])
})

test_that("maps of surveys have their own methods (#180)", {
  survey <- kdisj_survey()
  table <- disjunctive_table(survey)
  model <- som_model(som_grid(4, 3))
  map <- fit(model, table)
  augmented <- augment(map)
  expect_identical(
    augmented$.label,
    c(paste0("i", 1:40), colnames(table$indicators))
  )
  expect_identical(
    augmented$.type,
    factor(rep(c("individual", "level"), c(40, 13)),
      levels = c("individual", "level")
    )
  )
  expect_identical(augmented$.unit, unname(map$unit))
  expect_true(all(is.finite(unlist(glance(map)))))
  expect_snapshot(map)
  # a fitted map initialises another one
  again <- fit(update(model, init = som_init_given(map)), table)
  expect_identical(again$unit, map$unit)
  expect_error(predict(map, table$indicators), class = "yasomi_error_unsupported")
  expect_message(fit(model, table, verbose = TRUE),
    class = "yasomi_message_training"
  )
  skip_if_not_installed("ggplot2")
  labels <- ggplot2::fortify(map, type = "labels")
  expect_identical(
    as.character(labels$type),
    rep(c("individual", "level"), c(40, 13))
  )
})

test_that("the settings KDISJ does not implement are refused (#180)", {
  table <- disjunctive_table(kdisj_survey())
  model <- som_model(som_grid(3, 2))
  expect_snapshot(fit(model, table, weights = rep(1, 53)), error = TRUE)
  expect_snapshot(
    fit(update(model, assignment = "heskes"), table),
    error = TRUE
  )
  expect_error(
    fit(update(model, algorithm = som_median()), table),
    class = "yasomi_error_unsupported"
  )
  expect_error(
    fit(update(model, algorithm = som_batch(robust = som_robust("huber"))), table),
    class = "yasomi_error_unsupported"
  )
  expect_snapshot(fit(update(model, scaling = "centre"), table), error = TRUE)
  expect_snapshot(fit(kmeans_model(2), table), error = TRUE)
})

test_that("the deviations of the levels compare them with their units (#180)", {
  survey <- kdisj_survey()
  table <- disjunctive_table(survey)
  map <- fit(som_model(som_grid(4, 3), min_radius = 1), table)
  clusters <- super_cluster(map, k = 3)
  D <- table$indicators
  for (groups in list(NULL, clusters, clusters$cluster)) {
    deviations <- level_deviations(map, groups)
    unit_groups <- if (is.null(groups)) {
      seq_len(12)
    } else if (inherits(groups, "som_super_cluster")) {
      groups$cluster
    } else {
      groups
    }
    individual_groups <- unit_groups[map$unit[1:40]]
    level_groups <- unit_groups[map$unit[-(1:40)]]
    for (j in seq_len(13)) {
      members <- individual_groups == level_groups[j]
      expect_identical(deviations$group[j], unname(level_groups[j]))
      expect_identical(deviations$size[j], as.double(sum(members)))
      expect_identical(deviations$observed[j], sum(D[members, j]))
      expect_equal(
        deviations$expected[j],
        sum(members) * sum(D[, j]) / 40
      )
    }
    expect_equal(
      deviations$deviation,
      deviations$observed - deviations$expected
    )
  }
  expect_identical(deviations$variable, table$variable)
  expect_identical(deviations$level, table$level)
  # the levels attract the individuals of their super-clusters
  expect_true(all(level_deviations(map, clusters)$deviation > 0))
  expect_snapshot(level_deviations(fit(som_model(som_grid(2, 2)), iris[1:4])),
    error = TRUE
  )
  expect_error(
    level_deviations(map, 1:3),
    class = "yasomi_error_dimension"
  )
})
