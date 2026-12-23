# A contingency table with two blocks of associated rows and columns
korresp_table <- function() {
  counts <- matrix(c(
    30, 20, 10, 2, 1, 1,
    25, 30, 15, 1, 2, 1,
    10, 25, 30, 2, 1, 2,
    1, 2, 1, 30, 20, 10,
    2, 1, 2, 20, 30, 25,
    1, 1, 2, 10, 15, 30,
    5, 5, 5, 5, 5, 5
  ), 7, byrow = TRUE)
  as.table(provideDimnames(counts, base = list(letters, LETTERS)))
}

# Naive batch KORRESP (continuous annealing): rows assigned on their part,
# columns on theirs, prototypes updated with the extended vectors weighted
# by the margins
naive_korresp <- function(model, table) {
  N <- unclass(table)
  p <- N / sum(N)
  r <- rowSums(p)
  c <- colSums(p)
  I <- nrow(p)
  J <- ncol(p)
  X <- p / outer(r, sqrt(c))
  Y <- t(p) / outer(c, sqrt(r))
  extended <- rbind(
    cbind(X, (p / r) %*% Y),
    cbind((t(p) / c) %*% X, Y)
  )
  weights <- c(r, c)
  prototypes <- unname(compute_init(model$init, extended, model$grid,
    weights,
    call = NULL
  )$prototypes)
  assign <- function(prototypes) {
    distances <- matrix(0, I + J, nrow(prototypes))
    for (k in seq_len(I + J)) {
      part <- if (k <= I) seq_len(J) else J + seq_len(I)
      for (u in seq_len(nrow(prototypes))) {
        distances[k, u] <- sum((extended[k, part] - prototypes[u, part])^2)
      }
    }
    unit <- apply(distances, 1, which.min)
    best <- distances[cbind(seq_len(I + J), unit)]
    error <- (sum(weights[1:I] * best[1:I]) +
      sum(weights[-(1:I)] * best[-(1:I)])) / 2
    list(unit = unit, error = error)
  }
  errors <- double(0)
  for (radius in model$radii) {
    a <- assign(prototypes)
    errors <- c(errors, a$error)
    h <- neighborhood(model$grid, radius, kernel_gaussian, normalised = FALSE)
    influence <- h[, a$unit] * rep(weights, each = nrow(h))
    norms <- rowSums(influence)
    keep <- norms > model$algorithm$cut
    prototypes[keep, ] <- ((influence %*% extended) / norms)[keep, ]
  }
  final <- assign(prototypes)
  list(
    extended = extended, prototypes = prototypes, unit = final$unit,
    errors = c(errors, final$error)
  )
}

test_that("the profiles of a table have the chi-squared geometry (#17)", {
  table <- korresp_table()
  prepared <- korresp_data(table, call = NULL)
  p <- unclass(table) / sum(table)
  r <- rowSums(p)
  c <- colSums(p)
  profiles <- p / r
  chi2 <- as.matrix(dist(sweep(profiles, 2, sqrt(c), "/")))
  rows <- prepared$data[1:7, 1:6]
  expect_equal(as.matrix(dist(rows)), chi2, ignore_attr = TRUE)
  # the extension of a row is the mean of the columns given the row
  columns <- prepared$data[7 + 1:6, 6 + 1:7]
  expect_equal(
    prepared$data[3, 6 + 1:7],
    colSums(profiles[3, ] * columns),
    ignore_attr = TRUE
  )
  expect_equal(prepared$weights, c(r, c), ignore_attr = TRUE)
  expect_identical(rownames(prepared$data), c(letters[1:7], LETTERS[1:6]))
  # unnamed tables
  unnamed <- korresp_data(
    structure(unname(unclass(table)), class = "table"),
    call = NULL
  )
  expect_identical(rownames(unnamed$data), as.character(c(1:7, 1:6)))
})

test_that("KORRESP maps the rows and the columns of a table (#17)", {
  table <- korresp_table()
  for (annealing in c("continuous", "stepwise")) {
    model <- som_model(som_grid(4, 3), algorithm = som_batch(annealing))
    map <- fit(model, table, keep_history = TRUE)
    expect_s3_class(map, c("som_korresp", "som_numeric", "som_fit"))
    expect_named(map$unit, c(letters[1:7], LETTERS[1:6]))
    if (annealing == "continuous") {
      naive <- naive_korresp(model, table)
      expect_equal(map$data, naive$extended, ignore_attr = TRUE)
      expect_equal(map$prototypes, naive$prototypes, ignore_attr = TRUE)
      expect_identical(unname(map$unit), as.integer(naive$unit))
      expect_equal(map$trace$error, naive$errors)
    }
    # the quality measures compare each row and column on its own part
    expect_equal(quantisation_error(map), map$trace$error[nrow(map$trace)])
    expect_equal(
      training_quality(map)$quantisation_error,
      map$trace$error
    )
  }
  # the rows and columns of a block are close on the map
  distances <- map$model$grid$dist
  block <- function(labels) map$unit[labels]
  within <- mean(distances[block(c("a", "b", "c")), block(c("A", "B", "C"))])
  between <- mean(distances[block(c("a", "b", "c")), block(c("D", "E", "F"))])
  expect_lt(within, between)
})

test_that("the online KORRESP presents rows and columns (#17)", {
  table <- korresp_table()
  model <- som_model(som_grid(4, 3), algorithm = som_online(iterations = 3000))
  map <- withr::with_seed(5, fit(model, table))
  again <- withr::with_seed(5, fit(model, table))
  expect_identical(map$prototypes, again$prototypes)
  expect_identical(nrow(map$trace), length(model$radii))
  expect_identical(map$trace$iteration[nrow(map$trace)], 3000L)
  expect_equal(quantisation_error(map), map$trace$error[nrow(map$trace)])
  distances <- map$model$grid$dist
  block <- function(labels) map$unit[labels]
  within <- mean(distances[block(c("a", "b", "c")), block(c("A", "B", "C"))])
  between <- mean(distances[block(c("a", "b", "c")), block(c("D", "E", "F"))])
  expect_lt(within, between)
})

test_that("maps of tables have their own methods (#17)", {
  table <- korresp_table()
  model <- som_model(som_grid(4, 3))
  map <- fit(model, table)
  augmented <- augment(map)
  expect_identical(augmented$.label, c(letters[1:7], LETTERS[1:6]))
  expect_identical(
    as.character(augmented$.type),
    rep(c("row", "column"), c(7, 6))
  )
  expect_identical(augmented$.unit, unname(map$unit))
  expect_equal(mean(c(
    weighted.mean(augmented$.distance[1:7]^2, map$weights[1:7]),
    weighted.mean(augmented$.distance[-(1:7)]^2, map$weights[-(1:7)])
  )), quantisation_error(map))
  measures <- glance(map)
  expect_identical(measures$observations, 13L)
  expect_true(all(is.finite(unlist(measures))))
  expect_snapshot(map)
  # a fitted map initialises another one
  again <- fit(update(model, init = som_init_given(map)), table)
  expect_identical(again$unit, map$unit)
  expect_snapshot(predict(map, unclass(table)), error = TRUE)
  expect_snapshot(quantisation_error(map, new_data = unclass(table)),
    error = TRUE
  )
  expect_error(
    topographic_error(map, new_data = unclass(table)),
    class = "yasomi_error_unsupported"
  )
  expect_message(fit(model, table, verbose = TRUE),
    class = "yasomi_message_training"
  )
})

test_that("contingency tables are checked (#17)", {
  table <- korresp_table()
  model <- som_model(som_grid(3, 2))
  expect_snapshot(fit(model, table, weights = rep(1, 13)), error = TRUE)
  expect_snapshot(fit(model, as.table(array(1:8, c(2, 2, 2)))), error = TRUE)
  negative <- table
  negative[1, 1] <- -1
  expect_snapshot(fit(model, negative), error = TRUE)
  empty <- table
  empty[1, ] <- 0
  expect_snapshot(fit(model, empty), error = TRUE)
  expect_snapshot(
    fit(update(model, assignment = "heskes"), table),
    error = TRUE
  )
  expect_snapshot(
    fit(update(model, algorithm = som_median()), table),
    error = TRUE
  )
  expect_snapshot(
    fit(update(model, algorithm = som_batch(robust = som_robust("huber"))), table),
    error = TRUE
  )
  expect_snapshot(
    fit(update(model, scaling = "centre"), table),
    error = TRUE
  )
})

test_that("the rows and columns of a table are drawn (#17)", {
  skip_if_not_installed("ggplot2")
  map <- fit(som_model(som_grid(4, 3)), korresp_table())
  labels <- ggplot2::fortify(map, type = "labels")
  expect_identical(
    as.character(labels$type),
    rep(c("row", "column"), c(7, 6))
  )
  skip_if_not_installed("vdiffr")
  vdiffr::expect_doppelganger(
    "korresp labels",
    ggplot2::autoplot(map, type = "labels")
  )
})

test_that("Kaski and Lagus' error of KORRESP measures each part (#83)", {
  table <- korresp_table()
  rows <- 1:7
  for (topology in c("hexagonal", "rectangular")) {
    grid <- som_grid(4, 3, topology = topology)
    map <- fit(som_model(grid), table)
    # naive shortest paths between the units, with the distances between
    # neighbouring prototypes on one part of the profiles; the diagonal
    # units of a rectangular grid are neighbours with diagonals (#114)
    naive_paths <- function(part, diagonals) {
      lengths <- as.matrix(dist(map$prototypes[, part]))
      reach <- if (diagonals && topology == "rectangular") sqrt(2) else 1
      lengths[round(grid$dist, 8) > reach + 1e-8] <- Inf
      for (k in seq_len(grid$size)) {
        lengths <- pmin(lengths, outer(lengths[, k], lengths[k, ], "+"))
      }
      lengths
    }
    naive_error <- function(obs, part, diagonals) {
      distances <- t(apply(map$prototypes[, part], 1, function(proto) {
        sqrt(colSums((t(map$data[obs, part]) - proto)^2))
      }))
      winners <- t(apply(distances, 2, order))[, 1:2]
      distances[cbind(winners[, 1], seq_along(obs))] +
        naive_paths(part, diagonals)[winners]
    }
    for (diagonals in c(FALSE, TRUE)) {
      errors <- c(
        naive_error(rows, 1:6, diagonals),
        naive_error(8:13, 6 + rows, diagonals)
      )
      expect_equal(
        kaski_lagus_error(map, diagonals = diagonals),
        weighted.mean(errors, map$weights)
      )
    }
  }
})
