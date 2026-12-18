# Co-ranking matrix and its curves (#109).

#' Expected co-ranking matrix computed from its definition: the rank on the
#' map of a point is uniform over the ranks of the points tied with it. The
#' points are the rows, their candidate neighbours the columns, themselves
#' excluded when `self` (square matrices)
#' @noRd
co_ranking_matrix_ref <- function(input, output, self = TRUE) {
  m <- ncol(input) - self
  q <- matrix(0, m, m)
  for (i in seq_len(nrow(input))) {
    others <- if (self) setdiff(seq_len(m + 1), i) else seq_len(m)
    rho <- rank(input[i, others], ties.method = "first")
    for (j in seq_along(others)) {
      d <- output[i, others[j]]
      closer <- sum(output[i, others] < d)
      tied <- sum(output[i, others] == d)
      ranks <- closer + seq_len(tied)
      q[rho[j], ranks] <- q[rho[j], ranks] + 1 / tied
    }
  }
  q
}

#' Co-ranking matrix of distances without ties
#' @noRd
co_ranking_plain_ref <- function(input, output) {
  n <- nrow(input)
  q <- matrix(0, n - 1, n - 1)
  for (i in seq_len(n)) {
    others <- setdiff(seq_len(n), i)
    rho <- rank(input[i, others], ties.method = "first")
    r <- rank(output[i, others], ties.method = "first")
    q[cbind(rho, r)] <- q[cbind(rho, r)] + 1
  }
  q
}

#' Curves of a co-ranking matrix of n points computed from the blocks of the
#' matrix
#' @noRd
co_ranking_curves_ref <- function(q, n = nrow(q) + 1) {
  m <- nrow(q)
  k <- seq_len(m)
  inside <- intrusions <- extrusions <- double(m)
  for (size in k) {
    block <- q[seq_len(size), seq_len(size), drop = FALSE]
    inside[size] <- sum(block)
    intrusions[size] <- sum(block[lower.tri(block)])
    extrusions[size] <- sum(block[upper.tri(block)])
  }
  q_nx <- inside / (k * n)
  r_nx <- (m * q_nx - k) / (m - k)
  r_nx[m] <- NA
  data.frame(
    k = k, q_nx = q_nx, lcmc = q_nx - k / m,
    b_nx = (extrusions - intrusions) / (k * n), r_nx = r_nx
  )
}

#' Trustworthiness and continuity computed from a co-ranking matrix (Lee
#' and Verleysen, 2009)
#' @noRd
trustworthiness_from_matrix <- function(q, k, n = nrow(q) + 1) {
  m <- nrow(q)
  t(vapply(k, function(size) {
    far <- seq_len(m) > size
    near <- !far
    scale <- 2 / (n * size * (2 * m - 3 * size + 1))
    c(
      trustworthiness = 1 - scale *
        sum((seq_len(m)[far] - size) * q[far, near, drop = FALSE]),
      continuity = 1 - scale *
        sum(t(q[near, far, drop = FALSE]) * (seq_len(m)[far] - size))
    )
  }, double(2)))
}

test_that("co_ranking() follows the definitions of its curves", {
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex), data$train)
  input <- as.matrix(dist(data$train))
  output <- round(map$model$grid$dist, 8)
  q <- co_ranking_matrix_ref(input, output[map$unit, map$unit])
  ranks <- co_ranking(map, keep_matrix = TRUE)
  expect_s3_class(ranks, "som_co_ranking")
  expect_identical(ranks$level, "observations")
  expect_identical(ranks$size, nrow(data$train))
  expect_equal(ranks$matrix, q)
  expect_equal(ranks$curves, co_ranking_curves_ref(q))
  # the curves do not need the matrix
  expect_null(co_ranking(map)$matrix)
  expect_equal(co_ranking(map)$curves, ranks$curves)
  # the prototypes, placed at their units
  q <- co_ranking_matrix_ref(as.matrix(prototype_distances(map)), output)
  units <- co_ranking(map, level = "prototypes", keep_matrix = TRUE)
  expect_equal(units$size, map$model$grid$size)
  expect_equal(units$matrix, q)
  expect_equal(units$curves, co_ranking_curves_ref(q))
})

test_that("the co-ranking of distances without ties is the plain one", {
  withr::local_seed(109)
  points <- matrix(rnorm(60), 30)
  input <- as.matrix(dist(points))
  output <- as.matrix(dist(points[, 1]))
  sums <- co_ranking_sums(
    list(input = input, output = output, self = TRUE),
    keep_matrix = TRUE
  )
  q <- co_ranking_plain_ref(input, output)
  expect_equal(sums$matrix, q)
  curves <- co_ranking_curves_ref(q)
  k <- seq_len(29)
  expect_equal(sums$inside, curves$q_nx * k * 30)
  expect_equal(sums$extrusions - sums$intrusions, curves$b_nx * k * 30)
  # a perfect projection keeps every rank
  perfect <- co_ranking_sums(list(input = input, output = input, self = TRUE))
  expect_equal(perfect$inside, k * 30)
  expect_equal(perfect$intrusions, double(29))
  expect_equal(perfect$extrusions, double(29))
})

test_that("B_NX is positive for an intrusive projection", {
  # a line folded in its middle brings its two ends together: their
  # intrusions push the close points down the ranks
  line <- seq(-5, 5, length.out = 21)
  folded <- co_ranking_sums(list(
    input = as.matrix(dist(line)), output = as.matrix(dist(abs(line + 0.01))),
    self = TRUE
  ))
  b_nx <- (folded$extrusions - folded$intrusions) / (seq_len(20) * 21)
  expect_gt(mean(b_nx), 0)
  # a circle cut open tears apart the neighbours across the cut
  angle <- seq(0, 2 * pi, length.out = 22)[-22]
  circle <- cbind(cos(angle), sin(angle))
  cut <- co_ranking_sums(list(
    input = as.matrix(dist(circle)), output = as.matrix(dist(angle)),
    self = TRUE
  ))
  b_nx <- (cut$extrusions - cut$intrusions) / (seq_len(20) * 21)
  expect_lt(mean(b_nx), 0)
})

test_that("the trustworthiness is a weighted sum of the co-ranking matrix", {
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex), data$train)
  for (level in c("observations", "prototypes")) {
    ranks <- co_ranking(map, level = level, keep_matrix = TRUE)
    k <- seq_len(floor((ranks$size - 1) / 2))
    tc <- trustworthiness(map, k, level = level)
    expect_identical(attr(tc, "level"), level)
    expected <- trustworthiness_from_matrix(ranks$matrix, k)
    expect_equal(tc$trustworthiness, expected[, "trustworthiness"])
    expect_equal(tc$continuity, expected[, "continuity"])
  }
})

test_that("the co-ranking agrees on the three types of data", {
  withr::local_seed(109)
  d <- equivalence_data()
  map <- fit(som_model(d$grid, min_radius = 0.5), d$X)
  for (data in list(d$D, d$K)) {
    other <- fit(som_model(d$grid, min_radius = 0.5), data)
    numeric <- map
    numeric$prototypes <- other$prototypes %*% d$X
    numeric$unit <- other$unit
    for (level in c("observations", "prototypes")) {
      expect_equal(
        co_ranking(other, level = level),
        co_ranking(numeric, level = level)
      )
      expect_equal(
        trustworthiness(other, level = level),
        trustworthiness(numeric, level = level)
      )
    }
  }
})

test_that("a map measured as a projection gets the measures of the map (#167)", {
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex), data$train)
  # the observations at their units, at the distances of the grid
  on_grid <- stats::as.dist(round(map$model$grid$dist, 8)[map$unit, map$unit])
  ranks <- co_ranking(on_grid, data$train, keep_matrix = TRUE)
  map_ranks <- co_ranking(map, keep_matrix = TRUE)
  expect_identical(ranks$curves, map_ranks$curves)
  expect_identical(ranks$matrix, map_ranks$matrix)
  expect_identical(ranks$level, "observations")
  expect_identical(ranks$size, map_ranks$size)
  expect_true(ranks$projection)
  expect_false(map_ranks$projection)
  expect_identical(glance(ranks), glance(map_ranks))
  expect_identical(
    trustworthiness(on_grid, data$train), trustworthiness(map)
  )
  expect_identical(
    trustworthiness(on_grid, data$train, k = c(2, 7)),
    trustworthiness(map, k = c(2, 7))
  )
})

test_that("co_ranking() and trustworthiness() follow their definitions on a projection (#167)", {
  withr::local_seed(167)
  X <- matrix(rnorm(120), 40)
  # whole coordinates: many exact ties of the distances, and two
  # observations at the same place
  coordinates <- matrix(sample(0:4, 80, replace = TRUE), 40)
  coordinates[12, ] <- coordinates[3, ]
  q <- co_ranking_matrix_ref(as.matrix(dist(X)), as.matrix(dist(coordinates)))
  ranks <- co_ranking(coordinates, X, keep_matrix = TRUE)
  expect_equal(ranks$matrix, q)
  expect_equal(ranks$curves, co_ranking_curves_ref(q))
  k <- c(1, 5, 19)
  tc <- trustworthiness(coordinates, X, k = k)
  expect_identical(attr(tc, "level"), "observations")
  expected <- trustworthiness_from_matrix(q, k)
  expect_equal(tc$trustworthiness, expected[, "trustworthiness"])
  expect_equal(tc$continuity, expected[, "continuity"])
  expect_identical(trustworthiness(coordinates, X)$k, 1:19)
  # a continuous projection, without ties
  components <- prcomp(X)$x[, 1:2]
  q <- co_ranking_plain_ref(as.matrix(dist(X)), as.matrix(dist(components)))
  plain <- co_ranking(components, X, keep_matrix = TRUE)
  expect_equal(plain$matrix, q)
  expect_equal(plain$curves, co_ranking_curves_ref(q))
  tc <- trustworthiness(components, X, k = k)
  expected <- trustworthiness_from_matrix(q, k)
  expect_equal(tc$trustworthiness, expected[, "trustworthiness"])
  expect_equal(tc$continuity, expected[, "continuity"])
  # some points without ties (30), others with
  partly <- rbind(components[1:30, ], round(components[31:40, ]))
  q <- co_ranking_matrix_ref(as.matrix(dist(X)), as.matrix(dist(partly)))
  mixed <- co_ranking(partly, X, keep_matrix = TRUE)
  expect_equal(mixed$matrix, q)
  expect_equal(mixed$curves, co_ranking_curves_ref(q))
  tc <- trustworthiness(partly, X, k = k)
  expected <- trustworthiness_from_matrix(q, k)
  expect_equal(tc$trustworthiness, expected[, "trustworthiness"])
  expect_equal(tc$continuity, expected[, "continuity"])
  # the other forms of the projection and of the data
  expect_identical(
    co_ranking(as.data.frame(coordinates), as.data.frame(X)),
    co_ranking(coordinates, X)
  )
  expect_identical(co_ranking(dist(coordinates), X), co_ranking(coordinates, X))
  expect_identical(
    co_ranking(coordinates[, 1], X),
    co_ranking(coordinates[, 1, drop = FALSE], X)
  )
  # a perfect projection
  perfect <- co_ranking(X, X)
  expect_equal(perfect$curves$q_nx, rep(1, 39))
  expect_equal(glance(perfect)$auc, 1)
  expect_equal(trustworthiness(X, X)$trustworthiness, rep(1, 19))
  expect_snapshot(print(ranks))
})

test_that("the co-ranking of a projection agrees on the three types of data (#167)", {
  withr::local_seed(167)
  d <- equivalence_data()
  coordinates <- prcomp(d$X)$x[, 1:2]
  vectors <- co_ranking(coordinates, d$X)
  expect_equal(co_ranking(coordinates, d$D), vectors)
  expect_equal(co_ranking(coordinates, d$K), vectors)
  expect_equal(
    trustworthiness(coordinates, d$K), trustworthiness(coordinates, d$X)
  )
})

test_that("the measures of a projection check their arguments (#167)", {
  X <- reference_data()$train
  coordinates <- prcomp(X)$x[, 1:2]
  expect_snapshot(co_ranking(coordinates), error = TRUE)
  expect_snapshot(co_ranking(coordinates[-1, ], X), error = TRUE)
  expect_snapshot(trustworthiness(coordinates, X[-1, ]), error = TRUE)
  expect_snapshot(co_ranking(coordinates[1:2, ], X[1:2, ]), error = TRUE)
  expect_snapshot(
    co_ranking(coordinates, X, level = "prototypes"),
    error = TRUE
  )
  expect_snapshot(trustworthiness(coordinates, X, k = 100), error = TRUE)
  expect_snapshot(co_ranking(coordinates, X, keep_matrix = NA), error = TRUE)
  missing <- coordinates
  missing[2, 1] <- NA
  expect_snapshot(co_ranking(missing, X), error = TRUE)
  expect_snapshot(co_ranking(coordinates, letters), error = TRUE)
  expect_snapshot(co_ranking("coordinates", X), error = TRUE)
})

test_that("co_ranking() ranks new observations among the training ones", {
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex, min_radius = 1), data$train)
  new <- data$test
  input <- as.matrix(dist(rbind(new, data$train)))[
    seq_len(nrow(new)), nrow(new) + seq_len(nrow(data$train))
  ]
  units <- predict(map, new)$.unit
  output <- round(map$model$grid$dist, 8)[units, map$unit]
  q <- co_ranking_matrix_ref(input, output, self = FALSE)
  ranks <- co_ranking(map, keep_matrix = TRUE, new_data = new)
  expect_identical(ranks$level, "new observations")
  expect_identical(ranks$size, nrow(new))
  expect_equal(dim(ranks$matrix), rep(nrow(data$train), 2))
  expect_equal(ranks$matrix, q)
  expect_equal(ranks$curves, co_ranking_curves_ref(q, n = nrow(new)))
  expect_equal(glance(ranks)$size, nrow(new))
  # the trustworthiness, from the same matrix
  k <- seq_len(nrow(data$train) / 2)
  tc <- trustworthiness(map, k, new_data = new)
  expect_identical(attr(tc, "level"), "new observations")
  expected <- trustworthiness_from_matrix(q, k, n = nrow(new))
  expect_equal(tc$trustworthiness, expected[, "trustworthiness"])
  expect_equal(tc$continuity, expected[, "continuity"])
  expect_snapshot(print(ranks))
})

test_that("missing values of new data are completed by their units", {
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex, min_radius = 1), data$train)
  new <- data$test
  new[c(1, 5, 12), 2] <- NA
  new[3, c(1, 4)] <- NA
  units <- predict(map, new)$.unit
  completed <- new
  missing <- which(is.na(new), arr.ind = TRUE)
  completed[missing] <- map$prototypes[cbind(units[missing[, 1]], missing[, 2])]
  expect_equal(
    co_ranking(map, new_data = new),
    co_ranking(map, new_data = completed)
  )
  expect_equal(
    trustworthiness(map, new_data = new),
    trustworthiness(map, new_data = completed)
  )
})

test_that("the co-ranking of new data agrees on the three types of data", {
  withr::local_seed(110)
  d <- equivalence_data()
  new <- matrix(stats::runif(10 * ncol(d$X)), 10)
  map <- fit(som_model(d$grid, min_radius = 0.5), d$X)
  cross <- as.matrix(dist(rbind(d$X, new)))[
    seq_len(nrow(d$X)), nrow(d$X) + seq_len(nrow(new))
  ]
  fits <- list(
    relational = list(data = d$D, new = list(cross)),
    kernel = list(
      data = d$K,
      new = list(tcrossprod(d$X, new), new_data_norms = rowSums(new^2))
    )
  )
  for (other in fits) {
    fitted <- fit(som_model(d$grid, min_radius = 0.5), other$data)
    numeric <- map
    numeric$prototypes <- fitted$prototypes %*% d$X
    numeric$unit <- fitted$unit
    expect_equal(
      rlang::exec(co_ranking, fitted,
        new_data = other$new[[1]],
        !!!other$new[-1]
      ),
      co_ranking(numeric, new_data = new)
    )
    expect_equal(
      rlang::exec(trustworthiness, fitted,
        new_data = other$new[[1]],
        !!!other$new[-1]
      ),
      trustworthiness(numeric, new_data = new)
    )
  }
  # without the training dissimilarities
  lean <- fit(som_model(d$grid, min_radius = 0.5), d$D, keep_data = FALSE)
  expect_equal(
    co_ranking(lean, new_data = cross),
    co_ranking(fit(som_model(d$grid, min_radius = 0.5), d$D), new_data = cross)
  )
})

test_that("the co-ranking of new data checks its arguments", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex)
  map <- fit(model, data$train)
  lean <- fit(model, data$train, keep_data = FALSE)
  kernel <- fit(model, as_kernel_matrix(tcrossprod(data$train)))
  korresp <- fit(som_model(som_grid(2, 2)), table(
    rep(c("a", "b", "c"), 4), rep(c("x", "y"), 6)
  ))
  expect_snapshot(error = TRUE, {
    co_ranking(map, level = "prototypes", new_data = data$test)
    co_ranking(lean, new_data = data$test)
    trustworthiness(map, k = 26, new_data = data$test)
    co_ranking(map, new_data = data$test, new_data_norms = 1)
    co_ranking(map, new_data_norms = 1)
    co_ranking(kernel, new_data = tcrossprod(data$train, data$test))
    co_ranking(korresp, new_data = matrix(1, 2, 2))
  })
})

test_that("glance() summarises the curves of the co-ranking", {
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex, min_radius = 1), data$train)
  ranks <- co_ranking(map)
  curves <- tidy(ranks)
  expect_identical(curves, ranks$curves)
  summary <- glance(ranks)
  expect_identical(names(summary), c(
    "level", "size", "auc", "k_max", "mean_b_nx"
  ))
  k <- seq_len(nrow(data$train) - 2)
  expect_equal(
    summary$auc,
    weighted.mean(curves$r_nx[k], 1 / k)
  )
  expect_identical(summary$k_max, which.max(curves$lcmc))
  expect_equal(summary$mean_b_nx, mean(curves$b_nx))
  expect_true(all(curves$q_nx >= 0 & curves$q_nx <= 1 + 1e-12))
  expect_equal(curves$q_nx[nrow(curves)], 1)
  expect_identical(curves$b_nx[1], 0)
  expect_snapshot(print(ranks))
  expect_snapshot(print(co_ranking(map, level = "prototypes")))
})

test_that("co_ranking() checks its arguments", {
  data <- reference_data()
  model <- som_model(reference_grids()$hex)
  lean <- fit(model, data$train, keep_data = FALSE)
  expect_snapshot(co_ranking(lean), error = TRUE)
  # the prototypes do not need the data
  expect_equal(
    co_ranking(lean, level = "prototypes"),
    co_ranking(fit(model, data$train), level = "prototypes")
  )
  expect_snapshot(co_ranking(lean, level = "units"), error = TRUE)
  expect_snapshot(co_ranking(lean, keep_matrix = NA), error = TRUE)
  pair <- fit(som_model(som_grid(2, 1)), data$train)
  expect_snapshot(co_ranking(pair, level = "prototypes"), error = TRUE)
  expect_snapshot(trustworthiness(pair, level = "prototypes"), error = TRUE)
  expect_snapshot(co_ranking(list()), error = TRUE)
  expect_identical(level_points("prototypes", 1), "1 unit")
  expect_identical(level_points("observations", 2), "2 observations")
})

test_that("fortify() gives the data of the co-ranking displays", {
  skip_if_not_installed("ggplot2")
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex), data$train)
  ranks <- co_ranking(map, level = "prototypes", keep_matrix = TRUE)
  curves <- ggplot2::fortify(ranks)
  shown <- ranks$curves[!is.na(ranks$curves$r_nx), ]
  expect_identical(levels(curves$measure), c("R_NX", "B_NX"))
  expect_equal(curves$k, rep(shown$k, 2))
  expect_equal(curves$value, c(shown$r_nx, shown$b_nx))
  cells <- ggplot2::fortify(ranks, type = "matrix")
  expect_identical(names(cells), c("data_rank", "map_rank", "pairs"))
  expect_equal(
    cells$pairs,
    ranks$matrix[cbind(cells$data_rank, cells$map_rank)]
  )
  expect_snapshot(
    ggplot2::autoplot(co_ranking(map), type = "matrix"),
    error = TRUE
  )
  # the axis of the ranks of a projection (#167)
  expect_identical(
    ggplot2::autoplot(ranks, type = "matrix")$labels$x, "rank on the map"
  )
  projected <- co_ranking(prcomp(data$train)$x[, 1:2], data$train,
    keep_matrix = TRUE
  )
  expect_identical(
    ggplot2::autoplot(projected, type = "matrix")$labels$x,
    "rank in the projection"
  )
})

test_that("the co-ranking displays are drawn", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  data <- reference_data()
  map <- fit(som_model(reference_grids()$hex), data$train)
  vdiffr::expect_doppelganger(
    "co-ranking curves", ggplot2::autoplot(co_ranking(map))
  )
  vdiffr::expect_doppelganger(
    "co-ranking matrix",
    ggplot2::autoplot(
      co_ranking(map, level = "prototypes", keep_matrix = TRUE),
      type = "matrix"
    )
  )
})
