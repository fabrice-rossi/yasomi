# Co-ranking matrix and its curves (#109).

#' Expected co-ranking matrix computed from its definition: the rank on the
#' map of a point is uniform over the ranks of the points tied with it
#' @noRd
co_ranking_matrix_ref <- function(input, output) {
  n <- nrow(input)
  q <- matrix(0, n - 1, n - 1)
  for (i in seq_len(n)) {
    others <- setdiff(seq_len(n), i)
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

#' Curves of a co-ranking matrix computed from the blocks of the matrix
#' @noRd
co_ranking_curves_ref <- function(q) {
  m <- nrow(q)
  n <- m + 1
  k <- seq_len(m)
  inside <- intrusions <- extrusions <- double(m)
  for (size in k) {
    block <- q[seq_len(size), seq_len(size), drop = FALSE]
    inside[size] <- sum(block)
    intrusions[size] <- sum(block[lower.tri(block)])
    extrusions[size] <- sum(block[upper.tri(block)])
  }
  q_nx <- inside / (k * n)
  r_nx <- ((n - 1) * q_nx - k) / (n - 1 - k)
  r_nx[m] <- NA
  data.frame(
    k = k, q_nx = q_nx, lcmc = q_nx - k / (n - 1),
    b_nx = (extrusions - intrusions) / (k * n), r_nx = r_nx
  )
}

#' Trustworthiness and continuity computed from a co-ranking matrix (Lee
#' and Verleysen, 2009)
#' @noRd
trustworthiness_from_matrix <- function(q, k) {
  m <- nrow(q)
  n <- m + 1
  t(vapply(k, function(size) {
    far <- seq_len(m) > size
    near <- !far
    scale <- 2 / (n * size * (2 * n - 3 * size - 1))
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
  sums <- co_ranking_sums(input, output, keep_matrix = TRUE)
  q <- co_ranking_plain_ref(input, output)
  expect_equal(sums$matrix, q)
  curves <- co_ranking_curves_ref(q)
  k <- seq_len(29)
  expect_equal(sums$inside, curves$q_nx * k * 30)
  expect_equal(sums$extrusions - sums$intrusions, curves$b_nx * k * 30)
  # a perfect projection keeps every rank
  perfect <- co_ranking_sums(input, input)
  expect_equal(perfect$inside, k * 30)
  expect_equal(perfect$intrusions, double(29))
  expect_equal(perfect$extrusions, double(29))
})

test_that("B_NX is positive for an intrusive projection", {
  # a line folded in its middle brings its two ends together: their
  # intrusions push the close points down the ranks
  line <- seq(-5, 5, length.out = 21)
  folded <- co_ranking_sums(
    as.matrix(dist(line)), as.matrix(dist(abs(line + 0.01)))
  )
  b_nx <- (folded$extrusions - folded$intrusions) / (seq_len(20) * 21)
  expect_gt(mean(b_nx), 0)
  # a circle cut open tears apart the neighbours across the cut
  angle <- seq(0, 2 * pi, length.out = 22)[-22]
  circle <- cbind(cos(angle), sin(angle))
  cut <- co_ranking_sums(as.matrix(dist(circle)), as.matrix(dist(angle)))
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
