## The gradient fields of Pölzlbauer, Dittenbach and Rauber (2006, #23),
## compared with a naive version written pair of units by pair of units
## from equations 8 to 16 of the paper (with the signs corrected).

gradient_data <- function() {
  X <- scale(iris[1:4])
  rownames(X) <- NULL
  X
}

gradient_map <- function(grid = som_grid(6, 5, topology = "hexagonal"),
                         data = gradient_data(), ...) {
  fit(som_model(grid, ...), data)
}

## the kernels of the paper: the Gaussian of standard deviation sigma, and
## the linear and zero-one kernels of som_model() at the same radius
naive_kernel <- function(d, sigma, neighbourhood) {
  r <- sigma * sqrt(2 * log(100)) - 1
  switch(neighbourhood,
    gaussian = exp(-d^2 / (2 * sigma^2)),
    linear = ifelse(d < r + 1, 1 - d / (r + 1), 0),
    zero_one = as.numeric(d <= r)
  )
}

## the vector of each unit, from the distances between the prototypes
## (`delta`), a pair of units at a time; on a grid that wraps, the
## direction to the nearest copies of the other unit, averaged over the
## copies at the same distance
naive_field <- function(grid, delta, sigma,
                        neighbourhood = "gaussian") {
  shifts <- grid_shifts(grid)
  n <- grid$size
  field <- matrix(0, n, 2)
  for (i in seq_len(n)) {
    rho <- matrix(0, 2, 2, dimnames = list(c("u", "v"), c("plus", "minus")))
    omega <- rho
    for (j in seq_len(n)[-i]) {
      copies <- t(grid$pts[j, ] + t(shifts)) -
        matrix(grid$pts[i, ], nrow(shifts), 2, byrow = TRUE)
      lengths <- sqrt(rowSums(copies^2))
      nearest <- abs(lengths - min(lengths)) < 1e-8
      alpha <- atan2(copies[nearest, 2], copies[nearest, 1])
      h <- naive_kernel(grid$dist[i, j], sigma, neighbourhood)
      parts <- c(u = mean(cos(alpha)), v = mean(sin(alpha))) * h
      for (axis in c("u", "v")) {
        side <- if (parts[[axis]] > 0) "plus" else "minus"
        omega[axis, side] <- omega[axis, side] + abs(parts[[axis]])
        rho[axis, side] <- rho[axis, side] + abs(parts[[axis]]) * delta[i, j]
      }
    }
    total <- rowSums(rho)
    a <- (rho[, "minus"] * omega[, "plus"] - rho[, "plus"] * omega[, "minus"]) /
      total
    a[total == 0] <- 0
    field[i, ] <- a
  }
  field
}

field_matrix <- function(field) {
  unname(as.matrix(field[c("dx", "dy")]))
}

test_that("gradient_field() follows the equations of the paper", {
  X <- gradient_data()
  for (topology in c("rectangular", "hexagonal")) {
    map <- gradient_map(som_grid(6, 5, topology = topology), X)
    grid <- map$model$grid
    delta <- as.matrix(dist(map$prototypes))
    field <- gradient_field(map)
    expect_identical(names(field), c("unit", "x", "y", "dx", "dy"))
    expect_equal(field$unit, seq_len(30))
    expect_equal(cbind(field$x, field$y), grid$pts, ignore_attr = TRUE)
    ## one sixth of the shorter side
    expect_equal(attr(field, "sigma"), 5 / 6)
    expect_equal(field_matrix(field), naive_field(grid, delta, 5 / 6))
    for (neighbourhood in c("gaussian", "linear", "zero_one")) {
      field <- gradient_field(map,
        sigma = 1.7, neighbourhood = neighbourhood
      )
      expect_equal(attr(field, "sigma"), 1.7)
      expect_equal(
        field_matrix(field),
        naive_field(grid, delta, 1.7, neighbourhood)
      )
    }
  }
  ## the distances of the grid set the kernel
  map <- gradient_map(som_grid(6, 5, distance = "maximum"), X)
  expect_equal(
    field_matrix(gradient_field(map, sigma = 1.2)),
    naive_field(map$model$grid, as.matrix(dist(map$prototypes)), 1.2)
  )
  ## the default width: one sixth of the units of a line, at most
  expect_equal(attr(gradient_field(gradient_map(som_grid(12, 1))), "sigma"), 2)
  expect_equal(
    attr(gradient_field(gradient_map(som_grid(1, 9))), "sigma"), 1.5
  )
})

test_that("the vectors point away from the dissimilar side", {
  map <- gradient_map(som_grid(6, 4))
  grid <- map$model$grid
  ## two flat clusters, the three left columns and the three right ones
  map$prototypes <- cbind(ifelse(grid$pts[, 1] <= 3, 0, 1), 0, 0, 0)
  field <- gradient_field(map, sigma = 1)
  column <- grid$pts[, 1]
  expect_true(all(field$dx[column == 3] < 0))
  expect_true(all(field$dx[column == 4] > 0))
  ## the units of the left and right edges have no unit beyond them
  expect_equal(field$dx[column %in% c(1, 6)], rep(0, 8))
  ## the rows are alike: the field is symmetric about the middle row
  row <- grid$pts[, 2]
  expect_equal(field$dy[row == 1], -field$dy[row == 4])
  expect_equal(field$dy[row == 2], -field$dy[row == 3])
  expect_equal(field$dx[row == 1], field$dx[row == 4])
  ## the field shows contrasts, not the size of the gaps
  scaled <- map
  scaled$prototypes <- 5 * map$prototypes
  expect_equal(gradient_field(scaled, sigma = 1), field)
  ## equal prototypes give no vector
  map$prototypes[] <- 1
  field <- gradient_field(map)
  expect_equal(c(field$dx, field$dy), rep(0, 48))
  ## nor a single unit
  single <- gradient_map(som_grid(1, 1))
  expect_equal(gradient_field(single)[c("dx", "dy")], data.frame(dx = 0, dy = 0))
  expect_equal(attr(gradient_field(single), "sigma"), 1 / 6)
})

test_that("the grids that wrap have no edge", {
  X <- gradient_data()
  for (wrap in c("horizontal", "vertical", "both")) {
    for (topology in c("rectangular", "hexagonal")) {
      map <- gradient_map(som_grid(6, 4, topology = topology, wrap = wrap), X)
      expect_equal(
        field_matrix(gradient_field(map, sigma = 1.3)),
        naive_field(map$model$grid, as.matrix(dist(map$prototypes)), 1.3)
      )
    }
  }
  ## a ring of two clusters: the vectors point towards the centres of the
  ## clusters, across the edge of the drawing too
  map <- gradient_map(som_grid(8, 1, wrap = "horizontal"), X)
  map$prototypes <- cbind(rep(c(0, 1), each = 4), 0, 0, 0)
  field <- gradient_field(map, sigma = 1)
  expect_equal(sign(field$dx), rep(c(1, 1, -1, -1), 2))
  expect_equal(field$dx[1:4], -rev(field$dx[1:4]))
  expect_equal(field$dx[5:8], field$dx[1:4])
  ## turning the ring turns the field
  turned <- map
  turned$prototypes <- map$prototypes[c(3:8, 1:2), ]
  expect_equal(
    gradient_field(turned, sigma = 1)$dx, field$dx[c(3:8, 1:2)]
  )
})

test_that("the fields are those of every type of map", {
  X <- gradient_data()
  map <- gradient_map(data = X)
  grid <- map$model$grid
  ## the prototypes of a relational map are combinations of the
  ## observations, whose distances are Euclidean
  relational <- gradient_map(data = dist(X))
  expect_equal(
    field_matrix(gradient_field(relational)),
    naive_field(grid, as.matrix(dist(relational$prototypes %*% X)), 5 / 6),
    tolerance = 1e-6
  )
  kernel <- gradient_map(data = as_kernel_matrix(tcrossprod(X)))
  expect_equal(
    field_matrix(gradient_field(kernel)),
    naive_field(grid, as.matrix(dist(kernel$prototypes %*% X)), 5 / 6),
    tolerance = 1e-6
  )
  korresp <- fit(
    som_model(som_grid(3, 2)), margin.table(HairEyeColor, c(1, 2))
  )
  expect_equal(
    field_matrix(gradient_field(korresp)),
    naive_field(korresp$model$grid, as.matrix(dist(korresp$prototypes)), 1 / 3)
  )
})

test_that("gradient_field() gives the fields of groups of variables", {
  X <- gradient_data()
  map <- gradient_map(data = X)
  grid <- map$model$grid
  delta <- function(columns) as.matrix(dist(map$prototypes[, columns]))
  ## the field of some variables
  field <- gradient_field(map, variables = c("Petal.Width", "Sepal.Length"))
  expect_identical(names(field), c("unit", "x", "y", "dx", "dy"))
  expect_equal(field_matrix(field), naive_field(grid, delta(c(1, 4)), 5 / 6))
  ## groups, weighted by their shares of the variables
  groups <- list(sepal = 1:2, petal = c("Petal.Length", "Petal.Width"))
  field <- gradient_field(map, sigma = 1.5, variables = groups)
  expect_identical(names(field), c("unit", "x", "y", "dx", "dy", "group"))
  expect_equal(field$group, factor(rep(c("sepal", "petal"), each = 30),
    levels = c("sepal", "petal")
  ))
  expect_equal(field$unit, rep(seq_len(30), 2))
  expect_equal(
    field_matrix(field),
    rbind(
      naive_field(grid, delta(1:2), 1.5) / 2,
      naive_field(grid, delta(3:4), 1.5) / 2
    )
  )
  field <- gradient_field(map, variables = list(1, petal = 3:4))
  expect_equal(levels(field$group), c("group 1", "petal"))
  expect_equal(
    field_matrix(field)[1:30, ], naive_field(grid, delta(1), 5 / 6) / 3
  )
  ## a single group is weighted by 1
  expect_equal(
    field_matrix(gradient_field(map, variables = list(all = 1:4))),
    field_matrix(gradient_field(map))
  )
})

test_that("gradient_field() checks its arguments", {
  X <- gradient_data()
  map <- gradient_map(data = X)
  relational <- gradient_map(data = dist(X))
  sphere <- fit(som_model(som_sphere(1)), X)
  expect_snapshot(
    {
      gradient_field(X)
      gradient_field(map, sigma = 0)
      gradient_field(map, sigma = "1")
      gradient_field(map, neighbourhood = "bubble")
      gradient_field(map, variables = "Petal")
      gradient_field(map, variables = list())
      gradient_field(map, variables = list(1:2, 2:3))
      gradient_field(map, variables = list(a = 1, a = 2))
      gradient_field(relational, variables = 1:2)
      gradient_field(sphere)
    },
    error = TRUE
  )
})

test_that("autoplot() displays the gradient fields", {
  skip_if_not_installed("ggplot2")
  map <- gradient_map()
  field <- gradient_field(map, sigma = 1.2)
  lengths <- sqrt(field$dx^2 + field$dy^2)
  for (form in c("arrows", "borderlines", "both")) {
    data <- ggplot2::fortify(map, type = "gradient", form = form, sigma = 1.2)
    expect_identical(names(data), c(names(field), "length"))
    expect_equal(data[names(field)], field, ignore_attr = TRUE)
    expect_equal(data$length, lengths / max(lengths))
    plot <- ggplot2::autoplot(map, type = "gradient", form = form)
    expect_s3_class(plot, "ggplot")
  }
  ## the arrows by default
  expect_equal(
    ggplot2::fortify(map, type = "gradient"),
    ggplot2::fortify(map, type = "gradient", form = "arrows")
  )
  ## the u-matrix keeps its default form
  expect_equal(
    ggplot2::fortify(map, type = "u_matrix"),
    ggplot2::fortify(map, type = "u_matrix", form = "mean")
  )
  ## groups and their differences
  groups <- list(sepal = 1:2, petal = 3:4)
  data <- ggplot2::fortify(map,
    type = "gradient", variables = groups, neighbourhood = "linear"
  )
  expect_equal(
    data[1:6],
    gradient_field(map, neighbourhood = "linear", variables = groups),
    ignore_attr = TRUE
  )
  expect_equal(
    max(data$length[data$group == "sepal"], data$length[data$group == "petal"]),
    1
  )
  data <- ggplot2::fortify(map,
    type = "gradient", form = "difference", variables = groups
  )
  cells <- grid_cells(map$model$grid)
  expect_identical(names(data), c(names(cells), "difference"))
  unweighted <- 2 * field_matrix(gradient_field(map, variables = groups))
  difference <- sqrt(rowSums((unweighted[1:30, ] - unweighted[31:60, ])^2))
  expect_equal(data$difference, difference[cells$unit])
  ## the super-clusters
  clusters <- super_cluster(map, k = 3)
  expect_equal(
    ggplot2::fortify(clusters, type = "gradient", sigma = 2),
    ggplot2::fortify(map, type = "gradient", sigma = 2)
  )
  expect_snapshot(
    {
      plot <- ggplot2::autoplot(map, type = "gradient", smoothing = 2)
      plot <- ggplot2::autoplot(map, type = "p_matrix", sigma = 2)
      ggplot2::autoplot(map, type = "gradient", form = "mean")
      ggplot2::autoplot(map, type = "gradient", neighbourhood = "bubble")
      ggplot2::autoplot(map, type = "gradient", form = "difference")
      ggplot2::autoplot(map,
        type = "gradient", form = "difference",
        variables = list(1, 2, 3)
      )
    },
    error = TRUE
  )
})

test_that("arrow_shapes() draws the arrows with their heads", {
  shapes <- arrow_shapes(c(0, 1, 2), c(0, 0, 1), c(1, 0, 0.1), c(0, 0, 0))
  expect_equal(
    shapes$shafts,
    data.frame(
      x = c(0, 1, 2), y = c(0, 0, 1), xend = c(0.82, 1, 2.055),
      yend = c(0, 0, 1)
    )
  )
  ## no head for an arrow of length 0; heads 0.18 long at most, 45% of
  ## their arrows, and 0.8 times as wide as long
  expect_equal(shapes$heads$arrow, c(1, 1, 1, 3, 3, 3))
  expect_equal(shapes$heads$x, c(1, 0.82, 0.82, 2.1, 2.055, 2.055))
  expect_equal(
    shapes$heads$y, c(0, 0.072, -0.072, 1, 1 + 0.018, 1 - 0.018)
  )
})

test_that("the gradient fields are drawn", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  map <- gradient_map()
  clusters <- super_cluster(map, k = 3)
  groups <- list(sepal = 1:2, petal = 3:4)
  vdiffr::expect_doppelganger(
    "gradient arrows",
    ggplot2::autoplot(map, type = "gradient")
  )
  vdiffr::expect_doppelganger(
    "gradient borderlines and borders",
    ggplot2::autoplot(clusters, type = "gradient", form = "borderlines")
  )
  vdiffr::expect_doppelganger(
    "gradient groups both",
    ggplot2::autoplot(map, type = "gradient", form = "both", variables = groups)
  )
  vdiffr::expect_doppelganger(
    "gradient difference",
    ggplot2::autoplot(map,
      type = "gradient", form = "difference", variables = groups
    )
  )
})

test_that("som_plotly() and som_girafe() display the gradient fields", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- plotly_map()
  grid <- map$model$grid
  size <- grid$size
  distance <- u_matrix(map)$distance
  field <- gradient_field(map)
  lengths <- sqrt(field$dx^2 + field$dy^2)
  figure <- plotly_built(som_plotly(map, type = "gradient", form = "both"))
  ## the u-matrix in shades of grey
  expect_length(figure$layout$shapes, size)
  limits <- range(distance)
  expect_identical(
    vapply(figure$layout$shapes, `[[`, "", "fillcolor"),
    grDevices::rgb(
      grDevices::colorRamp(c("#F2F2F2", "#8C8C8C"))(
        (distance - limits[1]) / diff(limits)
      ),
      maxColorValue = 255
    )
  )
  traces <- figure$data
  hover <- traces[[length(traces)]]
  expect_equal(unlist(hover$marker$color), distance)
  expect_identical(hover$marker$colorbar$title$text, "distance")
  expect_match(
    unlist(hover$hovertext)[4],
    paste0(
      "<br>mean distance to the neighbours: ", signif(distance[4], 3),
      "<br>gradient: ", signif(lengths[4], 3), "$"
    )
  )
  ## the borderlines in classes of width, then the shafts and the heads
  colours <- vapply(traces[-length(traces)], function(trace) {
    trace$line$color
  }, "")
  n <- length(colours)
  expect_identical(colours, c(rep("#D55E00", n - 2), "#000000", "#000000"))
  widths <- vapply(traces[seq_len(n - 2)], function(trace) {
    trace$line$width
  }, 0)
  expect_true(all(diff(widths) > 0))
  shafts <- traces[[n - 1]]
  scale <- 0.8 / max(lengths)
  shapes <- arrow_shapes(field$x, field$y, scale * field$dx, scale * field$dy)
  expect_equal(unlist(shafts$x)[3 * seq_len(size) - 1], shapes$shafts$xend)
  expect_identical(traces[[n]]$fill, "toself")
  ## the groups, one legend entry each
  groups <- list(sepal = 1:2, petal = 3:4)
  figure <- plotly_built(som_plotly(map, type = "gradient", variables = groups))
  traces <- figure$data[-length(figure$data)]
  expect_identical(
    vapply(traces, `[[`, "", "legendgroup"),
    rep(c("sepal", "petal"), each = 2)
  )
  expect_identical(
    vapply(traces, `[[`, TRUE, "showlegend"), c(TRUE, FALSE, TRUE, FALSE)
  )
  expect_identical(
    vapply(traces, function(trace) trace$line$color, ""),
    rep(c("#0072B2", "#D55E00"), each = 2)
  )
  hover <- figure$data[[length(figure$data)]]
  expect_identical(hover$marker$colorbar$y, 0)
  expect_match(
    unlist(hover$hovertext)[1], "<br>gradient of sepal: .*<br>gradient of petal: "
  )
  ## the differences, as the densities
  figure <- plotly_built(som_plotly(map,
    type = "gradient", form = "difference", variables = groups
  ))
  difference <- ggplot2::fortify(map,
    type = "gradient", form = "difference", variables = groups
  )
  values <- difference$difference[!duplicated(difference$unit)]
  expect_identical(
    vapply(figure$layout$shapes, `[[`, "", "fillcolor"),
    viridis_ref(values)
  )
  ## the super-clusters
  clusters <- super_cluster(map, k = 3)
  figure <- plotly_built(som_plotly(clusters, type = "gradient", k = 3))
  expect_equal(
    unlist(figure$data[[length(figure$data) - 1]]$marker$color), distance
  )
  ## the tooltips of ggiraph
  plot <- som_girafe(map, type = "gradient", tooltip = "value", ggplot = TRUE)
  tips <- unit_tips(map, tip_options("value"), "tooltip")
  layer <- ggplot2::layer_data(plot, length(plot$layers))
  first <- !duplicated(layer$data_id)
  tooltips <- character(size)
  tooltips[as.integer(layer$data_id[first])] <- layer$tooltip[first]
  expect_identical(
    tooltips,
    tip_text(tips, seq_len(size), paste0(
      "mean distance to the neighbours: ", signif(distance, 3),
      "<br>gradient: ", signif(lengths, 3)
    ))
  )
})

test_that("the displays draw fields without vectors", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("plotly")
  map <- gradient_map()
  map$prototypes[] <- 1
  data <- ggplot2::fortify(map, type = "gradient", form = "both")
  expect_equal(data$length, rep(0, 30))
  expect_s3_class(
    ggplot2::autoplot(map, type = "gradient", form = "both"), "ggplot"
  )
  ## the shafts and a single class of borderlines, without heads
  figure <- plotly_built(som_plotly(map, type = "gradient", form = "both"))
  expect_length(figure$data, 3)
})

test_that("the groups of variables have distinct colours", {
  expect_identical(group_colours(2), c("#0072B2", "#D55E00"))
  expect_length(unique(group_colours(7)), 7)
  expect_identical(group_colours(9), hue_colours(9))
})

test_that("som_girafe() gives the differences in the tooltips", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggiraph")
  map <- plotly_map()
  size <- map$model$grid$size
  groups <- list(sepal = 1:2, petal = 3:4)
  plot <- som_girafe(map,
    type = "gradient", form = "difference", variables = groups,
    tooltip = "value", ggplot = TRUE
  )
  data <- ggplot2::fortify(map,
    type = "gradient", form = "difference", variables = groups
  )
  difference <- data$difference[!duplicated(data$unit)]
  tips <- unit_tips(map, tip_options("value"), "tooltip")
  layer <- ggplot2::layer_data(plot, length(plot$layers))
  first <- !duplicated(layer$data_id)
  tooltips <- character(size)
  tooltips[as.integer(layer$data_id[first])] <- layer$tooltip[first]
  expect_identical(
    tooltips,
    tip_text(tips, seq_len(size), fill_value(difference, "difference"))
  )
})
