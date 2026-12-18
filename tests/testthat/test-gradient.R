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

## the tangent vectors of a field on a sphere
tangent_matrix <- function(field) {
  unname(as.matrix(field[c("tx", "ty", "tz")]))
}

## the field of a sphere, a pair of units at a time: the tangent direction
## of unit j at unit i, in the frame of tangent_basis(), none towards the
## antipode; the components along six axes spread over half a turn,
## averaged into a tangent vector
naive_sphere_field <- function(grid, delta, sigma,
                               neighbourhood = "gaussian") {
  p <- grid$sphere
  basis <- tangent_basis(p)
  n <- grid$size
  field <- matrix(0, n, 3)
  for (i in seq_len(n)) {
    e1 <- basis$e1[i, ]
    e2 <- basis$e2[i, ]
    for (theta in (0:5) * pi / 6) {
      rho <- c(plus = 0, minus = 0)
      omega <- rho
      for (j in seq_len(n)[-i]) {
        tangent <- p[j, ] - sum(p[i, ] * p[j, ]) * p[i, ]
        if (sqrt(sum(tangent^2)) < 1e-9) next
        alpha <- atan2(sum(tangent * e2), sum(tangent * e1))
        w <- naive_kernel(grid$dist[i, j], sigma, neighbourhood) *
          cos(alpha - theta)
        side <- if (w > 0) "plus" else "minus"
        omega[[side]] <- omega[[side]] + abs(w)
        rho[[side]] <- rho[[side]] + abs(w) * delta[i, j]
      }
      total <- sum(rho)
      a <- if (total == 0) {
        0
      } else {
        (rho[["minus"]] * omega[["plus"]] - rho[["plus"]] * omega[["minus"]]) /
          total
      }
      field[i, ] <- field[i, ] + a * (cos(theta) * e1 + sin(theta) * e2) / 3
    }
  }
  field
}

## the direction on the map of the chord of each tangent vector: towards
## the image of the point half an edge away along its great circle
naive_chords <- function(grid, vectors) {
  t(vapply(seq_len(grid$size), function(i) {
    p <- grid$sphere[i, ]
    length <- sqrt(sum(vectors[i, ]^2))
    if (length == 0) {
      return(c(0, 0))
    }
    step <- 0.5 * pi / grid$diam
    point <- p * cos(step) + vectors[i, ] / length * sin(step)
    lon <- sphere_lonlat(grid, rbind(p))$lon
    offset <- drop(sphere_map(grid, rbind(point), around = lon)) - grid$pts[i, ]
    unname(offset / sqrt(sum(offset^2)) * length)
  }, numeric(2)))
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

test_that("the fields of a large map are computed by blocks of units (#162)", {
  # more than 1024 units: two blocks of rows
  map <- gradient_map(som_grid(40, 30, wrap = "both"), max_radius = 3)
  grid <- map$model$grid
  sigma <- default_sigma(grid)
  full <- field_vectors(
    unname(as.matrix(prototype_distances(map))),
    field_weights(grid, sigma, "gaussian")
  )
  blocks <- field_values(map, sigma, "gaussian", NULL)$vectors[[1]]
  expect_identical(blocks, full)
  # the rows of the weights are those of the whole matrices
  rows <- c(5, 900, 1100)
  some <- field_weights(grid, sigma, "linear", rows)
  all <- field_weights(grid, sigma, "linear")
  expect_identical(some$u, all$u[rows, ])
  expect_identical(some$v, all$v[rows, ])
})

test_that("gradient_field() computes the fields of spheres with six axes", {
  X <- gradient_data()
  map <- gradient_map(som_sphere(2), X)
  grid <- map$model$grid
  delta <- as.matrix(dist(map$prototypes))
  field <- gradient_field(map)
  expect_identical(
    names(field), c("unit", "x", "y", "dx", "dy", "tx", "ty", "tz")
  )
  expect_equal(cbind(field$x, field$y), grid$pts, ignore_attr = TRUE)
  ## one sixth of the diameter, half a great circle
  expect_equal(attr(field, "sigma"), grid$diam / 6)
  vectors <- tangent_matrix(field)
  expect_equal(vectors, naive_sphere_field(grid, delta, grid$diam / 6))
  ## tangent to the sphere
  expect_equal(rowSums(vectors * grid$sphere), rep(0, grid$size))
  for (neighbourhood in c("linear", "zero_one")) {
    expect_equal(
      tangent_matrix(gradient_field(map,
        sigma = 1.3, neighbourhood = neighbourhood
      )),
      naive_sphere_field(grid, delta, 1.3, neighbourhood)
    )
  }
  ## drawn by their chords, none at the units of the bands of the poles
  chords <- naive_chords(grid, vectors)
  poles <- pole_units(grid)
  chords[poles, ] <- 0
  expect_equal(field_matrix(field), chords)
  expect_true(all(sqrt(rowSums(vectors[poles, ]^2)) > 0))
  ## another projection draws the same vectors otherwise
  moved <- gradient_field(with_projection(map, centre = c(40, 30)))
  expect_equal(tangent_matrix(moved), vectors)
  expect_false(isTRUE(all.equal(field_matrix(moved), field_matrix(field))))
  ## the groups of variables
  groups <- list(sepal = 1:2, petal = 3:4)
  field <- gradient_field(map, variables = groups)
  expect_identical(levels(field$group), c("sepal", "petal"))
  expect_equal(
    tangent_matrix(field)[1:42, ],
    naive_sphere_field(
      grid, as.matrix(dist(map$prototypes[, 1:2])),
      grid$diam / 6
    ) / 2
  )
})

test_that("the fields of a sphere turn with it", {
  X <- gradient_data()
  map <- gradient_map(som_sphere(3), X)
  grid <- map$model$grid
  p <- grid$sphere
  ## the turn of 72 degrees about the axis of the poles of the icosahedron
  ## permutes the units
  turn <- matrix(
    c(cospi(0.4), sinpi(0.4), 0, -sinpi(0.4), cospi(0.4), 0, 0, 0, 1), 3
  )
  turned <- p %*% t(turn)
  image <- max.col(turned %*% t(p))
  expect_equal(p[image, ], turned)
  expect_setequal(image, seq_len(grid$size))
  rotated <- map
  rotated$prototypes[image, ] <- map$prototypes
  vectors <- tangent_matrix(gradient_field(map))
  expected <- vectors %*% t(turn)
  result <- tangent_matrix(gradient_field(rotated))[image, ]
  ## exactly away from the poles, where the frames turn with the sphere;
  ## near the poles, the frames do not turn, and six axes depend little
  ## on the frame
  polar <- abs(p[, 3]) >= 0.9
  expect_equal(result[!polar, ], expected[!polar, ])
  longest <- max(sqrt(rowSums(vectors^2)))
  expect_lt(max(sqrt(rowSums((result - expected)[polar, ]^2))), 0.02 * longest)
})

test_that("the vectors of a sphere point away from the dissimilar side", {
  map <- gradient_map(som_sphere(4))
  grid <- map$model$grid
  p <- grid$sphere
  ## two hemispheres of equal prototypes
  map$prototypes <- cbind(as.numeric(p[, 3] > 0), 0, 0, 0)
  vectors <- tangent_matrix(gradient_field(map))
  ## the component of each vector along the meridian, towards the north
  north <- matrix(c(0, 0, 1), grid$size, 3, byrow = TRUE) - p[, 3] * p
  north <- north / sqrt(rowSums(north^2))
  towards <- rowSums(vectors * north)
  between <- abs(p[, 3]) > 0.05 & abs(p[, 3]) < 0.8
  expect_equal(sign(towards[between]), sign(p[between, 3]))
  ## no vector at the poles, around which the other hemisphere is
  ## symmetric; the other units see it on one side only, and the field
  ## shows contrasts, not the size of the gaps: they all have about the
  ## same length
  lengths <- sqrt(rowSums(vectors^2))
  poles <- c(which.max(p[, 3]), which.min(p[, 3]))
  expect_lt(max(lengths[poles]), 1e-6 * max(lengths))
  expect_gt(min(lengths[-poles]), 0.7 * max(lengths))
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
  sphere <- gradient_map(som_sphere(3))
  vdiffr::expect_doppelganger(
    "gradient sphere both",
    ggplot2::autoplot(super_cluster(sphere, k = 3),
      type = "gradient", form = "both"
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

test_that("the displays draw the fields of spheres", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("plotly")
  skip_if_not_installed("ggiraph")
  map <- gradient_map(som_sphere(3))
  grid <- map$model$grid
  poles <- pole_units(grid)
  field <- gradient_field(map)
  vectors <- tangent_matrix(field)
  lengths <- sqrt(rowSums(vectors^2))
  data <- ggplot2::fortify(map, type = "gradient", form = "both")
  expect_identical(names(data), c(names(field), "length"))
  expect_equal(data[names(field)], field, ignore_attr = TRUE)
  ## the lengths of the tangent vectors, also at the units of the bands,
  ## drawn without arrow
  expect_equal(data$length, lengths / max(lengths))
  ## the borderlines: the vectors turned on the sphere, drawn by their
  ## chords, none at the units of the bands, clipped to the outline
  scale <- 0.6 / max(lengths)
  turned <- naive_chords(grid, cross_products(grid$sphere, vectors))
  whole <- data.frame(
    x = field$x - scale * turned[, 1], y = field$y - scale * turned[, 2],
    xend = field$x + scale * turned[, 1], yend = field$y + scale * turned[, 2],
    length = data$length
  )[-poles, ]
  outline <- sphere_outline(grid)
  inside <- inside_polygon(as.matrix(whole[c("x", "y")]), outline) &
    inside_polygon(as.matrix(whole[c("xend", "yend")]), outline)
  expect_false(all(inside))
  expect_equal(
    borderline_segments(data, max(lengths), grid),
    clip_segments(whole, outline)
  )
  ## the differences of two groups, between their tangent vectors
  groups <- list(sepal = 1:2, petal = 3:4)
  difference <- ggplot2::fortify(map,
    type = "gradient", form = "difference", variables = groups
  )
  unweighted <- 2 * tangent_matrix(gradient_field(map, variables = groups))
  units <- seq_len(grid$size)
  expected <- sqrt(rowSums(
    (unweighted[units, ] - unweighted[grid$size + units, ])^2
  ))
  expect_equal(difference$difference, expected[difference$unit])
  ## a dot at the units of the bands, with the arrows only
  geoms <- function(plot) {
    vapply(plot$layers, function(layer) class(layer$geom)[1], "")
  }
  plot <- ggplot2::autoplot(map, type = "gradient")
  dots <- ggplot2::layer_data(plot, which(geoms(plot) == "GeomPoint"))
  expect_equal(cbind(dots$x, dots$y), grid$pts[poles, ], ignore_attr = TRUE)
  plot <- ggplot2::autoplot(map, type = "gradient", form = "borderlines")
  expect_false("GeomPoint" %in% geoms(plot))
  ## the same with plotly, and their meridians in the tooltips
  figure <- plotly_built(som_plotly(map, type = "gradient", tooltip = "value"))
  traces <- figure$data
  markers <- traces[[length(traces) - 1L]]
  expect_identical(markers$mode, "markers")
  expect_equal(unlist(markers$x), unname(grid$pts[poles, 1]))
  turned <- vectors %*% t(grid$projection$rotation)
  longitudes <- round(atan2(turned[, 2], turned[, 1]) * 180 / pi)
  tips <- unlist(traces[[length(traces)]]$hovertext)
  expect_match(tips[poles[1]], paste0(
    "<br>gradient: ", signif(lengths[poles[1]], 3), " \\(towards longitude ",
    longitudes[poles[1]], "\u00b0\\)$"
  ))
  expect_match(tips[2], paste0("<br>gradient: ", signif(lengths[2], 3), "$"))
  figure <- plotly_built(som_plotly(map, type = "gradient", form = "borderlines"))
  expect_false(any(vapply(figure$data, function(trace) {
    identical(trace$mode, "markers") && is.null(trace$hovertext)
  }, TRUE)))
  ## and with ggiraph
  plot <- som_girafe(map, type = "gradient", tooltip = "value", ggplot = TRUE)
  layer <- ggplot2::layer_data(plot, length(plot$layers))
  expect_match(
    layer$tooltip[match(as.character(poles[2]), layer$data_id)],
    paste0("towards longitude ", longitudes[poles[2]], "\u00b0")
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
