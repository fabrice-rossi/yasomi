## the angle between two points of the unit sphere, naively
naive_angle <- function(a, b) {
  acos(min(1, max(-1, sum(a * b))))
}

## the adjacency matrix of the edges of a triangulation, naively
naive_adjacency <- function(triangles, n) {
  adjacency <- matrix(FALSE, n, n)
  for (k in seq_len(nrow(triangles))) {
    corners <- triangles[k, ]
    for (i in 1:3) {
      for (j in 1:3) {
        if (i != j) {
          adjacency[corners[i], corners[j]] <- TRUE
        }
      }
    }
  }
  adjacency
}

## the area of a polygon (shoelace formula)
polygon_area <- function(x, y) {
  following <- c(seq_along(x)[-1], 1L)
  abs(sum(x * y[following] - x[following] * y)) / 2
}

sphere_data <- function() {
  withr::with_seed(2, matrix(rnorm(300), 100, 3) %*% diag(c(3, 2, 1)))
}

test_that("som_sphere() builds a geodesic grid (#93)", {
  for (f in 1:5) {
    grid <- som_sphere(f)
    expect_s3_class(grid, "som_grid")
    expect_equal(grid$size, 10 * f^2 + 2)
    expect_equal(nrow(grid$triangles), 20 * f^2)
    expect_equal(rowSums(grid$sphere^2), rep(1, grid$size))
    # 12 units with five neighbours, the others with six
    adjacency <- naive_adjacency(grid$triangles, grid$size)
    degrees <- rowSums(adjacency)
    expect_identical(sum(degrees == 5), 12L)
    expect_true(all(degrees[degrees != 5] == 6))
    # the units from north to south, from west to east in each ring
    expect_true(all(diff(round(grid$sphere[, 3], 9)) <= 0))
    expect_equal(grid$sphere[1, ], c(0, 0, 1))
    expect_equal(grid$sphere[grid$size, ], c(0, 0, -1))
    # scaled great-circle distances
    naive <- matrix(0, grid$size, grid$size)
    for (i in seq_len(grid$size)) {
      for (j in seq_len(grid$size)) {
        naive[i, j] <- naive_angle(grid$sphere[i, ], grid$sphere[j, ])
      }
    }
    scale <- 1 / mean(naive[upper.tri(naive) & adjacency])
    expect_equal(grid$dist, naive * scale, ignore_attr = TRUE)
    expect_identical(dimnames(grid$dist), list(
      as.character(seq_len(grid$size)), as.character(seq_len(grid$size))
    ))
    expect_equal(mean(grid$dist[upper.tri(naive) & adjacency]), 1)
    # the antipodal units are at the size of the sphere
    expect_equal(grid$diam, pi * scale)
    expect_equal(max(grid$dist), grid$diam)
    expect_identical(grid$topology, "geodesic")
    expect_identical(grid$subdivisions, as.integer(f))
    expect_true(is.na(grid$xdim) && is.na(grid$ydim))
  }
  # the icosahedron
  icosahedron <- som_sphere(1)
  pairs <- neighbour_pairs(icosahedron)
  expect_identical(nrow(pairs), 30L)
  expect_equal(icosahedron$dist[pairs], rep(1, 30))
  # the edges of a finer sphere vary a little
  pairs <- neighbour_pairs(som_sphere(8))
  expect_true(all(abs(som_sphere(8)$dist[pairs] - 1) < 0.21))
  expect_error(som_sphere(0))
  expect_error(som_sphere(1.5))
})

test_that("the vertices of a sphere are those of a sphere half as fine (#93)", {
  grid <- som_sphere(3)
  finer <- sphere_finer(grid)
  expect_identical(finer$grid$size, som_sphere(6)$size)
  expect_equal(finer$grid$sphere[finer$units, ], grid$sphere)
  # the point between two neighbours is a neighbour of both, near the
  # middle of the arc between them
  pairs <- neighbour_pairs(grid)
  middles <- grid$sphere[pairs[, 1], ] + grid$sphere[pairs[, 2], ]
  middles <- middles / sqrt(rowSums(middles^2))
  between <- finer$grid$sphere[finer$pairs, ]
  expect_true(all(rowSums(between * middles) > cos(0.02)))
  expect_identical(anyDuplicated(finer$pairs), 0L)
  # on the same map
  expect_equal(finer$grid$pts[finer$units, ], grid$pts)
})

test_that("Equal Earth projects as PROJ does (#93)", {
  skip_if_not_installed("sf")
  lon <- seq(-179, 179, length.out = 23)
  lat <- seq(-89, 89, length.out = 23)
  ours <- equal_earth(lon * pi / 180, lat * pi / 180)
  theirs <- sf::sf_project("+proj=longlat +R=1", "+proj=eqearth +R=1",
    cbind(lon, lat),
    warn = FALSE
  )
  expect_equal(ours, unname(theirs[, 1:2]), tolerance = 1e-6)
})

test_that("the map of a sphere has neighbours at distance 1 (#93)", {
  grid <- som_sphere(4)
  pairs <- neighbour_pairs(grid)
  angles <- sphere_lonlat(grid, grid$sphere)
  same_side <- abs(angles$lon[pairs[, 1]] - angles$lon[pairs[, 2]]) < pi / 2
  steps <- grid$pts[pairs[same_side, 1], ] - grid$pts[pairs[same_side, 2], ]
  expect_equal(stats::median(sqrt(rowSums(steps^2))), 1)
  expect_identical(colnames(grid$pts), c("x", "y"))
  # the poles at the top and the bottom of the map, in its middle
  expect_equal(unname(grid$pts[1, "x"]), 0)
  expect_equal(grid$pts[grid$size, "y"], -grid$pts[1, "y"])
  # the copies across the edge of the map, at the same latitude, are as
  # close to the units as the neighbours on the same side, except around
  # the poles, which Equal Earth draws as lines
  shift <- attr(pairs, "shift")
  across <- rowSums(abs(shift)) > 0
  expect_true(any(across))
  expect_true(all(abs(shift[across, 1]) > 10))
  expect_true(all(shift[across, 2] == 0))
  poles <- pairs[, 1] %in% pole_units(grid)
  copies <- grid$pts[pairs[, 2], ] + shift
  steps <- sqrt(rowSums((grid$pts[pairs[, 1], ] - copies)^2))
  expect_lte(max(steps[across & !poles]), max(steps[!across & !poles]))
  expect_identical(pole_units(grid), c(1L, grid$size))
  # the units on the edge of the map are on its right edge
  expect_true(any(angles$lon == pi))
  expect_false(any(angles$lon < -pi + 1e-6))
})

test_that("the units on the edge of a sphere are on its right edge (#93)", {
  ## atan2() of a point on the edge, from different math libraries
  ulp <- 2 * pi * .Machine$double.eps
  edge <- c(pi, pi - ulp, pi + ulp, -pi, -pi + ulp, -pi - ulp)
  expect_identical(edge_longitudes(edge), rep(pi, 6))
  inside <- c(pi - 1e-8, -pi + 1e-8, 0, 1, -1)
  expect_identical(edge_longitudes(inside), inside)
})

test_that("with_projection() changes the map of a sphere (#93)", {
  grid <- som_sphere(3)
  polar <- with_projection(grid, centre = c(0, 90))
  expect_identical(polar$dist, grid$dist)
  expect_identical(polar$projection$centre, c(0, 90))
  # the north pole at the centre of the map, the north of the map on the
  # equator
  expect_equal(unname(polar$pts[1, ]), c(0, 0))
  expect_identical(pole_units(polar)[1], which.min(grid$sphere[, 1]))
  X <- sphere_data()
  map <- fit(som_model(grid), X)
  moved <- with_projection(map, centre = c(90, 0))
  expect_identical(moved$prototypes, map$prototypes)
  expect_identical(
    moved$model$grid$pts, with_projection(grid, centre = c(90, 0))$pts
  )
  expect_error(
    with_projection(som_grid(3, 2)),
    class = "yasomi_error_unsupported"
  )
  expect_snapshot(error = TRUE, {
    som_sphere(2, projection = "mollweide")
    som_sphere(2, projection = 1)
    som_sphere(2, projection = "+proj=moll +lon_0=90")
    som_sphere(2, centre = c(0, 100))
    with_projection(map, centre = 1)
  })
})

test_that("som_sphere() projects with PROJ (#93)", {
  skip_if_not_installed("sf")
  grid <- som_sphere(3, projection = "+proj=moll")
  expect_true(all(is.finite(grid$pts)))
  expect_identical(grid$projection$name, "+proj=moll")
  # +over keeps the cells across the edge whole
  over <- som_sphere(3, projection = "+proj=moll +over")
  expect_equal(over$pts, grid$pts)
  cells <- grid_cells(grid)
  expect_gt(max(cells$x), max(sphere_outline(grid)[, 1]))
  # a projection of a hemisphere does not show the whole sphere
  expect_error(
    som_sphere(3, projection = "+proj=ortho"),
    class = "yasomi_error_unsupported"
  )
})

test_that("the cells of a sphere cover its map (#93)", {
  grid <- som_sphere(4)
  cells <- grid_cells(grid)
  expect_identical(unique(cells$unit), seq_len(grid$size))
  vertices <- table(cells$unit)
  poles <- pole_units(grid)
  # the pentagons of the 12 vertices of the icosahedron, the cells of the
  # poles cut into bands
  expect_identical(sum(vertices[-poles] == 5), 10L)
  expect_true(all(vertices[-poles] %in% 5:6))
  expect_true(all(vertices[poles] == 9))
  # Equal Earth keeps the areas: the cells fill the area of the sphere
  areas <- vapply(split(cells, cells$unit), function(cell) {
    polygon_area(cell$x, cell$y)
  }, numeric(1))
  scale <- grid$projection$scale
  expect_equal(sum(areas), 4 * pi * scale^2, tolerance = 0.01)
  # each unit is in its cell (the units of the poles are on their edge)
  for (unit in setdiff(seq_len(grid$size), poles)) {
    cell <- cells[cells$unit == unit, ]
    expect_true(
      inside_polygon(grid$pts[unit, , drop = FALSE], cbind(cell$x, cell$y))
    )
  }
  # shrunk cells, and missing ones
  scales <- rep(c(0.5, NA, 0), length.out = grid$size)
  small <- grid_cells(grid, scale = scales)
  expect_identical(unique(small$unit), which(!is.na(scales)))
  empty <- small[small$unit %in% which(scales == 0), ]
  expect_equal(empty$x, grid$pts[empty$unit, "x"])
  # the south pole on the map centred on the north pole
  polar <- grid_cells(with_projection(grid, centre = c(0, -90)))
  expect_identical(unique(polar$unit), seq_len(grid$size))
})

test_that("the borders and the segments of a sphere wrap (#93)", {
  grid <- som_sphere(3)
  pairs <- neighbour_pairs(grid)
  sides <- grid_borders(grid, seq_len(grid$size))
  # every pair of neighbours, twice across the edge of the map
  across <- rowSums(abs(attr(pairs, "shift"))) > 0
  expect_identical(nrow(sides), nrow(pairs) + sum(across))
  expect_identical(
    unique(paste(sides$from, sides$to)),
    paste(pairs[, 1], pairs[, 2])
  )
  # a side has the length of the side of a cell, longer around the poles
  lengths <- sqrt((sides$xend - sides$x)^2 + (sides$yend - sides$y)^2)
  poles <- sides$from %in% pole_units(grid) | sides$to %in% pole_units(grid)
  expect_lt(max(lengths[!poles]), 1.2)
  expect_lt(max(lengths), 2)
  expect_identical(nrow(grid_borders(grid, rep(1, grid$size))), 0L)
  # the segments across the edge stop at the outline (where a unit on the
  # edge has none)
  segments <- wrapped_segments(grid, pairs[, 1], pairs[, 2])
  expect_identical(unique(segments$pair), seq_len(nrow(pairs)))
  expect_lte(nrow(segments), nrow(pairs) + sum(across))
  outline <- sphere_outline(grid)
  ends <- cbind(c(segments$x, segments$xend), c(segments$y, segments$yend))
  expect_true(all(inside_polygon(ends * (1 - 1e-6), outline)))
  expect_identical(nrow(wrapped_segments(grid, integer(), integer())), 0L)
  # a graph across the edge
  X <- sphere_data()
  map <- fit(som_model(grid), X)
  used <- unique(map$unit)
  far <- used[which.min(grid$pts[used, 1])]
  other <- used[which.max(grid$pts[used, 1])]
  edges <- cbind(which(map$unit == far)[1], which(map$unit == other)[1])
  graph <- project_graph(map, edges)
  segments <- graph_segments(graph)
  expect_lt(max(abs(segments$xend - segments$x)), 5)
  expect_true(all(inside_polygon(
    cbind(c(segments$x, segments$xend), c(segments$y, segments$yend)) *
      (1 - 1e-6),
    outline
  )))
})

test_that("clip_convex() and clip_segments() clip to a convex polygon (#93)", {
  square <- cbind(c(0, 1, 1, 0), c(0, 0, 1, 1))
  triangle <- cbind(c(0.25, 1.25, 0.25), c(0.25, 0.25, 1.25))
  clipped <- clip_convex(triangle, square)
  expect_equal(polygon_area(clipped[, 1], clipped[, 2]), 0.5625 - 0.125)
  expect_identical(nrow(clip_convex(triangle + 5, square)), 0L)
  expect_equal(clip_convex(square * 0.5, square), square * 0.5)
  segments <- data.frame(
    x = c(0.5, 2, -1, 2), y = c(0.5, 2, 0.5, 0), xend = c(1.5, 3, 2, 2),
    yend = c(0.5, 3, 0.5, 1)
  )
  clipped <- clip_segments(segments, square)
  expect_equal(clipped$x, c(0.5, 0))
  expect_equal(clipped$xend, c(1, 1))
  expect_true(inside_polygon(cbind(0.5, 0.5), square))
  expect_false(inside_polygon(cbind(1.5, 0.5), square))
})

test_that("the u-matrix of a sphere uses the neighbours of its units (#93)", {
  grid <- som_sphere(3)
  X <- sphere_data()
  map <- fit(som_model(grid), X)
  adjacency <- naive_adjacency(grid$triangles, grid$size)
  prototypes <- as.matrix(dist(map$prototypes))
  mean_form <- u_matrix(map)
  naive <- vapply(seq_len(grid$size), function(unit) {
    mean(prototypes[unit, adjacency[unit, ]])
  }, numeric(1))
  expect_equal(mean_form$distance, naive)
  expect_equal(cbind(mean_form$x, mean_form$y), unname(grid$pts))
  full <- u_matrix(map, form = "full")
  pairs <- neighbour_pairs(grid)
  expect_identical(nrow(full), grid$size + nrow(pairs))
  expect_equal(full$distance[-seq_len(grid$size)], prototypes[pairs])
  expect_true(all(is.na(full$unit[-seq_len(grid$size)])))
  # the smooth surface, missing outside the map
  surface <- distance_surface(map, nx = 41, ny = 21)
  expect_identical(nrow(surface), 41L * 21L)
  outline <- sphere_outline(grid)
  inside <- inside_polygon(cbind(surface$x, surface$y), outline)
  expect_identical(is.na(surface$distance), !inside)
  expect_equal(range(surface$x), range(outline[, 1]))
  # on finer spheres too, with the default nodes
  for (f in c(4, 8)) {
    finer <- fit(som_model(som_sphere(f)), sphere_data())
    surface <- distance_surface(finer)
    inside <- inside_polygon(
      cbind(surface$x, surface$y), sphere_outline(finer$model$grid)
    )
    expect_identical(is.na(surface$distance), !inside)
  }
  sides <- apply(outline, 2, function(x) diff(range(x)))
  expect_identical(surface_nodes(grid, 2), 2 * ceiling(sides) + 1)
  # the cells of the values
  skip_if_not_installed("ggplot2")
  cells <- ggplot2::fortify(map, type = "u_matrix", form = "full")
  expect_identical(sort(unique(cells$cell)), seq_len(nrow(full)))
  expect_equal(cells$distance, full$distance[cells$cell])
  polygons <- ggplot2::fortify(map, type = "u_matrix", form = "polygon")
  expect_identical(unique(polygons$cell), seq_len(grid$size))
  expect_equal(
    as.vector(table(polygons$cell)), as.vector(rowSums(adjacency))
  )
})

test_that("maps are fitted on a sphere (#93)", {
  grid <- som_sphere(2)
  X <- sphere_data()
  model <- som_model(grid)
  map <- fit(model, X)
  expect_s3_class(map, "som_numeric")
  # the PCA initialisation on the ellipsoid of the first three axes
  pca <- prcomp(X)
  initial <- init_pca(X, grid, NULL)$prototypes
  scores <- sweep(initial, 2, pca$center) %*% pca$rotation
  # (the standard deviations of prcomp() have the denominator n - 1)
  sdev <- pca$sdev * sqrt((nrow(X) - 1) / nrow(X))
  expect_equal(abs(scores), abs(2 * sweep(grid$sphere, 2, sdev, "*")),
    ignore_attr = TRUE
  )
  # data of two variables flatten it
  flat <- init_pca(X[, 1:2], grid, NULL)$prototypes
  expect_identical(dim(flat), c(grid$size, 2L))
  # the R version gives the same map
  slow <- fit_som_r(update(model, algorithm = som_batch("stepwise")), X)
  stepwise <- fit(update(model, algorithm = som_batch("stepwise")), X)
  expect_equal(stepwise$prototypes, slow$prototypes, ignore_attr = TRUE)
  # the three types of data give the same map
  relational <- fit(model, dist(X))
  kernel <- fit(model, as_kernel_matrix(tcrossprod(X)))
  expect_identical(relational$unit, map$unit)
  expect_identical(kernel$unit, map$unit)
  online <- fit(update(model, algorithm = som_online()), X)
  expect_identical(nrow(online$prototypes), grid$size)
  # the neighbours on the sphere for the topographic error
  pred <- predict(map, X, second_unit = TRUE)
  adjacency <- naive_adjacency(grid$triangles, grid$size)
  separated <- !adjacency[cbind(pred$.unit, pred$.second_unit)]
  expect_equal(topographic_error(map), mean(separated))
  # Letrémy's radii from the size of the sphere
  letremy <- som_model(grid, decrease = "letremy")
  expect_identical(letremy$max_radius, floor(grid$diam / 2))
  # contiguous super-clusters
  clusters <- super_cluster(map, k = 4, contiguous = TRUE)
  for (group in unique(clusters$cluster)) {
    units <- which(clusters$cluster == group)
    reached <- units[1]
    repeat {
      touched <- colSums(adjacency[reached, units, drop = FALSE]) > 0
      more <- union(reached, units[touched])
      if (length(more) == length(reached)) break
      reached <- more
    }
    expect_setequal(reached, units)
  }
})

test_that("a sphere is described (#93)", {
  expect_snapshot({
    som_sphere(1)
    som_sphere(3)
  })
  tuned <- som_tune(som_model(som_grid(3, 3)), sphere_data(),
    grid = list(som_grid(3, 3), som_sphere(2))
  )
  expect_identical(
    tuned$results$grid, c("3 x 3 rectangular", "sphere (42 units)")
  )
  expect_identical(wrap_shape(som_sphere(2)), "sphere")
})

test_that("the displays of a sphere are stable (#93)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  grid <- som_sphere(3)
  map <- fit(som_model(grid), sphere_data())
  vdiffr::expect_doppelganger(
    "sphere-grid", ggplot2::autoplot(grid, labels = TRUE)
  )
  vdiffr::expect_doppelganger("sphere-hits", ggplot2::autoplot(map))
  vdiffr::expect_doppelganger(
    "sphere-u-matrix-full",
    ggplot2::autoplot(map, type = "u_matrix", form = "full")
  )
  vdiffr::expect_doppelganger(
    "sphere-u-matrix-polygon",
    ggplot2::autoplot(map, type = "u_matrix", form = "polygon")
  )
  vdiffr::expect_doppelganger(
    "sphere-super-clusters",
    ggplot2::autoplot(super_cluster(map, k = 4))
  )
  vdiffr::expect_doppelganger(
    "sphere-polar", ggplot2::autoplot(with_projection(map, centre = c(0, 90)))
  )
})

test_that("the smooth u-matrix of a sphere stops at its outline (#93)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("vdiffr")
  map <- fit(som_model(som_sphere(3)), sphere_data())
  surface <- sphere_surface(prototype_distances(map), 81, 41, sigma = 0.3)
  contours <- sphere_contours(surface, map$model$grid)
  outline <- sphere_outline(map$model$grid)
  expect_true(all(inside_polygon(
    cbind(contours$x, contours$y) * (1 - 1e-6), outline
  )))
  data <- ggplot2::fortify(map, type = "u_matrix", form = "smooth")
  expect_identical(names(data), c("x", "y", "distance"))
  # each ring starts at its leftmost vertex, without repeated vertices, and
  # the rings of a band are numbered in the order of their first vertices
  rings <- split(contours, list(contours$group, contours$subgroup),
    drop = TRUE
  )
  for (ring in rings) {
    points <- cbind(ring$x, ring$y)
    steps <- abs(points - points[c(2:nrow(points), 1), ])
    expect_true(all(apply(steps, 1, max) > 1e-8))
    expect_identical(
      order(round(ring$x, 6), round(ring$y, 6))[1], 1L
    )
  }
  starts <- contours[!duplicated(contours[c("group", "subgroup")]), ]
  for (group in unique(starts$group)) {
    first <- starts[starts$group == group, ]
    expect_identical(first$subgroup, seq_len(nrow(first)))
    expect_false(is.unsorted(round(first$x, 6)))
  }
  # values moved by a few ulps give the same rings
  for (k in c(-4, -1, 1, 4)) {
    moved <- surface
    moved$distance <- moved$distance * (1 + k * .Machine$double.eps)
    moved <- sphere_contours(moved, map$model$grid)
    columns <- c("level", "group", "subgroup")
    expect_identical(moved[columns], contours[columns])
    expect_equal(moved[c("x", "y")], contours[c("x", "y")], tolerance = 1e-9)
  }
  # repeated vertices, the last one as the first
  ring <- rbind(c(0, 0), c(0, 0), c(1, 0), c(1, 1e-12), c(0, 1), c(0, 0))
  expect_identical(
    distinct_vertices(ring, 1e-9), rbind(c(0, 0), c(1, 0), c(0, 1))
  )
  expect_identical(
    canonical_ring(rbind(c(1, 0), c(0, 1), c(0, 0)), 1e-9),
    rbind(c(0, 0), c(1, 0), c(0, 1))
  )
  # same polygons start elsewhere with libc++ (macOS) than with libstdc++
  skip_on_os("mac")
  small <- fit(som_model(som_sphere(2)), sphere_data())
  vdiffr::expect_doppelganger(
    "sphere-u-matrix-smooth-borders",
    ggplot2::autoplot(super_cluster(small, k = 3),
      type = "u_matrix",
      form = "smooth"
    )
  )
})

test_that("the plotly displays of a sphere are built (#93)", {
  skip_if_not_installed("plotly")
  map <- fit(som_model(som_sphere(2)), sphere_data())
  for (type in c("hits", "u_matrix", "components")) {
    plotly_built(som_plotly(map, type = type))
  }
  # the smooth u-matrix under a mask around the map, with the levels of the
  # values on the map
  built <- plotly_built(som_plotly(map, type = "u_matrix", form = "smooth"))
  mask <- built$layout$shapes[[1]]
  expect_identical(mask$fillrule, "evenodd")
  expect_identical(mask$layer, "above")
  expect_match(mask$path, "^M[^M]+ZM[^M]+Z$")
  contour <- built$data[[1]]
  nodes <- surface_nodes(map$model$grid, 10)
  surface <- sphere_surface(
    prototype_distances(map), nodes[1], nodes[2],
    sigma = 0.3
  )
  breaks <- pretty(range(surface$distance[surface$inside]), 10)
  expect_identical(contour$contours$start, breaks[1])
  expect_equal(contour$contours$size, breaks[2] - breaks[1])
  expect_false(contour$autocontour)
  expect_false(anyNA(unlist(contour$z)))
})

test_that("the rings of the cells do not depend on the rounding (#93)", {
  grid <- som_sphere(4)
  centres <- triangle_centres(grid$sphere, grid$triangles)
  rings <- unit_rings(grid$sphere, grid$triangles, centres)
  expect_true(all(vapply(rings, function(r) r[1] == min(r), logical(1))))
  # anticlockwise seen from outside
  for (u in c(1, 17, grid$size)) {
    ring <- centres[rings[[u]], ]
    following <- c(seq_len(nrow(ring))[-1], 1L)
    turn <- cross_products(ring, ring[following, ]) %*% grid$sphere[u, ]
    expect_true(all(turn > 0))
  }
  # the same rings from slightly different centres
  noise <- withr::with_seed(3, matrix(rnorm(length(centres)), ncol = 3))
  expect_identical(
    unit_rings(grid$sphere, grid$triangles, centres + 1e-12 * noise), rings
  )
})

test_that("the polygons of the distances do not depend on the rounding (#93)", {
  grid <- som_sphere(3)
  pairs <- neighbour_pairs(grid)
  relative <- seq(0, 1, length.out = nrow(pairs))
  polygons <- sphere_distance_polygons(grid, pairs, relative)
  # each polygon starts at its neighbour of smallest index, half-way to it
  first <- polygons[!duplicated(polygons$cell), ]
  neighbours <- split(
    c(pairs[, 2], pairs[, 1]), factor(c(pairs[, 1], pairs[, 2]))
  )
  smallest <- vapply(neighbours, min, numeric(1))
  step <- grid$pts[smallest, ] + sphere_shifts(grid, first$cell, smallest) -
    grid$pts[first$cell, ]
  reach <- cbind(first$x, first$y) - grid$pts[first$cell, ]
  expect_equal(reach[, 1] * step[, 2] - reach[, 2] * step[, 1], rep(0, 92))
  # the same polygons from slightly different positions
  noise <- withr::with_seed(4, matrix(rnorm(2 * grid$size), ncol = 2))
  moved <- grid
  moved$pts <- grid$pts + 1e-13 * noise
  expect_equal(
    sphere_distance_polygons(moved, pairs, relative), polygons,
    tolerance = 1e-10
  )
})
