#' Spherical prior structure of a self-organising map
#'
#' `som_sphere()` creates a spherical prior structure, a geodesic grid: its
#' units are the vertices of a regular icosahedron whose faces are divided
#' into triangles, each edge into `subdivisions` segments, projected onto a
#' sphere (the GeoSOM of Wu and Takatsuka, 2006). The grid has
#' \eqn{10 f^2 + 2}{10 f^2 + 2} units for \eqn{f} subdivisions (12, 42, 92,
#' 162, 252, ..., 642 for 8, 2562 for 16): twelve of them, the vertices of
#' the icosahedron, have five direct neighbours, all the others six. A
#' sphere has no border: as on a torus (see [som_grid()]), the units on the
#' edges of a sheet are not pulled towards its inside, but a sphere can be
#' shown whole, and its lattice is the most regular one on a closed surface.
#'
#' The units are numbered from the north pole to the south pole, ring of
#' latitude after ring of latitude, from west to east in each ring. The
#' distance between two units is the length of the great circle arc between
#' them, scaled so that the mean distance between direct neighbours is 1, as
#' on the flat grids: the neighbourhood kernels and the radii of the
#' training (see [som_model()]) have the same meaning on a sphere and on a
#' sheet. The distances between direct neighbours vary a little, from 0.8
#' to 1.1 on large spheres. The size of the sphere, `diam`, is the
#' distance between two antipodal points, \eqn{\pi}{pi} times the scale. The
#' measures based on the neighbours of the units use the edges of the
#' triangles. They include the topographic error, the error of Kaski and
#' Lagus, the u-matrix and the contiguous super-clusters. The PCA
#' initialisation lays the sphere on the ellipsoid of the first three
#' principal axes of the data (see [som_init_pca()]).
#'
#' @section Projections:
#' The displays draw the sphere on a flat map, by a map projection of the
#' units and of their cells, the spherical Voronoi cells (hexagons and twelve
#' pentagons): the cell of a unit is the region of the sphere closer to it
#' than to any other unit. The default projection is Equal Earth (Šavrič,
#' Patterson and Jenny, 2019), an equal-area projection of the whole
#' sphere: the cells keep their relative areas. The coordinates of the units
#' on the map, `pts`, are scaled so that the median distance between direct
#' neighbours is 1, as on the flat grids.
#'
#' The map is cut along the meridian opposite to its centre. The cells are
#' drawn whole: a cell on this meridian juts out of the map, and its
#' neighbours across it are on the other edge of the map, as for a cylinder
#' or a torus. The cell that holds a pole is cut along this meridian, as a
#' band along the top or the bottom of the map. `centre` gives the point of
#' the sphere shown at the centre of the map.
#'
#' Other projections are given as PROJ strings, such as `"+proj=moll"`
#' (Mollweide), `"+proj=robin"` (Robinson) or `"+proj=hammer"` (Hammer), and
#' computed by the sf package (suggested), which must be installed; they
#' must show the whole sphere, and are centred by `centre`, not by
#' `+lon_0`. [with_projection()] changes the projection of a grid or of a
#' fitted map, without fitting it again.
#'
#' @param subdivisions the number of segments into which each edge of the
#'   icosahedron is divided (the frequency of the geodesic grid), a positive
#'   integer.
#' @param projection the projection of the displays: `"equal_earth"`
#'   (default) or a PROJ string (see the section "Projections").
#' @param centre the longitude and the latitude, in degrees, of the point of
#'   the sphere at the centre of the map; by default `c(0, 0)`, on the
#'   equator between the first units of the northern rings.
#' @returns An object of class `"som_grid"` (see [som_grid()]), a list with
#'   components
#'
#'   - `pts`: a two-column matrix of the positions of the units on the map,
#'     with columns `x` and `y`;
#'   - `xdim`, `ydim`: `NA`;
#'   - `topology`: `"geodesic"`;
#'   - `distance`: `"great_circle"`;
#'   - `wrap`: `"none"`;
#'   - `size`: the number of units;
#'   - `diam`: the size of the sphere (see Details);
#'   - `dist`: the matrix of the distances between the units;
#'   - `subdivisions`: as in the arguments;
#'   - `sphere`: a three-column matrix of the positions of the units on the
#'     unit sphere, the third axis going from the south pole to the north
#'     pole: the longitude of a point `(x, y, z)` is `atan2(y, x)`, its
#'     latitude `asin(z)`;
#'   - `triangles`: a three-column matrix of the indices of the units at the
#'     corners of each triangle;
#'   - `projection`: the projection of the displays, its `name`, its
#'     `centre`, the `rotation` that brings the centre to the point of
#'     longitude and latitude zero, and the `scale` of the map.
#' @references Wu, Y. and Takatsuka, M. (2006) Spherical self-organizing map
#'   using efficient indexed geodesic data structure, *Neural Networks*,
#'   19(6–7), 900–910.
#'
#'   Šavrič, B., Patterson, T. and Jenny, B. (2019) The Equal Earth map
#'   projection, *International Journal of Geographical Information
#'   Science*, 33(3), 454–465.
#' @family SOM fitting
#' @examples
#' sphere <- som_sphere(4)
#' sphere
#' # twelve units with five neighbours, the others with six
#' table(rowSums(abs(sphere$dist - 1) < 0.2 & sphere$dist > 0))
#' X <- scale(iris[1:4])
#' map <- fit(som_model(sphere), X)
#' map
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' ggplot2::autoplot(map, type = "u_matrix")
#' @export
som_sphere <- function(subdivisions = 4L, projection = "equal_earth",
                       centre = c(0, 0)) {
  check_count(subdivisions)
  check_projection(projection)
  check_centre(centre)
  geodesic <- geodesic_points(subdivisions)
  points <- geodesic$points
  pairs <- triangle_pairs(geodesic$triangles)
  edge_angles <- sphere_angles(
    points[pairs[, 1], , drop = FALSE], points[pairs[, 2], , drop = FALSE]
  )
  scale <- 1 / mean(edge_angles)
  cosines <- tcrossprod(points)
  angles <- acos(pmin(pmax(cosines, -1), 1))
  diag(angles) <- 0
  names <- as.character(seq_len(nrow(points)))
  dist <- angles * scale
  dimnames(dist) <- list(names, names)
  grid <- structure(
    list(
      pts = NULL, xdim = NA_integer_, ydim = NA_integer_,
      topology = "geodesic", distance = "great_circle", wrap = "none",
      size = nrow(points), diam = pi * scale, dist = dist,
      subdivisions = as.integer(subdivisions), sphere = points,
      triangles = geodesic$triangles, projection = NULL
    ),
    class = "som_grid"
  )
  project_sphere(grid, projection, centre)
}

#' Change the projection of a spherical map
#'
#' `with_projection()` changes the projection with which the displays draw
#' a spherical prior structure (see the section "Projections" of
#' [som_sphere()]), or the map fitted on it: the positions of the units on
#' the map and their cells change, not the map itself.
#'
#' @param x a spherical prior structure (see [som_sphere()]) or a map
#'   fitted on one (see [fit()]).
#' @inheritParams som_sphere
#' @returns `x`, drawn with the projection.
#' @family plotting data
#' @examples
#' sphere <- som_sphere(3)
#' # the map centred on the north pole of the sphere
#' polar <- with_projection(sphere, centre = c(0, 90))
#' head(polar$pts)
#' @examplesIf rlang::is_installed(c("sf", "ggplot2"))
#' # Mollweide's projection, with PROJ
#' ggplot2::autoplot(with_projection(sphere, "+proj=moll"))
#' @export
with_projection <- function(x, projection = "equal_earth", centre = c(0, 0)) {
  grid <- data_layer_grid(x)
  if (!is_sphere(grid)) {
    cli::cli_abort(
      c("Only spherical prior structures have a projection.",
        "x" = "{.arg x} is laid out on a {grid$topology} grid.",
        "i" = "Create a spherical prior structure with {.fn som_sphere}."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  check_projection(projection)
  check_centre(centre)
  grid <- project_sphere(grid, projection, centre)
  if (inherits(x, "som_fit")) {
    x$model$grid <- grid
    return(x)
  }
  grid
}

#' Whether a prior structure is a sphere
#'
#' @param grid a prior structure.
#' @returns `TRUE` for a geodesic grid (see [som_sphere()]).
#' @noRd
is_sphere <- function(grid) {
  identical(grid$topology, "geodesic")
}

#' Check a projection of a sphere
#'
#' @param projection `"equal_earth"` or a PROJ string.
#' @param arg,call the argument and the environment of the call, for the
#'   error messages.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_projection <- function(projection, arg = rlang::caller_arg(projection),
                             call = rlang::caller_env()) {
  string <- is.character(projection) && length(projection) == 1L &&
    !is.na(projection)
  valid <- string &&
    (projection == "equal_earth" || startsWith(projection, "+proj="))
  if (!valid) {
    # nolint next: object_usage_linter. Used in a cli message.
    given <- if (string) {
      cli::format_inline("{.val {projection}}")
    } else {
      cli::format_inline("{.obj_type_friendly {projection}}")
    }
    cli::cli_abort(
      c("{.arg {arg}} must be {.val equal_earth} or a PROJ string",
        "x" = "{.arg {arg}} is {given}.",
        "i" = "A PROJ string starts with {.val +proj=}, such as
               {.val +proj=moll}."
      ),
      call = call
    )
  }
  if (grepl("+lon_0", projection, fixed = TRUE)) {
    cli::cli_abort(
      c("{.arg {arg}} must not give a central meridian",
        "x" = "{.arg {arg}} contains {.val +lon_0}.",
        "i" = "Give the centre of the map with {.arg centre}."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Check the centre of the map of a sphere
#'
#' @param centre the longitude and the latitude of the centre, in degrees.
#' @param arg,call the argument and the environment of the call, for the
#'   error messages.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_centre <- function(centre, arg = rlang::caller_arg(centre),
                         call = rlang::caller_env()) {
  pair <- is.numeric(centre) && length(centre) == 2L && all(is.finite(centre))
  if (!pair) {
    cli::cli_abort(
      c("{.arg {arg}} must be a longitude and a latitude, in degrees",
        "x" = "{.arg {arg}} is {.obj_type_friendly {centre}}.",
        "i" = "Give two finite numbers."
      ),
      call = call
    )
  }
  if (abs(centre[2]) > 90) {
    cli::cli_abort(
      c("The latitude of {.arg {arg}} must be between -90 and 90",
        "x" = "It is {.val {centre[2]}}."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Vertices and triangles of a geodesic grid
#'
#' The faces of a regular icosahedron, with a vertex at each pole, are
#' divided into \eqn{f^2} triangles, each edge into \eqn{f} segments (class
#' I geodesic grid), and the vertices are projected onto the unit sphere.
#' Each vertex is computed once, from the icosahedron (its corners), from
#' the ends of an edge in a fixed order (its points) or from its face (its
#' inner points), so that the faces share their vertices exactly; the
#' points of a grid of \eqn{2f} subdivisions with even indices are those of
#' the grid of \eqn{f}.
#'
#' @param subdivisions the number of segments of each edge, \eqn{f}.
#' @returns A list with components `points`, a three-column matrix of the
#'   \eqn{10 f^2 + 2} vertices on the unit sphere, numbered from the north
#'   pole to the south pole, ring after ring, from west to east, and
#'   `triangles`, a three-column matrix of the indices of the vertices of
#'   the \eqn{20 f^2} triangles.
#' @noRd
geodesic_points <- function(subdivisions) {
  f <- as.integer(subdivisions)
  latitude <- atan(1 / 2)
  upper <- 2 * pi * (0:4) / 5
  lower <- upper + pi / 5
  corners <- rbind(
    c(0, 0, 1),
    cbind(
      cos(latitude) * cos(upper), cos(latitude) * sin(upper), sin(latitude)
    ),
    cbind(
      cos(latitude) * cos(lower), cos(latitude) * sin(lower), -sin(latitude)
    ),
    c(0, 0, -1)
  )
  ## the north pole is 1, the upper ring 2:6, the lower ring 7:11 (each
  ## lower corner between two upper ones), the south pole 12
  faces <- do.call(rbind, lapply(1:5, function(i) {
    j <- i %% 5 + 1
    rbind(
      c(1, 1 + i, 1 + j),
      c(1 + i, 6 + i, 1 + j),
      c(1 + j, 6 + i, 6 + j),
      c(12, 6 + j, 6 + i)
    )
  }))
  ## the barycentric coordinates (i, j) of the points of a face, with
  ## weights 1 - (i + j) / f, i / f and j / f on its corners a, b and c
  local <- which(outer(0:f, 0:f, "+") <= f, arr.ind = TRUE) - 1L
  local_index <- matrix(NA_integer_, f + 1L, f + 1L)
  local_index[local + 1L] <- seq_len(nrow(local))
  up <- local[rowSums(local) <= f - 1L, , drop = FALSE]
  down <- local[rowSums(local) <= f - 2L, , drop = FALSE]
  at <- function(i, j) local_index[cbind(i + 1L, j + 1L)]
  local_triangles <- rbind(
    cbind(
      at(up[, 1], up[, 2]), at(up[, 1] + 1L, up[, 2]),
      at(up[, 1], up[, 2] + 1L)
    ),
    cbind(
      at(down[, 1] + 1L, down[, 2]), at(down[, 1] + 1L, down[, 2] + 1L),
      at(down[, 1], down[, 2] + 1L)
    )
  )
  ## the edges of the icosahedron, from their first corner to their second
  edge_ends <- unique(t(apply(
    rbind(faces[, 1:2], faces[, 2:3], faces[, c(1, 3)]), 1, sort
  )))
  edge_key <- paste(edge_ends[, 1], edge_ends[, 2])
  n_inner_edge <- f - 1L
  n_inner_face <- ((f - 1L) * (f - 2L)) %/% 2L
  ## the global index of each point of each face: the 12 corners, then the
  ## points inside the 30 edges, then the points inside the 20 faces
  global <- vector("list", nrow(faces))
  inner_face_start <- 12L + 30L * n_inner_edge
  for (k in seq_len(nrow(faces))) {
    abc <- faces[k, ]
    i <- local[, 1]
    j <- local[, 2]
    index <- rep(NA_integer_, nrow(local))
    index[i == 0L & j == 0L] <- abc[1]
    index[i == f & j == 0L] <- abc[2]
    index[i == 0L & j == f] <- abc[3]
    on_edge <- function(from, to, t) {
      e <- match(paste(min(from, to), max(from, to)), edge_key)
      position <- if (from < to) t else f - t
      12L + (e - 1L) * n_inner_edge + position
    }
    ab <- j == 0L & i > 0L & i < f
    index[ab] <- on_edge(abc[1], abc[2], i[ab])
    ac <- i == 0L & j > 0L & j < f
    index[ac] <- on_edge(abc[1], abc[3], j[ac])
    bc <- i + j == f & i > 0L & j > 0L
    index[bc] <- on_edge(abc[2], abc[3], j[bc])
    inside <- is.na(index)
    index[inside] <- inner_face_start + (k - 1L) * n_inner_face +
      seq_len(sum(inside))
    global[[k]] <- index
  }
  n_points <- 10L * f^2 + 2L
  points <- matrix(NA_real_, n_points, 3)
  points[1:12, ] <- corners
  for (e in seq_len(nrow(edge_ends))) {
    t <- seq_len(n_inner_edge) / f
    if (n_inner_edge > 0L) {
      points[12L + (e - 1L) * n_inner_edge + seq_len(n_inner_edge), ] <-
        outer(1 - t, corners[edge_ends[e, 1], ]) +
        outer(t, corners[edge_ends[e, 2], ])
    }
  }
  triangles <- vector("list", nrow(faces))
  for (k in seq_len(nrow(faces))) {
    abc <- corners[faces[k, ], , drop = FALSE]
    inside <- global[[k]] >= inner_face_start
    if (any(inside)) {
      i <- local[inside, 1] / f
      j <- local[inside, 2] / f
      points[global[[k]][inside], ] <- outer(1 - i - j, abc[1, ]) +
        outer(i, abc[2, ]) + outer(j, abc[3, ])
    }
    triangles[[k]] <- matrix(global[[k]][local_triangles], ncol = 3)
  }
  points <- points / sqrt(rowSums(points^2))
  triangles <- do.call(rbind, triangles)
  ## numbered by rings of latitude, from north to south, then from west to
  ## east
  longitude <- atan2(points[, 2], points[, 1])
  longitude[abs(points[, 3]) > 1 - 1e-12] <- -pi
  order <- order(-round(points[, 3], 9), round(longitude, 9))
  renumber <- integer(n_points)
  renumber[order] <- seq_len(n_points)
  list(
    points = points[order, , drop = FALSE],
    triangles = matrix(renumber[triangles], ncol = 3)
  )
}

#' Pairs of units joined by an edge of a triangulation
#'
#' @param triangles a three-column matrix of indices of units.
#' @returns A two-column integer matrix with one row per edge `i < j`,
#'   sorted by `i` then `j`.
#' @noRd
triangle_pairs <- function(triangles) {
  pairs <- rbind(
    triangles[, 1:2, drop = FALSE], triangles[, 2:3, drop = FALSE],
    triangles[, c(1, 3), drop = FALSE]
  )
  pairs <- cbind(pmin(pairs[, 1], pairs[, 2]), pmax(pairs[, 1], pairs[, 2]))
  pairs <- unique(pairs)
  pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
  matrix(as.integer(pairs), ncol = 2)
}

#' Angles between points of the unit sphere
#'
#' @param a,b three-column matrices of points of the unit sphere, with the
#'   same number of rows.
#' @returns The angles between the rows of `a` and those of `b`, computed
#'   with `atan2()`, accurate for small angles.
#' @noRd
sphere_angles <- function(a, b) {
  cross <- cross_products(a, b)
  atan2(sqrt(rowSums(cross^2)), rowSums(a * b))
}

#' Cross products of the rows of two matrices
#'
#' @param a,b three-column matrices with the same number of rows.
#' @returns The three-column matrix of the cross products of their rows.
#' @noRd
cross_products <- function(a, b) {
  cbind(
    a[, 2] * b[, 3] - a[, 3] * b[, 2],
    a[, 3] * b[, 1] - a[, 1] * b[, 3],
    a[, 1] * b[, 2] - a[, 2] * b[, 1]
  )
}

#' Project the units of a sphere on its map
#'
#' @param grid a spherical prior structure.
#' @param projection `"equal_earth"` or a PROJ string.
#' @param centre the longitude and the latitude of the centre of the map.
#' @param scale `NULL` to scale the map so that the median distance between
#'   direct neighbours is 1, or the scale to use (a finer sphere drawn on
#'   the map of a coarser one).
#' @returns The grid, with `pts` and `projection` set.
#' @noRd
project_sphere <- function(grid, projection, centre, scale = NULL,
                           call = rlang::caller_env()) {
  grid$projection <- list(
    name = projection, centre = centre, rotation = centre_rotation(centre),
    scale = 1
  )
  angles <- sphere_lonlat(grid, grid$sphere)
  raw <- plane_coordinates(angles$lon, angles$lat, projection)
  if (!all(is.finite(raw))) {
    cli::cli_abort(
      c("The projection must show the whole sphere.",
        "x" = "{.val {projection}} does not place every unit on the map."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  if (is.null(scale)) {
    pairs <- triangle_pairs(grid$triangles)
    ## the neighbours on the same side of the edge of the map
    same_side <- abs(angles$lon[pairs[, 1]] - angles$lon[pairs[, 2]]) < pi / 2
    step <- raw[pairs[same_side, 1], , drop = FALSE] -
      raw[pairs[same_side, 2], , drop = FALSE]
    scale <- 1 / stats::median(sqrt(rowSums(step^2)))
  }
  grid$projection$scale <- scale
  pts <- raw * scale
  dimnames(pts) <- list(NULL, c("x", "y"))
  grid$pts <- pts
  grid
}

#' Rotation that brings the centre of the map to longitude and latitude zero
#'
#' @param centre the longitude and the latitude of the centre, in degrees.
#' @returns A 3 x 3 rotation matrix, applied to column vectors.
#' @noRd
centre_rotation <- function(centre) {
  lon <- centre[1] * pi / 180
  lat <- centre[2] * pi / 180
  around_z <- rbind(
    c(cos(lon), sin(lon), 0),
    c(-sin(lon), cos(lon), 0),
    c(0, 0, 1)
  )
  around_y <- rbind(
    c(cos(lat), 0, sin(lat)),
    c(0, 1, 0),
    c(-sin(lat), 0, cos(lat))
  )
  around_y %*% around_z
}

#' Longitudes and latitudes of points of a sphere on its map
#'
#' @param grid a spherical prior structure, with its projection.
#' @param points a three-column matrix of points of the unit sphere.
#' @param around `NULL`, or longitudes (one or one per point) near which the
#'   longitudes are taken, rather than between \eqn{-\pi}{-pi} and
#'   \eqn{\pi}{pi}: the copy of a point across the edge of the map.
#' @returns A list with components `lon` and `lat`, in radians, after the
#'   rotation that brings the centre of the map to zero. A point on the
#'   edge of the map, within rounding errors, is on its right edge
#'   (`edge_longitudes()`).
#' @noRd
sphere_lonlat <- function(grid, points, around = NULL) {
  rotated <- points %*% t(grid$projection$rotation)
  lon <- edge_longitudes(atan2(rotated[, 2], rotated[, 1]))
  lat <- asin(pmin(1, pmax(-1, rotated[, 3])))
  if (!is.null(around)) {
    lon <- around + wrap_angle(lon - around)
  }
  list(lon = lon, lat = lat)
}

#' Longitudes on the edge of a map put on its right edge
#'
#' `atan2()` gives \eqn{\pi}{pi} or \eqn{-\pi}{-pi} to a point on the
#' edge of the map, depending on the sign of a rounding error, and a math
#' library may return a neighbour of the double nearest to \eqn{\pi}{pi}:
#' the longitudes within 1e-9 radian of the edge, on either side, are set
#' to that double, so that the units on the edge are on its right edge on
#' every platform.
#'
#' @param lon longitudes, in radians, between \eqn{-\pi}{-pi} and
#'   \eqn{\pi}{pi} up to rounding errors.
#' @returns `lon`, those within 1e-9 of the edge set to `pi`.
#' @noRd
edge_longitudes <- function(lon) {
  lon[abs(lon) > pi - 1e-9] <- pi
  lon
}

#' Angles brought between minus pi and pi
#'
#' @param angle angles, in radians.
#' @returns The angles plus a multiple of \eqn{2\pi}{2 pi}, in
#'   \eqn{[-\pi, \pi)}{[-pi, pi)}.
#' @noRd
wrap_angle <- function(angle) {
  (angle + pi) %% (2 * pi) - pi
}

#' Coordinates on the map of points of a sphere
#'
#' @param lon,lat the longitudes and latitudes of the points, in radians;
#'   the longitudes may go beyond \eqn{\pm\pi}{+-pi}, for the cells that jut
#'   out of the map.
#' @param projection `"equal_earth"` or a PROJ string.
#' @returns A two-column matrix of coordinates on the map of a sphere of
#'   radius 1, not scaled.
#' @noRd
plane_coordinates <- function(lon, lat, projection) {
  if (projection == "equal_earth") {
    return(equal_earth(lon, lat))
  }
  rlang::check_installed("sf", reason = "to project a sphere with PROJ.")
  to <- if (grepl("+over", projection, fixed = TRUE)) {
    projection
  } else {
    paste(projection, "+over")
  }
  ## +over keeps the longitudes beyond the antimeridian
  projected <- sf::sf_project("+proj=longlat +R=1 +over", to,
    cbind(lon, lat) * 180 / pi,
    keep = TRUE, warn = FALSE
  )
  unname(projected[, 1:2, drop = FALSE])
}

#' Equal Earth projection
#'
#' The projection of Šavrič, Patterson and Jenny (2019), on a sphere of
#' radius 1.
#'
#' @param lon,lat the longitudes and latitudes, in radians.
#' @returns A two-column matrix of coordinates.
#' @noRd
equal_earth <- function(lon, lat) {
  a1 <- 1.340264
  a2 <- -0.081106
  a3 <- 0.000893
  a4 <- 0.003796
  theta <- asin(sqrt(3) / 2 * sin(lat))
  t2 <- theta^2
  t6 <- t2^3
  x <- 2 * sqrt(3) * lon * cos(theta) /
    (3 * (a1 + 3 * a2 * t2 + t6 * (7 * a3 + 9 * a4 * t2)))
  y <- theta * (a1 + a2 * t2 + t6 * (a3 + a4 * t2))
  cbind(x, y, deparse.level = 0)
}

#' Map coordinates of points of a sphere
#'
#' @param grid a spherical prior structure, with its projection.
#' @param points a three-column matrix of points of the unit sphere.
#' @param around see `sphere_lonlat()`.
#' @returns A two-column matrix of the positions of the points on the map
#'   of the grid.
#' @noRd
sphere_map <- function(grid, points, around = NULL) {
  angles <- sphere_lonlat(grid, points, around)
  plane_coordinates(angles$lon, angles$lat, grid$projection$name) *
    grid$projection$scale
}

#' Points of a sphere at positions of its map
#'
#' The inverse of `sphere_map()`: the positions are brought back to the
#' longitudes and latitudes of the projection, then turned back by its
#' rotation. Positions outside the map give points that continue it across
#' its outline, so that values computed at the points can be drawn in
#' bands clipped to the outline (see `sphere_contours()`): a position
#' beyond the edge of the map is brought back as a longitude beyond
#' \eqn{\pm\pi}{+-pi}, on the other side of the sphere, and a position
#' beyond a pole at the pole; a position that a PROJ projection cannot
#' bring back is replaced by the closest point of the outline (moved
#' inside it by a millionth of its distance to the centre of the map).
#'
#' @param grid a spherical prior structure, with its projection.
#' @param positions a two-column matrix of positions on the map.
#' @returns A three-column matrix of points of the unit sphere.
#' @noRd
sphere_unmap <- function(grid, positions) {
  scale <- grid$projection$scale
  angles <- plane_angles(
    positions[, 1] / scale, positions[, 2] / scale,
    grid$projection$name
  )
  lost <- !is.finite(angles$lon) | !is.finite(angles$lat)
  if (any(lost)) {
    ## slightly inside the outline, which the projection may not bring back
    outline <- sphere_outline(grid)
    centre <- colMeans(outline)
    moved <- closest_on_polygon(positions[lost, , drop = FALSE], outline)
    moved <- sweep(sweep(moved, 2, centre) * (1 - 1e-6), 2, centre, "+") /
      scale
    again <- plane_angles(moved[, 1], moved[, 2], grid$projection$name)
    angles$lon[lost] <- again$lon
    angles$lat[lost] <- again$lat
  }
  lon <- angles$lon
  lat <- pmin(pi / 2, pmax(-pi / 2, angles$lat))
  rotated <- cbind(cos(lat) * cos(lon), cos(lat) * sin(lon), sin(lat))
  rotated %*% grid$projection$rotation
}

#' Longitudes and latitudes of positions on the map of a sphere
#'
#' The inverse of `plane_coordinates()`.
#'
#' @param x,y the coordinates of the positions on the map of a sphere of
#'   radius 1, not scaled.
#' @param projection `"equal_earth"` or a PROJ string.
#' @returns A list with `lon` and `lat`, in radians.
#' @noRd
plane_angles <- function(x, y, projection) {
  if (projection == "equal_earth") {
    return(equal_earth_inverse(x, y))
  }
  rlang::check_installed("sf", reason = "to project a sphere with PROJ.")
  from <- if (grepl("+over", projection, fixed = TRUE)) {
    projection
  } else {
    paste(projection, "+over")
  }
  angles <- sf::sf_project(from, "+proj=longlat +R=1 +over", cbind(x, y),
    keep = TRUE, warn = FALSE
  )
  list(lon = angles[, 1] * pi / 180, lat = angles[, 2] * pi / 180)
}

#' Inverse of the Equal Earth projection
#'
#' The parametric latitude is found by Newton's method, as in PROJ.
#'
#' @param x,y coordinates of the projection of a sphere of radius 1 (see
#'   `equal_earth()`).
#' @returns A list with `lon` and `lat`, in radians; the positions beyond
#'   the poles are taken at the poles.
#' @noRd
equal_earth_inverse <- function(x, y) {
  a1 <- 1.340264
  a2 <- -0.081106
  a3 <- 0.000893
  a4 <- 0.003796
  theta <- y
  for (iteration in seq_len(12)) {
    t2 <- theta^2
    t6 <- t2^3
    step <- (theta * (a1 + a2 * t2 + t6 * (a3 + a4 * t2)) - y) /
      (a1 + 3 * a2 * t2 + t6 * (7 * a3 + 9 * a4 * t2))
    theta <- theta - step
    if (all(abs(step) < 1e-12)) {
      break
    }
  }
  theta <- pmin(pi / 3, pmax(-pi / 3, theta))
  t2 <- theta^2
  t6 <- t2^3
  list(
    lon = 3 * x * (a1 + 3 * a2 * t2 + t6 * (7 * a3 + 9 * a4 * t2)) /
      (2 * sqrt(3) * cos(theta)),
    lat = asin(pmin(1, pmax(-1, 2 * sin(theta) / sqrt(3))))
  )
}

#' Closest points of a polygon
#'
#' @param points a two-column matrix of points.
#' @param polygon a two-column matrix of the vertices of a polygon.
#' @returns A two-column matrix, the point of the sides of the polygon
#'   closest to each point.
#' @noRd
closest_on_polygon <- function(points, polygon) {
  start <- polygon
  end <- polygon[c(seq_len(nrow(polygon))[-1], 1L), , drop = FALSE]
  side <- end - start
  length2 <- pmax(rowSums(side^2), .Machine$double.eps)
  ## the position of the projection of each point along each side, clamped
  ## to the side (points x sides)
  n <- nrow(points)
  dx <- outer(points[, 1], start[, 1], "-")
  dy <- outer(points[, 2], start[, 2], "-")
  sx <- rep(side[, 1], each = n)
  sy <- rep(side[, 2], each = n)
  along <- pmin(pmax((dx * sx + dy * sy) / rep(length2, each = n), 0), 1)
  x <- rep(start[, 1], each = n) + along * sx
  y <- rep(start[, 2], each = n) + along * sy
  dim(x) <- dim(y) <- dim(along)
  nearest <- max.col(-((x - points[, 1])^2 + (y - points[, 2])^2),
    ties.method = "first"
  )
  index <- cbind(seq_len(nrow(points)), nearest)
  cbind(x[index], y[index])
}

#' Centres of the circles through the corners of triangles of a sphere
#'
#' @param points a three-column matrix of points of the unit sphere.
#' @param triangles a three-column matrix of indices of points.
#' @returns A three-column matrix: the point of the unit sphere equidistant
#'   from the three corners of each triangle, on their side of the sphere,
#'   the vertices of the spherical Voronoi cells of the points.
#' @noRd
triangle_centres <- function(points, triangles) {
  a <- points[triangles[, 1], , drop = FALSE]
  b <- points[triangles[, 2], , drop = FALSE]
  c <- points[triangles[, 3], , drop = FALSE]
  normal <- cross_products(b - a, c - a)
  normal <- normal / sqrt(rowSums(normal^2))
  normal * sign(rowSums(normal * a))
}

#' Triangles around each unit of a sphere
#'
#' @param points a three-column matrix of points of the unit sphere.
#' @param triangles a three-column matrix of indices of points.
#' @param centres the centres of the triangles (see `triangle_centres()`).
#' @returns A list with the indices of the triangles around each point, in
#'   anticlockwise order seen from outside the sphere: the vertices of its
#'   Voronoi cell. Each ring starts at its triangle of smallest index: the
#'   angles alone would start it at a vertex near the half-line of angle
#'   \eqn{\pm\pi}, on either side of it depending on the rounding of the
#'   platform (macOS on ARM differs).
#' @noRd
unit_rings <- function(points, triangles, centres) {
  incident <- split(
    rep(seq_len(nrow(triangles)), 3),
    factor(as.vector(triangles), levels = seq_len(nrow(points)))
  )
  lapply(seq_len(nrow(points)), function(u) {
    ids <- incident[[u]]
    p <- points[u, ]
    reference <- if (abs(p[3]) < 0.9) c(0, 0, 1) else c(1, 0, 0)
    e1 <- cross_products(rbind(p), rbind(reference))[1, ]
    e1 <- e1 / sqrt(sum(e1^2))
    e2 <- cross_products(rbind(p), rbind(e1))[1, ]
    v <- centres[ids, , drop = FALSE]
    ring <- ids[order(atan2(v %*% e2, v %*% e1))]
    first <- which.min(ring)
    c(ring[seq(first, length(ring))], ring[seq_len(first - 1L)])
  })
}

#' Units of a sphere whose cells hold the poles of its map
#'
#' @param grid a spherical prior structure, with its projection.
#' @returns The indices of the units nearest to the north and to the south
#'   poles of the map (after the rotation of its centre).
#' @noRd
pole_units <- function(grid) {
  z <- grid$sphere %*% grid$projection$rotation[3, ]
  c(which.max(z), which.min(z))
}

#' Cells of the units of a sphere on its map
#'
#' The spherical Voronoi cells, shrunk towards their unit by `scale` on the
#' sphere, projected on the map. A cell is drawn whole, around the
#' longitude of its unit; the cell that holds a pole is cut along the edge
#' of the map, as a band (see [som_sphere()]).
#'
#' @param grid a spherical prior structure, with its projection.
#' @param scale the scales of the cells, one per unit; `NA` omits the cell.
#' @returns A data frame with one row per vertex and columns `cell` (the
#'   unit), `x` and `y`.
#' @noRd
sphere_cells <- function(grid, scale = 1) {
  scale <- rep_len(scale, grid$size)
  centres <- triangle_centres(grid$sphere, grid$triangles)
  rings <- unit_rings(grid$sphere, grid$triangles, centres)
  rotation <- grid$projection$rotation
  unit_lon <- sphere_lonlat(grid, grid$sphere)$lon
  kept <- which(!is.na(scale))
  pieces <- lapply(kept, function(u) {
    unit <- grid$sphere[u, ]
    ring <- centres[rings[[u]], , drop = FALSE]
    ring <- sweep(scale[u] * sweep(ring, 2, unit), 2, unit, "+")
    ring <- ring / sqrt(rowSums(ring^2))
    ring <- ring %*% t(rotation)
    lon <- atan2(ring[, 2], ring[, 1])
    lat <- asin(pmin(1, pmax(-1, ring[, 3])))
    ## the cell holds a pole when the pole is on the left of all its sides
    ## (the north pole) or on their right (the south pole)
    following <- c(seq_len(nrow(ring))[-1], 1L)
    turn <- ring[, 1] * ring[following, 2] - ring[, 2] * ring[following, 1]
    pole <- if (scale[u] == 0) {
      0
    } else if (all(turn > 0)) {
      1
    } else if (all(turn < 0)) {
      -1
    } else {
      0
    }
    if (pole == 0) {
      lon <- unit_lon[u] + wrap_angle(lon - unit_lon[u])
    } else {
      ## a corner on the edge of the map on its right, as the units
      lon <- edge_longitudes(lon)
      sorted <- order(lon)
      lon <- lon[sorted]
      lat <- lat[sorted]
      last <- length(lon)
      gap <- lon[1] + 2 * pi - lon[last]
      seam <- lat[last] + (pi - lon[last]) / gap * (lat[1] - lat[last])
      lon <- c(-pi, lon, pi, pi, -pi)
      lat <- c(seam, lat, seam, pole * pi / 2, pole * pi / 2)
    }
    cbind(u, lon, lat)
  })
  pieces <- do.call(rbind, pieces)
  xy <- plane_coordinates(pieces[, 2], pieces[, 3], grid$projection$name) *
    grid$projection$scale
  data.frame(cell = as.integer(pieces[, 1]), x = xy[, 1], y = xy[, 2])
}

#' Pairs of neighbouring units of a sphere
#'
#' @param grid a spherical prior structure, with its projection.
#' @returns A two-column integer matrix with one row per edge of the
#'   triangulation `i < j`, sorted by `i` then `j`, with an attribute
#'   `shift`: the translation from `j` to its copy next to `i` on the map,
#'   zero except across the edge of the map (see `neighbour_pairs()`).
#' @noRd
sphere_pairs <- function(grid) {
  pairs <- triangle_pairs(grid$triangles)
  attr(pairs, "shift") <- sphere_shifts(grid, pairs[, 1], pairs[, 2])
  pairs
}

#' Translations of units of a sphere to their copies next to other units
#'
#' @param grid a spherical prior structure, with its projection.
#' @param from,to indices of units.
#' @returns A two-column matrix whose rows give the translation from unit
#'   `to` to its copy next to unit `from`, across the edge of the map when
#'   the shortest way between them crosses it (zero otherwise, and from the
#'   units whose cells hold a pole).
#' @noRd
sphere_shifts <- function(grid, from, to) {
  if (length(from) == 0L) {
    return(matrix(0, 0, 2))
  }
  angles <- sphere_lonlat(grid, grid$sphere)
  around <- angles$lon[from]
  poles <- from %in% pole_units(grid)
  around[poles] <- angles$lon[to[poles]]
  copies <- sphere_map(grid, grid$sphere[to, , drop = FALSE], around)
  shift <- copies - grid$pts[to, , drop = FALSE]
  shift[abs(shift) < 1e-9] <- 0
  unname(shift)
}

#' Sides between neighbouring cells of a sphere
#'
#' @param grid a spherical prior structure, with its projection.
#' @param pairs pairs of neighbouring units (see `sphere_pairs()`).
#' @returns A data frame with one row per side, drawn next to each of its
#'   two cells (twice across the edge of the map), and columns `pair` (the
#'   row of `pairs`), `x`, `y`, `xend` and `yend`.
#' @noRd
sphere_sides <- function(grid, pairs) {
  if (nrow(pairs) == 0L) {
    return(data.frame(
      pair = integer(), x = numeric(), y = numeric(), xend = numeric(),
      yend = numeric()
    ))
  }
  centres <- triangle_centres(grid$sphere, grid$triangles)
  ## the two triangles on either side of each edge
  edges <- rbind(
    grid$triangles[, 1:2], grid$triangles[, 2:3], grid$triangles[, c(1, 3)]
  )
  key <- paste(pmin(edges[, 1], edges[, 2]), pmax(edges[, 1], edges[, 2]))
  owner <- rep(seq_len(nrow(grid$triangles)), 3)
  sides <- split(owner, factor(key, levels = unique(key)))
  pair_key <- paste(pairs[, 1], pairs[, 2])
  two <- do.call(rbind, sides[pair_key])
  start <- centres[two[, 1], , drop = FALSE]
  end <- centres[two[, 2], , drop = FALSE]
  middle <- start + end
  middle <- middle / sqrt(rowSums(middle^2))
  angles <- sphere_lonlat(grid, grid$sphere)
  side_lon <- sphere_lonlat(grid, middle)$lon
  poles <- pole_units(grid)
  near <- function(unit) {
    around <- angles$lon[unit]
    around[unit %in% poles] <- side_lon[unit %in% poles]
    around <- around + wrap_angle(side_lon - around)
    cbind(sphere_map(grid, start, around), sphere_map(grid, end, around))
  }
  first <- near(pairs[, 1])
  second <- near(pairs[, 2])
  twice <- rowSums(abs(first - second)) > 1e-9
  ends <- rbind(first, second[twice, , drop = FALSE])
  index <- c(seq_len(nrow(pairs)), which(twice))
  sides <- data.frame(
    pair = index, x = ends[, 1], y = ends[, 2], xend = ends[, 3],
    yend = ends[, 4]
  )
  sides <- sides[order(sides$pair), ]
  rownames(sides) <- NULL
  sides
}

#' The sphere twice as fine, on the map of a sphere
#'
#' The vertices of the geodesic grid of \eqn{2f} subdivisions are the units
#' of the grid of \eqn{f} subdivisions and one point between each pair of
#' neighbouring units, close to the middle of the arc between them: their
#' cells display the values of the full u-matrix (see [u_matrix()]).
#'
#' @param grid a spherical prior structure, with its projection.
#' @returns A list with components `grid`, the finer sphere, on the map of
#'   `grid` (same projection, centre and scale), `units`, the index in it of
#'   each unit of `grid`, and `pairs`, the index of the point between the
#'   units of each pair of neighbours (in the order of `sphere_pairs()`).
#' @noRd
sphere_finer <- function(grid) {
  geodesic <- geodesic_points(2L * grid$subdivisions)
  finer <- list(
    topology = "geodesic", size = nrow(geodesic$points),
    sphere = geodesic$points, triangles = geodesic$triangles
  )
  finer <- project_sphere(finer, grid$projection$name,
    grid$projection$centre,
    scale = grid$projection$scale
  )
  ## the units are points of the finer grid, at the same positions
  nearest <- function(points, candidates) {
    vapply(seq_len(nrow(points)), function(k) {
      options <- candidates[[k]]
      options[which.max(finer$sphere[options, , drop = FALSE] %*% points[k, ])]
    }, integer(1))
  }
  key <- function(p) paste(round(p[, 1], 9), round(p[, 2], 9), round(p[, 3], 9))
  units <- match(key(grid$sphere), key(finer$sphere))
  ## the point between two neighbours is a neighbour of each of them in the
  ## finer grid
  fine_pairs <- triangle_pairs(finer$triangles)
  neighbours <- split(
    c(fine_pairs[, 2], fine_pairs[, 1]),
    factor(c(fine_pairs[, 1], fine_pairs[, 2]), levels = seq_len(finer$size))
  )
  pairs <- triangle_pairs(grid$triangles)
  middles <- grid$sphere[pairs[, 1], , drop = FALSE] +
    grid$sphere[pairs[, 2], , drop = FALSE]
  middles <- middles / sqrt(rowSums(middles^2))
  between <- nearest(middles, neighbours[units[pairs[, 1]]])
  list(grid = finer, units = units, pairs = between)
}

#' Outline of the map of a sphere
#'
#' @param grid a spherical prior structure, with its projection.
#' @param n the number of points along each edge of the map.
#' @returns A two-column matrix of the vertices of the polygon that bounds
#'   the map: the meridian opposite to its centre, on both edges, and the
#'   poles.
#' @noRd
sphere_outline <- function(grid, n = 91L) {
  lat <- seq(-pi / 2, pi / 2, length.out = n)
  lon <- c(rep(pi, n), rep(-pi, n))
  lat <- c(lat, rev(lat))
  plane_coordinates(lon, lat, grid$projection$name) * grid$projection$scale
}

#' Whether points are inside a polygon
#'
#' @param points a two-column matrix of points.
#' @param polygon a two-column matrix of the vertices of a polygon.
#' @returns A logical vector, whether each point is inside the polygon (by
#'   the parity of the crossings of a horizontal ray).
#' @noRd
inside_polygon <- function(points, polygon) {
  x <- points[, 1]
  y <- points[, 2]
  inside <- logical(length(x))
  n <- nrow(polygon)
  following <- c(seq_len(n)[-1], 1L)
  for (k in seq_len(n)) {
    x1 <- polygon[k, 1]
    y1 <- polygon[k, 2]
    x2 <- polygon[following[k], 1]
    y2 <- polygon[following[k], 2]
    crosses <- (y1 > y) != (y2 > y)
    at <- x1 + (y - y1) / (y2 - y1) * (x2 - x1)
    inside <- xor(inside, crosses & x < at)
  }
  inside
}

#' Segments between units of a sphere
#'
#' The segment between two units joins the first one to the second one, or
#' to its copy across the edge of the map when the shortest way between
#' them crosses it; it is then drawn from each unit towards the copy of the
#' other one, up to the edge of the map (see `wrapped_segments()`).
#'
#' @param grid a spherical prior structure, with its projection.
#' @param from,to the indices of the units at the ends of the segments.
#' @returns A data frame with one row per drawn segment and columns `pair`,
#'   `x`, `y`, `xend` and `yend`; a segment across the edge gives two rows.
#' @noRd
sphere_segments <- function(grid, from, to) {
  start <- grid$pts[from, , drop = FALSE]
  end <- grid$pts[to, , drop = FALSE]
  direct <- data.frame(
    pair = seq_along(from),
    x = unname(start[, 1]), y = unname(start[, 2]),
    xend = unname(end[, 1]), yend = unname(end[, 2])
  )
  there <- sphere_shifts(grid, from, to)
  wrap <- rowSums(abs(there)) > 0
  if (!any(wrap)) {
    return(direct)
  }
  direct$xend[wrap] <- direct$xend[wrap] + there[wrap, 1]
  direct$yend[wrap] <- direct$yend[wrap] + there[wrap, 2]
  back <- sphere_shifts(grid, to[wrap], from[wrap])
  across <- data.frame(
    pair = which(wrap),
    x = unname(end[wrap, 1]), y = unname(end[wrap, 2]),
    xend = unname(start[wrap, 1] + back[, 1]),
    yend = unname(start[wrap, 2] + back[, 2])
  )
  result <- rbind(direct, across)
  result <- result[order(result$pair), ]
  clip_segments(result, sphere_outline(grid))
}

#' Smooth surface of the u-matrix of a sphere
#'
#' The distances between neighbouring prototypes are smoothed on the
#' sphere (see `edge_smoother()`) at the points of a regular grid of nodes
#' that covers the map, its outside included (see [distance_surface()],
#' which sets the nodes outside the map to `NA`): the nodes outside it
#' continue it across its outline (see `sphere_unmap()`).
#'
#' @param pd the distances between the prototypes of a map on a sphere.
#' @param nx,ny the numbers of nodes along each axis, or `NULL` (about four
#'   per unit spacing).
#' @param sigma the standard deviation of the Gaussian, in unit spacings.
#' @returns A data frame with columns `x`, `y`, `distance` and `inside`,
#'   whether the node is on the map.
#' @noRd
sphere_surface <- function(pd, nx, ny, sigma) {
  grid <- attr(pd, "grid")
  outline <- sphere_outline(grid)
  nodes <- surface_nodes(grid, 4)
  xo <- seq(min(outline[, 1]), max(outline[, 1]), length.out = nx %||% nodes[1])
  yo <- seq(min(outline[, 2]), max(outline[, 2]), length.out = ny %||% nodes[2])
  grid_nodes <- as.matrix(expand.grid(xo, yo))
  smooth <- edge_smoother(pd, sigma)
  data.frame(
    x = rep(xo, times = length(yo)),
    y = rep(yo, each = length(xo)),
    distance = smooth(sphere_unmap(grid, grid_nodes)),
    inside = inside_polygon(grid_nodes, outline)
  )
}

#' Copies of points across the edge of the map of a sphere
#'
#' The points within three edges of the edge of the map are copied on the
#' other edge, so that a surface interpolated from them continues across
#' it.
#'
#' @param grid a spherical prior structure, with its projection.
#' @param positions the points, as unit vectors (one per row).
#' @returns A list with `points`, the positions of the copies on the map,
#'   and `index`, the row of `positions` of each copy.
#' @noRd
sphere_edge_copies <- function(grid, positions) {
  lon <- sphere_lonlat(grid, positions)$lon
  near_edge <- which(abs(lon) > pi - 3 * pi / grid$diam)
  copies <- sphere_map(grid, positions[near_edge, , drop = FALSE],
    around = lon[near_edge] - sign(lon[near_edge]) * 2 * pi
  )
  list(points = copies, index = near_edge)
}

#' Filled contours of the smooth u-matrix of a sphere
#'
#' The bands of [ggplot2::geom_contour_filled()] computed on the whole
#' surface, the outside of the map included, with the breaks of the values
#' on the map, and clipped to the outline of the map: a mask of the nodes
#' outside the map would cut the bands along the rows and columns of the
#' nodes.
#'
#' @param surface the surface, with its column `inside` (see
#'   `sphere_surface()`).
#' @param grid the spherical prior structure, with its projection.
#' @param value the name of the column of the values.
#' @param breaks the breaks of the bands, by default the `pretty()` breaks
#'   of the values on the map.
#' The rings are made independent of the order in which isoband traces
#' them, and of the rounding of the values, so that the figures are the
#' same on every platform: the vertices closer than \eqn{10^{-9}}{1e-9}
#' times the size of the map to the previous one are dropped (clipping
#' kept or dropped a vertex on the outline at an ulp), each ring starts at
#' its leftmost vertex, the lowest of the leftmost, and the rings of a band
#' are ordered by their first vertices.
#'
#' @returns A data frame with one row per vertex and columns `level` (an
#'   ordered factor, as computed by [ggplot2::stat_contour_filled()]),
#'   `group`, `subgroup` (the rings of a band, its holes included, numbered
#'   from 1), `x` and `y`.
#' @noRd
sphere_contours <- function(surface, grid, value = "distance",
                            breaks = NULL) {
  breaks <- breaks %||% pretty(range(surface[[value]][surface$inside]), 10)
  plot <- ggplot2::ggplot(surface, ggplot2::aes(.data$x, .data$y,
    z = .data[[value]]
  )) +
    ggplot2::geom_contour_filled(breaks = breaks)
  bands <- ggplot2::layer_data(plot)
  outline <- sphere_outline(grid)
  tolerance <- 1e-9 * max(abs(outline))
  rings <- split(
    seq_len(nrow(bands)),
    interaction(bands$group, bands$subgroup, drop = TRUE, lex.order = TRUE)
  )
  pieces <- lapply(rings, function(rows) {
    ring <- clip_convex(cbind(bands$x[rows], bands$y[rows]), outline)
    ring <- distinct_vertices(ring, tolerance)
    if (nrow(ring) < 3L) {
      return(NULL)
    }
    ring <- canonical_ring(ring, tolerance)
    data.frame(
      level = bands$level[rows[1]], group = bands$group[rows[1]],
      subgroup = 0L, x = ring[, 1], y = ring[, 2]
    )
  })
  pieces <- Filter(Negate(is.null), pieces)
  first <- vapply(pieces, function(piece) {
    c(piece$group[1], snap(piece$x[1], tolerance), snap(piece$y[1], tolerance))
  }, numeric(3))
  pieces <- pieces[order(first[1, ], first[2, ], first[3, ])]
  groups <- vapply(pieces, function(piece) piece$group[1], numeric(1))
  subgroups <- stats::ave(seq_along(groups), groups, FUN = seq_along)
  for (k in seq_along(pieces)) {
    pieces[[k]]$subgroup <- subgroups[k]
  }
  contours <- do.call(rbind, pieces)
  rownames(contours) <- NULL
  contours
}

#' Drop the repeated vertices of a ring
#'
#' @param ring a two-column matrix of the vertices of a ring, the last one
#'   joined to the first.
#' @param tolerance the largest difference of the coordinates of two
#'   vertices taken as the same.
#' @returns `ring` without the vertices within `tolerance` of the previous
#'   vertex kept, the last one being also compared with the first.
#' @noRd
distinct_vertices <- function(ring, tolerance) {
  n <- nrow(ring)
  if (n < 2L) {
    return(ring)
  }
  kept <- logical(n)
  kept[1] <- TRUE
  last <- ring[1, ]
  for (i in seq_len(n)[-1]) {
    if (max(abs(ring[i, ] - last)) > tolerance) {
      kept[i] <- TRUE
      last <- ring[i, ]
    }
  }
  final <- max(which(kept))
  if (final > 1L && max(abs(ring[final, ] - ring[1, ])) <= tolerance) {
    kept[final] <- FALSE
  }
  ring[kept, , drop = FALSE]
}

#' Start a ring at its leftmost vertex
#'
#' @param ring a two-column matrix of the vertices of a ring, without
#'   repeated vertices (see `distinct_vertices()`).
#' @param tolerance the precision to which the coordinates are compared.
#' @returns `ring` turned to start at its leftmost vertex, the lowest of
#'   the leftmost ones, the coordinates compared to `tolerance`.
#' @noRd
canonical_ring <- function(ring, tolerance) {
  start <- order(snap(ring[, 1], tolerance), snap(ring[, 2], tolerance))[1]
  ring[c(seq(start, nrow(ring)), seq_len(start - 1L)), , drop = FALSE]
}

#' Coordinates rounded to a multiple of a tolerance
#'
#' @param x the coordinates.
#' @param tolerance the precision.
#' @returns `x` rounded to the nearest multiple of `100 * tolerance`, so that
#'   values that differ by rounding errors compare equal (unless they lie
#'   at the middle of two multiples).
#' @noRd
snap <- function(x, tolerance) {
  round(x / (100 * tolerance)) * (100 * tolerance)
}

#' Clip a polygon to a convex polygon
#'
#' The algorithm of Sutherland and Hodgman: the polygon is cut by the line
#' of each side of the convex polygon in turn.
#'
#' @param polygon a two-column matrix of the vertices of a polygon.
#' @param convex a two-column matrix of the vertices of a convex polygon,
#'   anticlockwise.
#' @returns A two-column matrix of the vertices of the part of `polygon`
#'   inside `convex` (with no row when they do not meet).
#' @noRd
clip_convex <- function(polygon, convex) {
  n <- nrow(convex)
  following <- c(seq_len(n)[-1], 1L)
  for (k in seq_len(n)) {
    if (nrow(polygon) == 0L) {
      break
    }
    a <- convex[k, ]
    b <- convex[following[k], ]
    side <- (b[1] - a[1]) * (polygon[, 2] - a[2]) -
      (b[2] - a[2]) * (polygon[, 1] - a[1])
    inside <- side >= 0
    if (all(inside)) {
      next
    }
    previous <- c(nrow(polygon), seq_len(nrow(polygon) - 1L))
    crossing <- inside != inside[previous]
    t <- side[previous] / (side[previous] - side)
    cut <- polygon[previous, , drop = FALSE] +
      t * (polygon - polygon[previous, , drop = FALSE])
    cut[!crossing, ] <- NA
    kept <- polygon
    kept[!inside, ] <- NA
    ## each vertex gives the point where the polygon crosses the line on its
    ## way to it, then itself when inside
    xs <- as.vector(rbind(cut[, 1], kept[, 1]))
    ys <- as.vector(rbind(cut[, 2], kept[, 2]))
    present <- !is.na(xs)
    polygon <- cbind(xs[present], ys[present])
  }
  polygon
}

#' Numbers of nodes of a smooth surface over a map
#'
#' @param grid a prior structure.
#' @param per_unit the number of intervals between nodes per distance
#'   between neighbouring units.
#' @returns The numbers of nodes along the horizontal and vertical axes:
#'   `per_unit` times the number of units per row and per column, plus one,
#'   for a flat grid; `per_unit` times the width and the height of the map,
#'   rounded up, plus one, for a sphere.
#' @noRd
surface_nodes <- function(grid, per_unit) {
  if (!is_sphere(grid)) {
    return(per_unit * c(grid$xdim, grid$ydim) + 1)
  }
  outline <- sphere_outline(grid)
  sides <- c(diff(range(outline[, 1])), diff(range(outline[, 2])))
  per_unit * ceiling(sides) + 1
}

#' Cells of the values of the u-matrix of a sphere
#'
#' @param grid a spherical prior structure, with its projection.
#' @param form `"mean"` (the cells of the units) or `"full"` (the cells of
#'   the sphere twice as fine, see `sphere_finer()`).
#' @returns A data frame with one row per vertex and columns `cell` (the row
#'   of the value in [u_matrix()]), `x` and `y`.
#' @noRd
sphere_value_cells <- function(grid, form) {
  if (form == "mean") {
    return(sphere_cells(grid))
  }
  finer <- sphere_finer(grid)
  cells <- sphere_cells(finer$grid)
  cells$cell <- match(cells$cell, c(finer$units, finer$pairs))
  cells[order(cells$cell, seq_len(nrow(cells))), , drop = FALSE]
}

#' Polygons of the distances between neighbouring prototypes of a sphere
#'
#' The polygon of a unit has one vertex towards each of its neighbours, at
#' half the way to it when their prototypes are the closest pair of the
#' map, and closer to the unit as they get further (see
#' `distance_polygons()`).
#'
#' @param grid a spherical prior structure, with its projection.
#' @param pairs the pairs of neighbouring units.
#' @param relative the distances between their prototypes, from 0 (the
#'   smallest) to 1 (the largest).
#' @returns A data frame with columns `cell` (the unit), `x` and `y`.
#' @noRd
sphere_distance_polygons <- function(grid, pairs, relative) {
  from <- c(pairs[, 1], pairs[, 2])
  to <- c(pairs[, 2], pairs[, 1])
  relative <- c(relative, relative)
  step <- grid$pts[to, , drop = FALSE] + sphere_shifts(grid, from, to) -
    grid$pts[from, , drop = FALSE]
  sorted <- order(from, atan2(step[, 2], step[, 1]))
  ## each polygon starts at its neighbour of smallest index: a neighbour
  ## due west has the angle pi or -pi depending on the rounding
  sorted <- unlist(lapply(split(sorted, from[sorted]), function(rows) {
    first <- which.min(to[rows])
    rows[c(seq(first, length(rows)), seq_len(first - 1L))]
  }), use.names = FALSE)
  reach <- 0.5 * (1 - 0.9 * relative)
  vertices <- grid$pts[from, , drop = FALSE] + reach * step
  data.frame(
    cell = from[sorted],
    x = unname(vertices[sorted, 1]),
    y = unname(vertices[sorted, 2])
  )
}

#' A sphere in the principal axes
#'
#' The units are laid on the ellipsoid of the first three principal axes,
#' within two standard deviations of the centre along each of them: the
#' poles of the sphere on the third axis, its equator in the plane of the
#' first two. A missing principal axis has a zero standard deviation, which
#' flattens the ellipsoid.
#'
#' @param sdev the standard deviations along the principal axes, in
#'   decreasing order.
#' @param grid a spherical prior structure.
#' @returns A list with components `coordinates`, a matrix with one row per
#'   unit and three columns, and `axes`, `1:3`.
#' @noRd
sphere_grid_layout <- function(sdev, grid) {
  sdev <- c(sdev, numeric(3))[1:3]
  coordinates <- 2 * sweep(grid$sphere, 2, sdev, "*")
  list(coordinates = unname(coordinates), axes = 1:3)
}

#' Clip segments to a convex polygon
#'
#' The algorithm of Cyrus and Beck: each segment is cut by the line of each
#' side of the convex polygon in turn.
#'
#' @param segments a data frame with columns `x`, `y`, `xend` and `yend`.
#' @param convex a two-column matrix of the vertices of a convex polygon,
#'   anticlockwise.
#' @returns The rows of `segments` that meet the polygon, with their ends
#'   moved to its outline when they are outside.
#' @noRd
clip_segments <- function(segments, convex) {
  n <- nrow(convex)
  following <- c(seq_len(n)[-1], 1L)
  dx <- segments$xend - segments$x
  dy <- segments$yend - segments$y
  start <- numeric(nrow(segments))
  end <- rep(1, nrow(segments))
  for (k in seq_len(n)) {
    a <- convex[k, ]
    b <- convex[following[k], ]
    ## the side of the line of the points of a segment: side + t * slope,
    ## positive inside
    side <- (b[1] - a[1]) * (segments$y - a[2]) -
      (b[2] - a[2]) * (segments$x - a[1])
    slope <- (b[1] - a[1]) * dy - (b[2] - a[2]) * dx
    t <- -side / slope
    entering <- slope > 0
    leaving <- slope < 0
    start[entering] <- pmax(start[entering], t[entering])
    end[leaving] <- pmin(end[leaving], t[leaving])
    end[slope == 0 & side < 0] <- -1
  }
  kept <- start < end
  clipped <- segments[kept, , drop = FALSE]
  start <- start[kept]
  end <- end[kept]
  x <- clipped$x
  y <- clipped$y
  clipped$x <- x + start * dx[kept]
  clipped$y <- y + start * dy[kept]
  clipped$xend <- x + end * dx[kept]
  clipped$yend <- y + end * dy[kept]
  rownames(clipped) <- NULL
  clipped
}
