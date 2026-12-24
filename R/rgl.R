## The 3D displays drawn with rgl (in Suggests): static renders, and solids
## for 3D printing. Their data are those of the 3D displays of plotly
## (R/landscape.R, R/globe.R, R/tube.R).

#' 3D displays of a self-organising map with rgl
#'
#' `som_rgl()` draws the 3D displays of a fitted map in an rgl scene, which
#' can be rotated and zoomed, saved as an image ([rgl::snapshot3d()]),
#' embedded in an HTML page ([rgl::rglwidget()]) or exported for 3D printing
#' ([rgl::writeSTL()], [rgl::writeOBJ()]). It is the counterpart of
#' [som_plotly()], whose 3D displays are interactive plotly figures.
#'
#' The `"surface"` display draws the smooth u-matrix of [distance_surface()]
#' (of width `sigma`) as a landscape, as `som_plotly(type = "surface")`: the
#' groups of similar units lie in valleys, and ridges separate them, in the
#' spirit of the topographic maps of Thrun et al. (2016). The surface is
#' coloured by the u-matrix on the viridis scale, as the u-matrix of
#' [autoplot()][autoplot.som_fit()], with contour lines at the levels of
#' the bands of its smooth form; it is grey, from light valleys to dark
#' ridges, when the observations are coloured by numbers, which take the
#' viridis scale. The surface lies on the grid of the map, whose
#' neighbouring units are at distance 1, and its relief rises to `relief`
#' times the largest side of the grid. Each training observation is a small
#' sphere on the surface, spread with the other observations of its unit
#' around the position of the unit, and coloured by `values` when they are
#' given: one value per training observation, numerical or a factor (a
#' character or logical vector is turned into a factor), with a legend.
#'
#' On a sphere (see [som_sphere()]), the surface is a globe, whose centre
#' faces the viewer, its north upwards, as on the map of the sphere (see
#' [with_projection()]). The u-matrix of its units is smoothed over the
#' sphere by a Gaussian kernel, whose standard deviation is 0.4 times the
#' mean distance between neighbouring units. The globe has no relief by
#' default: a positive `relief` raises the ridges, the valleys staying on
#' the sphere whose neighbouring units are at distance 1, `relief` times
#' its radius above it on the highest ridge.
#'
#' On a cylinder or a torus of at least two rows and two columns (see the
#' argument `wrap` of [som_grid()]), the smooth u-matrix continues across
#' the edges of the flat displays and the surface is rolled: a cylinder
#' into a tube, whose circumference is the period of the grid around it,
#' without distortion (its axis is vertical when the left and right edges
#' are glued, the rows going up, horizontal otherwise), a torus into a
#' ring torus, the longer period around its central circle and the shorter
#' one around its tube, whose radius is at most half that of the circle so
#' that the torus keeps a hole. The centre of the flat displays faces the
#' viewer. Neither has relief by default: a positive `relief` raises the
#' ridges along the normals of the surface, `relief` times the radius of
#' the tube on the highest ridge. A ring (a single row) keeps the flat
#' landscape.
#'
#' The landscape of a generative topographic mapping (see
#' [fit.gtm_model()]) is that of its magnification factors (see
#' [magnification()]), as a GTM has no u-matrix: the ridges are the regions
#' that the mapping stretches, where the data are sparse, between the
#' groups of close observations. The colours and the relief follow the
#' logarithms of the factors, and the contour lines the bands of the
#' `"magnification"` display of [autoplot()][autoplot.gtm_fit()]. Each
#' observation lies at its posterior mean (see [posterior_means()]).
#'
#' When `base` is positive, the landscape of a flat grid is a solid: walls
#' go down from its edges to a flat bottom, `base` times the largest side
#' of the grid below its lowest valley. Its surface is closed, its faces
#' turned outwards: exported by [rgl::writeSTL()], it is ready for 3D
#' printing. A globe, a tube and a torus have no base. `observations =
#' FALSE`
#' leaves out the spheres of the observations, which would print as small
#' bumps, and `contours = FALSE` the contour lines, which
#' [rgl::writeSTL()] exports as thin cylinders.
#'
#' The scene is drawn in the current rgl device, cleared first, or in a new
#' one. Embedded in a page by [rgl::rglwidget()], it is drawn at one pixel
#' per pixel of the page: on screens of high density (two or more pixels per
#' pixel of the page), it is less sharp than in a window of R. The
#' `"surface"` display of [som_plotly()] is drawn at the density of the
#' screen.
#'
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]).
#' @param type the display: `"surface"` (see Details).
#' @param values `NULL` (default) or the values used to colour the
#'   observations, one per training observation.
#' @param observations whether to draw the observations.
#' @param contours whether to draw the contour lines.
#' @param relief the height of the relief, as a fraction of the largest
#'   side of the grid, of the radius of the globe of a sphere, or of the
#'   radius of the tube of a cylinder or a torus; `NULL` (default) for 0.3
#'   on a flat grid and 0 (no relief) on a sphere, a cylinder or a torus.
#' @param base the thickness of the base below the lowest valley, as a
#'   fraction of the largest side of the grid; 0 (default) for a surface
#'   without base. Not used on a sphere, a cylinder or a torus.
#' @param sigma the standard deviation of the Gaussian kernel that smooths
#'   the distances between neighbouring prototypes, in unit spacings (0.3
#'   by default, see [distance_surface()]); a GTM has none.
#' @param ... arguments of the methods; not used by the methods for fitted
#'   maps.
#' @returns Invisibly, a list of the identifiers of the objects of the scene
#'   (see [rgl::ids3d()]): `surface`, and `contours`, `observations` and
#'   `legend` when they are drawn. `rgl::writeSTL(file, ids = ids$surface)`
#'   exports the surface alone.
#' @references Thrun, M. C., Lerch, F., Lötsch, J. and Ultsch, A. (2016)
#'   Visualization and 3D printing of multivariate data of biomarkers, in:
#'   *International Conference in Central Europe on Computer Graphics,
#'   Visualization and Computer Vision (WSCG)*, Plzen.
#' @seealso [som_plotly()] for the interactive displays.
#' @family graphical tools
#' @examplesIf rlang::is_installed(c("rgl", "viridisLite"))
#' \dontshow{
#' old <- options(rgl.useNULL = TRUE)
#' }
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(10, 7, topology = "hexagonal")), X)
#' som_rgl(map, values = iris$Species)
#'
#' # a solid for 3D printing
#' som_rgl(map, observations = FALSE, contours = FALSE, base = 0.05)
#' file <- tempfile(fileext = ".stl")
#' rgl::writeSTL(file)
#'
#' # a globe
#' globe <- fit(som_model(som_sphere(3)), X)
#' som_rgl(globe, values = iris$Species)
#'
#' # a torus
#' torus <- fit(som_model(som_grid(12, 8, wrap = "both")), X)
#' som_rgl(torus, values = iris$Species)
#'
#' # the magnification factors of a GTM
#' gtm <- fit(gtm_model(som_grid(14, 10, topology = "hexagonal")), X)
#' som_rgl(gtm, values = iris$Species)
#' rgl::close3d()
#' \dontshow{
#' options(old)
#' }
#' @export
som_rgl <- function(object, ...) {
  UseMethod("som_rgl")
}

#' @rdname som_rgl
#' @export
som_rgl.som_fit <- function(object,
                            type = "surface",
                            values = NULL,
                            observations = TRUE,
                            contours = TRUE,
                            relief = NULL,
                            base = 0,
                            sigma = 0.3,
                            ...) {
  rlang::check_dots_empty()
  ## the label must be taken before the argument is evaluated
  values_label <- argument_label(rlang::enquo(values))
  match.arg(type)
  check_number(sigma, positive = TRUE)
  rgl_display(
    object, values, values_label, observations, contours, relief, base, sigma
  )
}

#' @rdname som_rgl
#' @export
som_rgl.gtm_fit <- function(object,
                            type = "surface",
                            values = NULL,
                            observations = TRUE,
                            contours = TRUE,
                            relief = NULL,
                            base = 0,
                            ...) {
  rlang::check_dots_empty()
  values_label <- argument_label(rlang::enquo(values))
  match.arg(type)
  rgl_display(
    object, values, values_label, observations, contours, relief, base
  )
}

#' Landscape of a fitted map in a scene of rgl
#'
#' @param object a fitted map.
#' @param values,observations,contours,relief,base,sigma the arguments of
#'   `som_rgl()`; `sigma` is not used by a GTM.
#' @param values_label the title of the legend of `values`.
#' @param call the environment of the call, for the error messages.
#' @returns The identifiers of the objects of the scene, invisibly.
#' @noRd
rgl_display <- function(object, values, values_label, observations,
                        contours, relief, base, sigma = 0.3,
                        call = rlang::caller_env()) {
  check_flag(observations, call = call)
  check_flag(contours, call = call)
  sphere <- is_sphere(object$model$grid)
  tube <- is_tube(object$model$grid)
  if (is.null(relief)) {
    relief <- if (sphere || tube) 0 else 0.3
  } else {
    check_number(relief, call = call)
  }
  check_number(base, call = call)
  rlang::check_installed("rgl", reason = "to draw 3D displays.")
  scene <- if (sphere) {
    globe_scene(object, values, relief, base, call, sigma)
  } else if (tube) {
    tube_scene(object, values, relief, base, call, sigma)
  } else {
    landscape_scene(object, values, relief, base, call, sigma)
  }
  if (rgl::cur3d() == 0L) {
    rgl::open3d(windowRect = c(50, 50, 850, 650))
  }
  rgl::clear3d(type = "all")
  rgl::light3d(theta = 0, phi = 15)
  rgl::bg3d(color = "#FFFFFF")
  ids <- list(surface = unname(rgl::shade3d(scene$mesh, specular = "#262626")))
  lines <- scene$contours
  if (contours && nrow(lines$start) > 0L) {
    ends <- matrix(0, 2L * nrow(lines$start), 3L)
    ends[c(TRUE, FALSE), ] <- lines$start
    ends[c(FALSE, TRUE), ] <- lines$end
    ids$contours <- rgl::segments3d(ends, color = contour_colour(), lit = FALSE)
  }
  if (observations) {
    colours <- observation_colours(scene$values)
    ids$observations <- rgl::spheres3d(
      scene$positions[, 1], scene$positions[, 2], scene$positions[, 3],
      radius = scene$radius, color = colours$colour, specular = "#262626"
    )
    if (!is.null(colours$legend)) {
      ids$legend <- rgl_legend(
        colours$legend$name, colours$legend$colour, values_label
      )
    }
  }
  rgl::aspect3d("iso")
  rgl::view3d(theta = 0, phi = scene$phi, fov = 30, zoom = scene$zoom)
  invisible(ids)
}

#' Warn that a surface in space has no base
#'
#' @param base the `base` argument of `som_rgl()`.
#' @param where the prior structure, for the message (`"a sphere"`).
#' @param what the reason, a sentence for the message.
#' @param call the environment of the call, for the warning.
#' @returns Nothing; a warning when `base` is positive.
#' @noRd
warn_base <- function(base, where, what, call) {
  if (base > 0) {
    cli::cli_warn(
      c("{.arg base} is not used on {where}.",
        "i" = what
      ),
      class = "yasomi_warning_unused_argument",
      call = call
    )
  }
  invisible()
}

#' Scene of the landscape of the u-matrix of a flat grid
#'
#' @param object a fitted map on a flat grid.
#' @param values `NULL` or the values of the training observations.
#' @param relief the height of the relief, as a fraction of the largest
#'   side of the grid.
#' @param base the thickness of the base, as a fraction of the largest
#'   side of the grid.
#' @param call the environment of the call, for the error messages.
#' @param sigma the standard deviation of the kernel of the smooth
#'   u-matrix, in unit spacings (see [distance_surface()]).
#' @returns A list: `mesh`, the landscape (see `landscape_mesh()`),
#'   coloured by `vertex_colours()`, with the normals of its vertices
#'   when it has no base; `contours`, its contour lines (see
#'   `mesh_contours()`), just above it; `positions`, the centres of the
#'   spheres of the observations (a three-column matrix), of radius
#'   `radius`, just above the surface; `values`, checked; `phi`, the
#'   elevation of the view: seen from the bottom of the grid, as the flat
#'   displays; and `zoom`, its zoom.
#' @noRd
landscape_scene <- function(object, values, relief, base, call, sigma) {
  landscape <- landscape_data(object, values, call, sigma)
  surface <- landscape$surface
  side <- landscape_side(surface)
  elevation <- landscape_scale(surface$z, relief * side)
  value <- as.vector(t(surface$z))
  colours <- vertex_colours(value, is.numeric(landscape$values))
  top <- cbind(
    rep(surface$x, times = length(surface$y)),
    rep(surface$y, each = length(surface$x)),
    elevation(value) + 0.003 * side
  )
  mesh <- landscape_mesh(surface, elevation, base * side, colours)
  if (base == 0) {
    ## the normals of the vertices shade the surface smoothly; the walls
    ## of a base share the vertices of its edges, and would blur them
    mesh <- rgl::addNormals(mesh)
  }
  radius <- sphere_size(landscape$log, side)
  list(
    mesh = mesh,
    contours = mesh_contours(
      top, grid_triangles(length(surface$x), length(surface$y)), value,
      landscape$levels
    ),
    positions = cbind(
      landscape$positions, elevation(landscape$height) + radius
    ),
    radius = radius, values = landscape$values, phi = -50, zoom = 0.8
  )
}

#' Radius of the spheres of the observations
#'
#' @param gtm whether the map is a GTM.
#' @param extent the largest extent of the surface.
#' @returns The radius, in unit spacings: the observations of a unit of a
#'   self-organising map are spread within its cell; those of a GTM are at
#'   their posterior means on a fine grid, and their size follows that of
#'   the surface.
#' @noRd
sphere_size <- function(gtm, extent) {
  if (gtm) 0.007 * extent else 0.06
}

#' Scene of the globe of the u-matrix of a sphere
#'
#' The globe is turned so that the centre of the map of the sphere faces
#' the viewer, its north upwards (the second axis of rgl, the third one
#' being towards the viewer).
#'
#' @inheritParams landscape_scene
#' @param object a fitted map on a sphere.
#' @param relief the height of the relief, as a fraction of the radius of
#'   the globe.
#' @param base the thickness of the base: not used, with a warning when
#'   positive.
#' @returns A list as `landscape_scene()`, `phi` being 0; the zoom leaves
#'   room for the legend, in the upper right corner.
#' @noRd
globe_scene <- function(object, values, relief, base, call, sigma) {
  warn_base(base, "a sphere", "The globe is a closed solid.", call)
  globe <- globe_data(object, values, call, sigma)
  relief_mesh <- globe_mesh(globe, relief)
  ## the centre of the map towards the viewer, its north upwards
  view <- function(points) points[, c(2, 3, 1), drop = FALSE]
  mesh <- list(
    vb = rbind(t(view(relief_mesh$points)), 1, deparse.level = 0),
    it = t(unname(globe$triangles)),
    material = list(
      color = vertex_colours(globe$value, is.numeric(globe$values))
    ),
    meshColor = "vertices"
  )
  class(mesh) <- c("mesh3d", "shape3d")
  ## the normals of the vertices shade the globe smoothly, not face by face
  mesh <- rgl::addNormals(mesh)
  contours <- mesh_contours(
    view(relief_mesh$points), globe$triangles, globe$value, globe$levels
  )
  ## just above the surface
  contours$start <- 1.003 * contours$start
  contours$end <- 1.003 * contours$end
  radius <- sphere_size(globe$log, 2 * globe$radius)
  centres <- relief_mesh$elevation(globe$height, globe$positions) +
    radius * globe$positions
  list(
    mesh = mesh, contours = contours, positions = view(centres),
    radius = radius, values = globe$values, phi = 0, zoom = 1.15
  )
}

#' Scene of the tube or the torus of the u-matrix of a cylinder or a torus
#'
#' The centre of the layout of the grid faces the viewer, seen from above,
#' a torus more than a cylinder so that its hole shows (see `tube_shape()`;
#' the third axis of rgl is towards the viewer, the second one upwards).
#'
#' @inheritParams landscape_scene
#' @param object a fitted map on a cylinder or a torus.
#' @param relief the height of the relief, as a fraction of the radius of
#'   the tube.
#' @param base the thickness of the base: not used, with a warning when
#'   positive.
#' @returns A list as `landscape_scene()`.
#' @noRd
tube_scene <- function(object, values, relief, base, call, sigma) {
  warn_base(
    base, "a cylinder or a torus",
    "The tube or the torus is drawn without a base.", call
  )
  tube <- tube_data(object, values, call, sigma)
  relief_mesh <- tube_mesh(tube, relief)
  ## the centre of the map towards the viewer, the third axis upwards
  view <- function(points) cbind(points[, 1], points[, 3], -points[, 2])
  mesh <- list(
    vb = rbind(t(view(relief_mesh$points)), 1, deparse.level = 0),
    it = t(unname(tube$triangles)),
    material = list(
      color = vertex_colours(tube$value, is.numeric(tube$values))
    ),
    meshColor = "vertices"
  )
  class(mesh) <- c("mesh3d", "shape3d")
  mesh <- rgl::addNormals(mesh)
  lift <- 0.003 * tube$thickness
  contours <- mesh_contours(
    view(relief_mesh$points + lift * tube$normals), tube$triangles,
    tube$value, tube$levels
  )
  sides <- apply(tube$vertices, 2, function(axis) diff(range(axis)))
  radius <- sphere_size(tube$log, max(sides))
  centres <- relief_mesh$elevation(
    tube$height, tube$positions, tube$position_normals
  ) + radius * tube$position_normals
  list(
    mesh = mesh, contours = contours, positions = view(centres),
    radius = radius, values = tube$values,
    phi = if (tube$torus) 40 else 20, zoom = 0.9
  )
}

#' Legend of the colours of the observations of a scene of rgl
#'
#' The legend is a bitmap behind the scene, as with [rgl::legend3d()], but
#' drawn `magnify` times finer than the window, at a resolution of `72 *
#' magnify` pixels per inch: rgl resamples the bitmap of the background
#' when it draws it, in a window as in a page (`rgl::rglwidget()`), and a
#' bitmap of the size of the window blurred the text.
#'
#' @param names the labels of the legend.
#' @param colours their colours.
#' @param title the title of the legend.
#' @param magnify the factor of the size and the resolution of the bitmap.
#' @returns The identifier of the background of the scene that holds the
#'   legend. The current graphics device of R is left as it was.
#' @noRd
rgl_legend <- function(names, colours, title, magnify = 3) {
  viewport <- rgl::par3d("viewport")
  ## the file is read when the scene is drawn or embedded in a page
  file <- tempfile(fileext = ".png")
  current <- grDevices::dev.cur()
  grDevices::png(file,
    width = magnify * viewport[["width"]],
    height = magnify * viewport[["height"]], res = 72 * magnify
  )
  graphics::par(mar = c(0, 0, 0, 0))
  graphics::plot(0, 0,
    type = "n", xlim = 0:1, ylim = 0:1, xaxs = "i", yaxs = "i",
    axes = FALSE, bty = "n"
  )
  graphics::legend("topright",
    legend = names, col = colours, pch = 16, title = title, bty = "n",
    inset = 0.02
  )
  grDevices::dev.off()
  if (current > 1L) {
    grDevices::dev.set(current)
  }
  rgl::bg3d(
    texture = file, col = "white", lit = FALSE, front = "filled",
    back = "filled"
  )
}

#' Largest side of a landscape
#'
#' @param surface a surface (see `surface_matrix()`).
#' @returns The largest side of the rectangle of the surface, 1 at least.
#' @noRd
landscape_side <- function(surface) {
  max(diff(range(surface$x)), diff(range(surface$y)), 1)
}

#' Heights of a landscape
#'
#' @param z the values of the surface.
#' @param height the height of the relief.
#' @returns A function that turns values of the surface into heights: 0
#'   for the lowest value of `z`, `height` for the largest one (0 for all
#'   when `z` is constant).
#' @noRd
landscape_scale <- function(z, height) {
  low <- min(z)
  span <- max(z) - low
  function(values) {
    if (span > 0) height * (values - low) / span else 0 * values
  }
}

#' Mesh of a landscape
#'
#' The top of the mesh is the surface, one quadrilateral per cell of its
#' grid. With a base, walls go down from the edges of the surface to a
#' flat bottom, a fan of triangles around its centre: the mesh is then
#' closed, each edge being shared by two faces in opposite directions, and
#' its faces are turned outwards.
#'
#' @param surface a surface (see `surface_matrix()`).
#' @param elevation a function turning the values of the surface into
#'   heights (see `landscape_scale()`).
#' @param base the thickness of the base below the lowest height (0 for
#'   none).
#' @param colours the colours of the vertices of the surface, column by
#'   column of its grid (see `vertex_colours()`).
#' @returns An rgl mesh (class `"mesh3d"`), coloured by vertex, its base
#'   light grey.
#' @noRd
landscape_mesh <- function(surface, elevation, base, colours) {
  nx <- length(surface$x)
  ny <- length(surface$y)
  ## the vertex of column i and row j of the grid
  top <- function(i, j) (j - 1L) * nx + i
  x <- rep(surface$x, times = ny)
  y <- rep(surface$y, each = nx)
  z <- elevation(as.vector(t(surface$z)))
  i <- rep(seq_len(nx - 1L), times = ny - 1L)
  j <- rep(seq_len(ny - 1L), each = nx - 1L)
  ## anticlockwise seen from above: the normals point upwards
  quads <- rbind(top(i, j), top(i + 1L, j), top(i + 1L, j + 1L), top(i, j + 1L))
  heights <- range(z)
  triangles <- NULL
  if (base > 0) {
    ## the edge of the surface, anticlockwise seen from above
    ring <- c(
      top(seq_len(nx - 1L), 1L), top(nx, seq_len(ny - 1L)),
      top(seq(nx, 2L), ny), top(1L, seq(ny, 2L))
    )
    n <- length(x)
    k <- length(ring)
    bottom <- n + seq_len(k)
    centre <- n + k + 1L
    following <- c(seq(2L, k), 1L)
    ## each edge of the ring in the opposite direction of the top
    quads <- cbind(quads, rbind(
      ring[following], ring, bottom, bottom[following]
    ))
    triangles <- rbind(centre, bottom[following], bottom)
    level <- heights[1] - base
    x <- c(x, x[ring], mean(range(surface$x)))
    y <- c(y, y[ring], mean(range(surface$y)))
    z <- c(z, rep(level, k + 1L))
    colours <- c(colours, rep("#BFBFBF", k + 1L))
  }
  mesh <- list(
    vb = rbind(x, y, z, 1, deparse.level = 0), ib = unname(quads),
    it = if (!is.null(triangles)) unname(triangles),
    material = list(color = colours), meshColor = "vertices"
  )
  mesh <- mesh[!vapply(mesh, is.null, logical(1))]
  class(mesh) <- c("mesh3d", "shape3d")
  mesh
}

#' Colours of the observations of a 3D display
#'
#' @param values `NULL` or the values of the training observations (see
#'   `check_observation_colours()`).
#' @returns A list: `colour`, the colour of each observation (one colour
#'   without values), and `legend`, `NULL` without values or a data frame
#'   with the `name` and the `colour` of each entry of the legend: the
#'   levels of a factor, or a few values of a numerical scale.
#' @noRd
observation_colours <- function(values) {
  if (is.null(values)) {
    return(list(colour = "#333333", legend = NULL))
  }
  if (is.factor(values)) {
    levels <- level_groups(values)
    colour <- character(length(values))
    for (level in levels) {
      colour[level$rows] <- level$colour
    }
    legend <- data.frame(
      name = vapply(levels, `[[`, "", "name"),
      colour = vapply(levels, `[[`, "", "colour")
    )
    return(list(colour = colour, legend = legend))
  }
  limits <- scale_limits(values)
  breaks <- pretty(limits)
  breaks <- breaks[breaks >= limits[1] & breaks <= limits[2]]
  list(
    colour = scale_colours(values, limits),
    legend = data.frame(
      name = format(breaks), colour = scale_colours(breaks, limits)
    )
  )
}
