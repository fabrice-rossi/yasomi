#' Prototypes of a map of images, as images
#'
#' `prototype_images()` gives the pixels of the prototypes of a map fitted
#' to images, one image per unit, which `autoplot()`
#' ([autoplot.som_prototype_images()]) draws as a mosaic laid out as the
#' units of the map: the most direct view
#' of what a map of images has learnt, the images changing into one
#' another along the map. The glyphs of `autoplot(type = "prototypes")`
#' (see [autoplot.som_fit()]) do not suit hundreds of variables that are
#' pixels.
#'
#' The pixels of an image are the variables of the data, `width` x
#' `height` of them, row by row (`byrow = TRUE`, as in most collections of
#' images, such as MNIST) or column by column (`byrow = FALSE`, as in the
#' matrices of R). When the map was fitted to another representation of the
#' images, `rebuild` turns its prototypes back into pixels: for instance,
#' for a map fitted to principal components, `function(p)
#' sweep(p %*% t(pca$rotation[, 1:50]), 2, pca$center, "+")` with `pca`
#' the result of [prcomp()]; for a map of dissimilarities or of a kernel,
#' whose prototypes are coefficients over the observations, `function(p) p
#' %*% pixels` with `pixels` the images of the observations.
#'
#' @param x a fitted map, an object of class `"som_fit"` (see [fit()]),
#'   whose prior structure is not a sphere.
#' @param width,height the dimensions of the images, in pixels (`height` is
#'   `width` by default).
#' @param byrow whether the pixels of an image are stored row by row (the
#'   default), from the top left corner, or column by column.
#' @param rebuild an optional function of the matrix of the prototypes that
#'   returns their pixels, one row per unit and `width * height` columns;
#'   by default, the prototypes themselves, for a map of vector data, in
#'   the original variables for a map fitted to reduced data (see
#'   [reduced_data()]).
#' @returns An object of class `"som_prototype_images"`, a list with
#'   components `pixels` (a matrix with one row per unit and one column per
#'   pixel, row by row from the top left corner whatever `byrow`), `width`,
#'   `height` and `grid`, the prior structure of the map. `autoplot()`
#'   ([autoplot.som_prototype_images()]) draws them.
#' @family graphical tools
#' @examples
#' # 8 x 8 images of bars through the centre, of random angles and lengths,
#' # their pixels row by row
#' set.seed(1)
#' angle <- stats::runif(1000, 0, pi)
#' half_length <- stats::runif(1000, 1, 3.5)
#' pixel <- expand.grid(column = 1:8, row = 1:8) - 4.5
#' bars <- t(mapply(function(a, l) {
#'   along <- cos(a) * pixel$column + sin(a) * pixel$row
#'   across <- -sin(a) * pixel$column + cos(a) * pixel$row
#'   exp(-across^2) * stats::plogis(3 * (l - abs(along)))
#' }, angle, half_length))
#' map <- fit(som_model(som_grid(12, 10, topology = "hexagonal")), bars)
#' images <- prototype_images(map, 8)
#' images
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' # the bars turn around the map and lengthen away from its centre
#' ggplot2::autoplot(images)
#' # a window of the map, in white on black
#' ggplot2::autoplot(images,
#'   columns = 1:6, rows = 1:5, colours = c("black", "white")
#' )
#' @export
prototype_images <- function(x, width, height = width, byrow = TRUE,
                             rebuild = NULL) {
  check_som_fit(x)
  check_count(width)
  check_count(height)
  check_flag(byrow)
  grid <- x$model$grid
  if (is_sphere(grid)) {
    cli::cli_abort(
      c("The prototypes of a map on a sphere cannot be drawn as images",
        "i" = "The images are laid out on a flat grid."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  if (is.null(rebuild)) {
    if (!inherits(x, "som_numeric")) {
      cli::cli_abort(
        c("The prototypes of a map of {type_description(som_type(x))} are
          not images",
          "i" = "Give {.arg rebuild}, a function that turns them into
            pixels, such as {.code function(p) p %*% pixels}."
        ),
        class = "yasomi_error_unsupported"
      )
    }
    pixels <- original_prototypes(x)
  } else {
    if (!is.function(rebuild)) {
      cli::cli_abort(
        c("{.arg rebuild} must be a function",
          "x" = "{.arg rebuild} is {.obj_type_friendly {rebuild}}."
        )
      )
    }
    pixels <- rebuild(x$prototypes)
    if (!(is.matrix(pixels) && is.numeric(pixels))) {
      cli::cli_abort(
        c("{.arg rebuild} must return a numeric matrix",
          "x" = "It returned {.obj_type_friendly {pixels}}."
        )
      )
    }
    check_dimension(pixels, grid$size, "one row per unit",
      arg = "rebuild(x$prototypes)"
    )
  }
  check_dimension(pixels, width * height,
    paste0("one column per pixel (", width, " x ", height, ")"),
    rows = FALSE, arg = if (is.null(rebuild)) {
      "x$prototypes"
    } else {
      "rebuild(x$prototypes)"
    }
  )
  pixels <- unname(pixels)
  if (!byrow) {
    ## the pixels of each image, column by column, to row by row
    order <- as.vector(t(matrix(seq_len(width * height), height, width)))
    pixels <- pixels[, order, drop = FALSE]
  }
  structure(
    list(pixels = pixels, width = width, height = height, grid = grid),
    class = "som_prototype_images"
  )
}

#' @export
format.som_prototype_images <- function(x, ...) {
  rlang::check_dots_empty()
  # nolint start: object_usage_linter. Used in a cli message.
  units <- nrow(x$pixels)
  size <- paste(x$width, "x", x$height)
  # nolint end
  cli::cli_format_method({
    cli::cli_h2("Prototypes of a self-organising map as images")
    cli::cli_bullets(c(
      "*" = "{units} unit{?s}, images of {size} pixels.",
      "*" = "Grid: {grid_description(x$grid)}."
    ))
  })
}

#' @export
print.som_prototype_images <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Display the prototypes of a map of images
#'
#' `autoplot()` draws the images of the prototypes given by
#' [prototype_images()] as a mosaic, each image in the box of its unit,
#' laid out as the units of the map (the rows of a hexagonal grid shifted
#' by half an image, the units of a ring, a cylinder or a torus as
#' [with_shift()] moves them), in the coordinates of the displays of the
#' map: the borders of [grid_borders()] can be drawn on top. The images
#' keep their proportions. The grey levels (or the colours) are
#' interpolated by the device, which avoids the moiré of a large mosaic
#' drawn at a non-integer scale. `fortify()` gives the pixels drawn.
#'
#' @param object,model an object of class `"som_prototype_images"` returned
#'   by [prototype_images()].
#' @param data not used (an argument of the generic).
#' @param columns,rows optional ranges of the columns and of the rows of
#'   units drawn, a window of a large map, counted from the left and from
#'   the top of the drawing of the grid, from 1.
#' @param range the values of the pixels drawn with the two colours of
#'   `colours`, the values outside being drawn as the closest one; by
#'   default, the range of the pixels of all the prototypes.
#' @param colours the two colours of the scale, from the first value of
#'   `range` to the second one: white to black by default, which suits
#'   images whose background is 0, such as digits.
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns a data
#'   frame with one row per pixel drawn: `unit`, `x` and `y` (the centre
#'   of the pixel, in the coordinates of the grid) and `value`.
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' set.seed(1)
#' angle <- stats::runif(1000, 0, pi)
#' half_length <- stats::runif(1000, 1, 3.5)
#' pixel <- expand.grid(column = 1:8, row = 1:8) - 4.5
#' bars <- t(mapply(function(a, l) {
#'   along <- cos(a) * pixel$column + sin(a) * pixel$row
#'   across <- -sin(a) * pixel$column + cos(a) * pixel$row
#'   exp(-across^2) * stats::plogis(3 * (l - abs(along)))
#' }, angle, half_length))
#' # on a torus, the angle of the bars turns around one of its directions
#' grid <- som_grid(12, 10, topology = "hexagonal", wrap = "both")
#' torus <- with_shift(fit(som_model(grid), bars))
#' images <- prototype_images(torus, 8)
#' ggplot2::autoplot(images)
#' # with the borders of super-clusters
#' borders <- grid_borders(torus, super_cluster(torus, k = 4)$cluster)
#' ggplot2::autoplot(images) +
#'   ggplot2::geom_segment(
#'     ggplot2::aes(x, y, xend = xend, yend = yend),
#'     data = borders, colour = "red", linewidth = 1
#'   )
#' head(ggplot2::fortify(images))
#' @exportS3Method ggplot2::autoplot
autoplot.som_prototype_images <- function(object, columns = NULL,
                                          rows = NULL, range = NULL,
                                          colours = c("white", "black"),
                                          ...) {
  rlang::check_dots_empty()
  images_display(object, columns, rows, range, colours)$draw()
}

#' @rdname autoplot.som_prototype_images
#' @exportS3Method ggplot2::fortify
fortify.som_prototype_images <- function(model, data, columns = NULL,
                                         rows = NULL, ...) {
  rlang::check_dots_empty()
  images_display(model, columns, rows, NULL, c("white", "black"))$data
}

#' Display of the prototypes of a map as images
#'
#' @param x an object of class `"som_prototype_images"`.
#' @param columns,rows the window, or `NULL`.
#' @param range the values of the two ends of the scale, or `NULL`.
#' @param colours the two colours of the scale.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
images_display <- function(x, columns, rows, range, colours,
                           call = rlang::caller_env()) {
  layout <- image_layout(x$grid)
  units <- window_units(layout, columns, rows, call)
  two_numbers <- is.numeric(range) && length(range) == 2L &&
    all(is.finite(range))
  valid_range <- is.null(range) || (two_numbers && range[1] != range[2])
  if (is.null(range)) {
    range <- range(x$pixels, finite = TRUE)
  } else if (!valid_range) {
    cli::cli_abort(
      c("{.arg range} must be two different finite numbers",
        "x" = "{.arg range} is {.obj_type_friendly {range}}."
      ),
      call = call
    )
  }
  if (length(colours) != 2L) {
    cli::cli_abort(
      c("{.arg colours} must be two colours",
        "x" = "{.arg colours} has {length(colours)} element{?s}."
      ),
      call = call
    )
  }
  width <- x$width
  height <- x$height
  ## the pixel (i, j) of an image, i from the top, in the box of its unit
  i <- rep(seq_len(height), each = width)
  j <- rep(seq_len(width), times = height)
  data <- data.frame(
    unit = rep(units, each = width * height),
    x = rep(x$grid$pts[units, 1], each = width * height) - 0.5 +
      (j - 0.5) / width,
    y = rep(x$grid$pts[units, 2], each = width * height) +
      layout$spacing / 2 - (i - 0.5) * layout$spacing / height,
    value = as.vector(t(x$pixels[units, , drop = FALSE]))
  )
  mosaic <- image_mosaic(x, layout, units)
  draw <- function() {
    scaled <- (mosaic$values - range[1]) / (range[2] - range[1])
    scaled <- pmin(pmax(scaled, 0), 1)
    palette <- grDevices::colorRampPalette(colours)(256)
    raster <- matrix(palette[round(scaled * 255) + 1], nrow(scaled))
    raster[is.na(scaled)] <- "transparent"
    ggplot2::ggplot() +
      ggplot2::annotation_raster(grDevices::as.raster(raster),
        xmin = mosaic$xlim[1], xmax = mosaic$xlim[2],
        ymin = mosaic$ylim[1], ymax = mosaic$ylim[2], interpolate = TRUE
      ) +
      ggplot2::coord_fixed(
        ratio = height / (width * layout$spacing),
        xlim = mosaic$xlim, ylim = mosaic$ylim, expand = FALSE
      ) +
      ggplot2::theme_void()
  }
  list(data = data, draw = draw)
}

#' Rows and columns of the units of a flat grid
#'
#' @param grid a prior structure that is not a sphere.
#' @returns A list with `row`, the row of each unit from the top (from 0),
#'   `half`, its column in halves of a unit from the left (from 0: the
#'   rows of a hexagonal grid shifted to the right start at 1), and
#'   `spacing`, the distance between two rows.
#' @noRd
image_layout <- function(grid) {
  pts <- grid$pts
  spacing <- if (grid$topology == "hexagonal" && grid$ydim > 1) {
    sqrt(3) / 2
  } else {
    1
  }
  list(
    row = round((max(pts[, 2]) - pts[, 2]) / spacing),
    half = round(2 * (pts[, 1] - min(floor(pts[, 1])))),
    spacing = spacing
  )
}

#' Units of a window of a flat grid
#'
#' @param layout the list returned by `image_layout()`.
#' @param columns,rows the ranges of columns and rows, from 1, or `NULL`.
#' @param call the environment of the call, for the error messages.
#' @returns The indices of the units in the window.
#' @noRd
window_units <- function(layout, columns, rows, call) {
  column <- layout$half %/% 2 + 1
  row <- layout$row + 1
  keep <- rep(TRUE, length(row))
  for (side in c("columns", "rows")) {
    value <- if (side == "columns") columns else rows
    if (is.null(value)) {
      next
    }
    valid <- is.numeric(value) && length(value) > 0L && !anyNA(value) &&
      all(value == round(value))
    if (!valid) {
      cli::cli_abort(
        c("{.arg {side}} must be whole numbers",
          "x" = "{.arg {side}} is {.obj_type_friendly {value}}."
        ),
        call = call
      )
    }
    position <- if (side == "columns") column else row
    keep <- keep & position >= min(value) & position <= max(value)
  }
  if (!any(keep)) {
    cli::cli_abort(
      c("The window holds no unit",
        "i" = "The grid has {max(column)} column{?s} and {max(row)}
          row{?s}."
      ),
      call = call
    )
  }
  which(keep)
}

#' Mosaic of the images of the prototypes of some units
#'
#' @param x an object of class `"som_prototype_images"`.
#' @param layout the list returned by `image_layout()`.
#' @param units the units drawn.
#' @returns A list with `values`, the matrix of the values of the pixels
#'   of the mosaic (`NA` outside the images), from its top left corner,
#'   and `xlim` and `ylim`, its extent in the coordinates of the grid.
#' @noRd
image_mosaic <- function(x, layout, units) {
  width <- x$width
  height <- x$height
  ## a shift of half an image needs an even number of columns of pixels:
  ## each pixel is doubled when the width is odd
  double <- any(layout$half[units] %% 2 == 1) && width %% 2 == 1
  factor <- if (double) 2L else 1L
  columns <- rep(seq_len(width), each = factor)
  half_width <- width * factor / 2
  row <- layout$row[units] - min(layout$row[units])
  half <- layout$half[units] - min(layout$half[units])
  values <- matrix(
    NA_real_, (max(row) + 1) * height,
    (max(half) + 2) * half_width
  )
  for (k in seq_along(units)) {
    image <- matrix(x$pixels[units[k], ], height, width, byrow = TRUE)
    lines <- row[k] * height + seq_len(height)
    cells <- half[k] * half_width + seq_len(width * factor)
    values[lines, cells] <- image[, columns]
  }
  ## the left edge of the boxes of the first half column, the top edge of
  ## those of the first row
  left <- min(floor(x$grid$pts[, 1])) + min(layout$half[units]) / 2 - 0.5
  top <- max(x$grid$pts[units, 2]) + layout$spacing / 2
  list(
    values = values,
    xlim = c(left, left + ncol(values) / (width * factor)),
    ylim = c(top - (max(row) + 1) * layout$spacing, top)
  )
}
