## Glyphs of the tooltips as SVG written in R, for the displays of
## som_girafe(), whose tooltips are HTML: the glyphs that the script of the
## tooltips of som_plotly() (inst/js/plotly-tooltips.js) draws in the page,
## drawn the same way. The markup is kept short: ggiraph stores each tooltip
## escaped in an attribute of its element, where a `<` takes eight
## characters.

#' SVG of a glyph of a tooltip
#'
#' @param series the series of the glyph, a list of numerical vectors in
#'   thousandths of the scale of the glyph (see `tooltip_glyphs()`): the
#'   prototype of a unit, or the glyphs that a display draws in it.
#' @param meta the information shared by the glyphs (see
#'   `tooltip_glyphs()`): `glyph`, `size` (the width in pixels), `mean`,
#'   `clock`, `variables` (the names, when few) and `colours` (of the bars),
#'   and `highlight`, `NULL` or the index of the variable drawn in the
#'   colour of the highlights.
#' @returns A list: `svg`, the SVG element of the glyph, a string, empty
#'   without series, and `width`, its width in pixels.
#' @noRd
glyph_svg <- function(series, meta) {
  series <- Filter(length, series)
  if (length(series) == 0L) {
    return(list(svg = "", width = 0))
  }
  setting <- glyph_setting(series, meta)
  drawn <- switch(meta$glyph,
    lines = svg_lines(series, setting),
    bars = svg_bars(series, setting, meta$colours),
    tests = svg_tests(setting, meta$threshold),
    svg_stars(series, setting, isTRUE(meta$clock))
  )
  frame <- drawn$frame
  svg <- sprintf(
    paste0(
      "<svg width=\"%s\" height=\"%s\"",
      " viewBox=\"%s\" style=\"display:block;margin:6px auto 2px\">%s</svg>"
    ),
    svg_number(frame[3] - frame[1]), svg_number(frame[4] - frame[2]),
    paste(svg_number(c(frame[1:2], frame[3:4] - frame[1:2])), collapse = " "),
    paste(drawn$elements, collapse = "")
  )
  list(svg = svg, width = frame[3] - frame[1])
}

#' What every glyph of a tooltip needs
#'
#' @param series the series of the glyph.
#' @param meta the information shared by the glyphs.
#' @returns A list: `n`, the number of variables; `size`, the width;
#'   `values`, the series in \[0, 1\]; `mean`, the mean or `NULL`; `names`,
#'   the names of the variables or `NULL`; `highlight`, the index of the
#'   variable highlighted or 0; `single`, whether there is one series, drawn
#'   filled, or several, drawn lighter.
#' @noRd
glyph_setting <- function(series, meta) {
  n <- length(series[[1]])
  names <- unlist(meta$variables)
  mean <- unlist(meta$mean)
  highlight <- meta$highlight %||% 0L
  if (is.na(highlight) || highlight < 1L || highlight > n) {
    highlight <- 0L
  }
  list(
    n = n,
    size = if (isTRUE(meta$size > 0)) meta$size else 120,
    values = lapply(series, function(values) as.numeric(values) / 1000),
    mean = if (length(mean) == n) mean / 1000,
    names = if (length(names) == n) names,
    highlight = highlight,
    single = length(series) == 1L
  )
}

#' Stars of a tooltip
#'
#' @param series the series of the glyph.
#' @param setting the setting of the glyph (see `glyph_setting()`).
#' @param clock whether the axes start at the top and turn clockwise.
#' @returns A list: `elements`, the SVG elements, and `frame`, the box
#'   `c(x0, y0, x1, y1)` that holds them.
#' @noRd
svg_stars <- function(series, setting, clock) {
  n <- setting$n
  radius <- setting$size / 2
  angles <- 2 * pi * (seq_len(n) - 1) / n
  ## the unit vectors of the axes, y downwards
  dx <- if (clock) sin(angles) else cos(angles)
  dy <- -(if (clock) cos(angles) else sin(angles))
  points <- function(values) {
    if (n == 1L) {
      ## a single variable: a ray from the centre
      return(svg_points(c(0, radius * values * dx), c(0, radius * values * dy)))
    }
    svg_points(radius * values * dx, radius * values * dy)
  }
  chosen <- seq_len(n) == setting$highlight
  axes <- svg_path(
    sprintf("M0 0L%s %s", svg_number(radius * dx), svg_number(radius * dy)),
    stroke = glyph_colours()$axis
  )
  elements <- c(
    axes,
    if (any(chosen)) {
      svg_path(
        sprintf(
          "M0 0L%s %s", svg_number(radius * dx[chosen]),
          svg_number(radius * dy[chosen])
        ),
        stroke = glyph_colours()$accent, width = 2
      )
    }
  )
  frame <- c(-radius, -radius, radius, radius)
  if (!is.null(setting$names)) {
    ## the names beyond the ends of their axes
    at <- radius + 4
    anchor <- ifelse(dx > 0.3, "start", ifelse(dx < -0.3, "end", "middle"))
    baseline <- ifelse(dy > 0.3, "hanging",
      ifelse(dy < -0.3, "auto", "middle")
    )
    labels <- svg_names(
      setting$names, at * dx, at * dy, anchor, baseline, chosen
    )
    elements <- c(elements, labels$elements)
    frame <- svg_union(frame, labels$frame)
  }
  if (!is.null(setting$mean)) {
    elements <- c(elements, sprintf(
      paste0(
        "<polygon points=\"%s\" fill=\"none\" stroke=\"%s\"",
        " stroke-dasharray=\"3,2\"/>"
      ),
      points(setting$mean), glyph_colours()$mean
    ))
  }
  elements <- c(elements, vapply(seq_along(setting$values), function(k) {
    style <- glyph_style(setting)
    sprintf(
      paste0(
        "<polygon points=\"%s\" fill=\"%s\" stroke=\"%s\"",
        " stroke-linejoin=\"round\"/>"
      ),
      points(setting$values[[k]]), style$fill, style$stroke
    )
  }, character(1)))
  if (any(chosen)) {
    elements <- c(elements, svg_dots(
      setting,
      function(value) radius * value * dx[chosen],
      function(value) radius * value * dy[chosen]
    ))
  }
  list(elements = elements, frame = svg_union(frame, NULL, margin = 2))
}

#' Profiles of a tooltip
#'
#' @param series the series of the glyph.
#' @param setting the setting of the glyph (see `glyph_setting()`).
#' @returns A list: `elements`, the SVG elements, and `frame`, the box
#'   `c(x0, y0, x1, y1)` that holds them.
#' @noRd
svg_lines <- function(series, setting) {
  height <- round(0.6 * setting$size)
  slots <- svg_slots(setting, height)
  x <- slots$x
  points <- function(values) {
    if (setting$n == 1L) {
      ## a single variable: a dash across its slot
      return(svg_points(
        x + c(-0.4, 0.4) * slots$slot, rep(height * (1 - values), 2)
      ))
    }
    svg_points(x, height * (1 - values))
  }
  chosen <- seq_len(setting$n) == setting$highlight
  elements <- c(
    slots$elements,
    svg_path(
      sprintf("M%s 0V%s", svg_number(x), height),
      stroke = glyph_colours()$axis
    ),
    if (any(chosen)) {
      svg_path(
        sprintf("M%s 0V%s", svg_number(x[chosen]), height),
        stroke = glyph_colours()$accent, width = 2
      )
    },
    if (!is.null(setting$mean)) {
      sprintf(
        paste0(
          "<polyline points=\"%s\" fill=\"none\" stroke=\"%s\"",
          " stroke-dasharray=\"3,2\"/>"
        ),
        points(setting$mean), glyph_colours()$mean
      )
    },
    vapply(seq_along(setting$values), function(k) {
      style <- glyph_style(setting)
      sprintf(
        paste0(
          "<polyline points=\"%s\" fill=\"none\" stroke=\"%s\"",
          " stroke-width=\"%s\" stroke-linejoin=\"round\"/>"
        ),
        points(setting$values[[k]]), style$stroke, style$width
      )
    }, character(1)),
    if (any(chosen)) {
      svg_dots(
        setting, function(value) x[chosen] + 0 * value,
        function(value) height * (1 - value)
      )
    }
  )
  list(elements = elements, frame = slots$frame)
}

#' Bars of a tooltip
#'
#' Several series share each slot; the bars of the other variables are
#' dimmed when one is highlighted, or grey bars are drawn in the colour of
#' the highlights, as the glyph of the script of the tooltips.
#'
#' @param series the series of the glyph.
#' @param setting the setting of the glyph (see `glyph_setting()`).
#' @param colours `NULL` or the colours of the variables.
#' @returns A list: `elements`, the SVG elements, and `frame`, the box
#'   `c(x0, y0, x1, y1)` that holds them.
#' @noRd
svg_bars <- function(series, setting, colours) {
  n <- setting$n
  height <- round(0.6 * setting$size)
  slots <- svg_slots(setting, height)
  slot <- slots$slot
  colours <- unlist(colours)
  coloured <- length(colours) == n
  chosen <- seq_len(n) == setting$highlight
  width <- 0.8 * slot / length(setting$values)
  fill <- if (coloured) {
    colours
  } else {
    ifelse(chosen, glyph_colours()$accent, "#A6A6A6")
  }
  dimmed <- coloured & setting$highlight > 0 & !chosen
  bars <- unlist(lapply(seq_along(setting$values), function(k) {
    top <- height * (1 - setting$values[[k]])
    sprintf(
      "<rect x=\"%s\" y=\"%s\" width=\"%s\" height=\"%s\" fill=\"%s\"%s/>",
      svg_number((seq_len(n) - 0.9) * slot + (k - 1) * width),
      svg_number(top), svg_number(width), svg_number(height - top), fill,
      ifelse(dimmed, " fill-opacity=\"0.3\"", "")
    )
  }))
  elements <- c(
    slots$elements, bars,
    svg_path(sprintf("M0 %sH%s", height, svg_number(setting$size)),
      stroke = "#595959"
    ),
    if (!is.null(setting$mean)) {
      y <- svg_number(height * (1 - setting$mean))
      sprintf(
        "<path d=\"%s\" stroke=\"#000000\" stroke-dasharray=\"3,2\"/>",
        paste0(
          "M", svg_number((seq_len(n) - 1) * slot), " ", y, "H",
          svg_number(seq_len(n) * slot),
          collapse = ""
        )
      )
    }
  )
  list(elements = elements, frame = slots$frame)
}

#' Slots of the profiles and the bars of a tooltip
#'
#' @param setting the setting of the glyph (see `glyph_setting()`).
#' @param height the height of the glyph.
#' @returns A list: `slot`, the width of the slot of each variable; `x`,
#'   the middle of each slot; `elements`, the names of the variables below
#'   the slots, turned; `frame`, the box that holds the glyph and its names.
#' @noRd
svg_slots <- function(setting, height) {
  slot <- setting$size / setting$n
  x <- (seq_len(setting$n) - 0.5) * slot
  frame <- c(0, 0, setting$size, height)
  elements <- NULL
  if (!is.null(setting$names)) {
    labels <- svg_names(
      setting$names, x, rep(height + 6, setting$n), "end", "middle",
      seq_len(setting$n) == setting$highlight,
      turned = TRUE
    )
    elements <- labels$elements
    frame <- svg_union(frame, labels$frame)
  }
  list(
    slot = slot, x = x, elements = elements,
    frame = svg_union(frame, NULL, margin = 2)
  )
}

#' Test values of a tooltip
#'
#' The test values of the description of a group (see `description_tips()`),
#' one horizontal bar per variable or level from the zero line, red above
#' the mean and blue below, pale within the threshold (the dashed lines),
#' the names of the strong values in bold black.
#'
#' @param setting the setting of the glyph (see `glyph_setting()`): its
#'   single series are the test values, divided by the largest one.
#' @param threshold `NULL` or the threshold of the labels, divided by the
#'   largest test value.
#' @returns A list: `elements`, the SVG elements, and `frame`, the box
#'   `c(x0, y0, x1, y1)` that holds them.
#' @noRd
svg_tests <- function(setting, threshold) {
  values <- setting$values[[1]]
  n <- setting$n
  row <- 13
  height <- n * row
  centre <- setting$size / 2
  threshold <- threshold %||% 0
  strong <- abs(values) >= threshold
  length <- abs(values) * centre
  bars <- sprintf(
    "<rect x=\"%s\" y=\"%s\" width=\"%s\" height=\"%s\" fill=\"%s\"%s/>",
    svg_number(ifelse(values > 0, centre, centre - length)),
    svg_number((seq_len(n) - 1) * row + 2), svg_number(length), row - 4,
    ifelse(values > 0, "#B2182B", "#2166AC"),
    ifelse(strong, "", " fill-opacity=\"0.35\"")
  )
  names <- if (!is.null(setting$names)) {
    svg_names(setting$names, -4, (seq_len(n) - 0.5) * row, "end", "middle",
      chosen = strong & values != 0, longest = 24L, accent = "#000000"
    )
  }
  elements <- c(
    bars, names$elements,
    svg_path(sprintf("M%s 0V%s", svg_number(centre), height),
      stroke = "#595959"
    ),
    if (threshold > 0 && threshold <= 1) {
      x <- svg_number(centre + c(-1, 1) * threshold * centre)
      sprintf(
        "<path d=\"%s\" stroke=\"%s\" stroke-dasharray=\"3,2\"/>",
        paste0("M", x, " 0V", height, collapse = ""), glyph_colours()$mean
      )
    }
  )
  list(
    elements = elements,
    frame = svg_union(c(0, 0, setting$size, height), names$frame, margin = 2)
  )
}

#' Names of the variables of a glyph of a tooltip
#'
#' A name longer than `longest` characters is shortened; a chosen one is
#' bold, in the colour `accent`.
#'
#' @param names the names.
#' @param x,y the positions of the names.
#' @param anchor,baseline their `text-anchor` and `dominant-baseline`.
#' @param chosen whether each name is chosen.
#' @param turned whether the names are turned by 45 degrees, ending at their
#'   positions.
#' @param longest the longest name written whole.
#' @param accent the colour of the names chosen, the colour of the
#'   highlights by default.
#' @returns A list: `elements`, the SVG elements, and `frame`, the box of
#'   the names, estimated (a character takes six pixels).
#' @noRd
svg_names <- function(names, x, y, anchor, baseline, chosen,
                      turned = FALSE, longest = 16L,
                      accent = glyph_colours()$accent) {
  names <- as.character(names)
  long <- nchar(names) > longest
  names[long] <- paste0(substr(names[long], 1L, longest - 1L), "\u2026")
  width <- 6 * nchar(names)
  rotation <- if (turned) {
    sprintf(" transform=\"rotate(-45 %s %s)\"", svg_number(x), svg_number(y))
  } else {
    ""
  }
  elements <- sprintf(
    paste0(
      "<text x=\"%s\" y=\"%s\" font-size=\"10\" fill=\"%s\"%s",
      " text-anchor=\"%s\" dominant-baseline=\"%s\"%s>%s</text>"
    ),
    svg_number(x), svg_number(y),
    ifelse(chosen, accent, "#595959"),
    ifelse(chosen, " font-weight=\"bold\"", ""), anchor, baseline,
    rotation, html_escape(names)
  )
  if (turned) {
    ## the text goes down to the left of its end
    extent <- width / sqrt(2)
    frame <- c(min(x - extent), min(y), max(x), max(y + extent + 6))
  } else {
    left <- x - ifelse(anchor == "start", 0, ifelse(anchor == "end", 1, 0.5)) *
      width
    top <- y - ifelse(baseline == "hanging", 0,
      ifelse(baseline == "auto", 10, 6)
    )
    frame <- c(min(left), min(top), max(left + width), max(top + 12))
  }
  list(elements = elements, frame = frame)
}

#' Dots of the variable highlighted on the series of a glyph
#'
#' @param setting the setting of the glyph (see `glyph_setting()`).
#' @param x,y functions giving the position of the dot of a value of the
#'   variable highlighted.
#' @returns The SVG elements of the dots, the first series in front.
#' @noRd
svg_dots <- function(setting, x, y) {
  k <- setting$highlight
  order <- rev(seq_along(setting$values))
  vapply(order, function(s) {
    value <- setting$values[[s]][k]
    first <- s == 1L
    sprintf(
      "<circle cx=\"%s\" cy=\"%s\" r=\"%s\" fill=\"%s\"%s/>",
      svg_number(x(value)), svg_number(y(value)),
      if (first) 3 else 2, glyph_colours()$accent,
      if (first) "" else " fill-opacity=\"0.7\""
    )
  }, character(1))
}

#' Style of the series of a glyph of a tooltip
#'
#' @param setting the setting of the glyph (see `glyph_setting()`).
#' @returns A list: `fill`, `stroke` and `width`: a single series is
#'   filled, several ones lighter.
#' @noRd
glyph_style <- function(setting) {
  if (setting$single) {
    list(fill = "rgba(0,0,0,0.15)", stroke = "#000000", width = 1.5)
  } else {
    list(fill = "none", stroke = "rgba(0,0,0,0.45)", width = 1.5)
  }
}

#' Colours of the glyphs of the tooltips
#'
#' @returns A list: `axis`, `mean` and `accent`, the colour of the
#'   highlights (see `highlight_colour()`), as in the script of the
#'   tooltips.
#' @noRd
glyph_colours <- function() {
  list(axis = "#D9D9D9", mean = "#808080", accent = highlight_colour())
}

#' A path of SVG
#'
#' @param d the commands of the path, pasted together.
#' @param stroke its colour.
#' @param width its width.
#' @returns The SVG element.
#' @noRd
svg_path <- function(d, stroke, width = 1) {
  sprintf(
    "<path d=\"%s\" stroke=\"%s\"%s/>", paste(d, collapse = ""), stroke,
    if (width == 1) "" else sprintf(" stroke-width=\"%s\"", width)
  )
}

#' Points of a polygon or a polyline of SVG
#'
#' @param x,y the coordinates.
#' @returns The value of the `points` attribute.
#' @noRd
svg_points <- function(x, y) {
  paste(svg_number(x), svg_number(y), sep = ",", collapse = " ")
}

#' Numbers of SVG
#'
#' @param x numbers.
#' @returns Their text, with at most one decimal, without trailing zeros.
#' @noRd
svg_number <- function(x) {
  text <- sprintf("%.1f", x)
  text <- sub("\\.0$", "", text)
  sub("^-0$", "0", text)
}

#' Union of the boxes of a glyph
#'
#' @param frame a box `c(x0, y0, x1, y1)`.
#' @param other `NULL` or another box.
#' @param margin the margin added around the union.
#' @returns The box that holds both, with the margin.
#' @noRd
svg_union <- function(frame, other, margin = 0) {
  if (!is.null(other)) {
    frame <- c(pmin(frame[1:2], other[1:2]), pmax(frame[3:4], other[3:4]))
  }
  frame + c(-margin, -margin, margin, margin)
}
