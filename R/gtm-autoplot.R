## ggplot2 displays of a fitted GTM: its own displays (posterior means,
## responsibilities, magnification factors, posterior mass, log-likelihood),
## and the displays of the mapping shared with the self-organising maps
## (R/autoplot.R), built as the displays of the maps (see the top of
## R/autoplot.R).

#' Plot a fitted generative topographic mapping
#'
#' `autoplot()` draws the displays of a generative topographic mapping
#' (GTM, see [fit.gtm_model()]): the positions of the observations on the
#' map, their posterior distributions, the magnification factors of the
#' mapping and the mapping itself. `fortify()` gives the data drawn by
#' `autoplot()`, for custom plots.
#'
#' A GTM places each observation by a probability distribution over its
#' units, their responsibilities for it (see [responsibilities()]), and
#' maps its latent space smoothly onto a surface in the space of the data.
#' Its displays follow: the posterior means of the observations (see
#' [posterior_means()]) replace their best matching units, and the
#' magnification factors of the mapping (see [magnification()]) replace
#' the u-matrix and the displays derived from it (Bishop, Svensén and
#' Williams, 1997). The display is chosen by `type`:
#'
#' - `"means"` (default): the posterior means of the observations (those
#'   of the training data, or `new_data`), as points coloured by `colour`
#'   and labelled by `labels`, over the magnification factors in shades of
#'   grey (dark where the map stretches, see `form`), or within the
#'   outline of the map with `background = "none"`.
#' - `"responsibilities"`: the responsibilities of the units for the
#'   observation `observation`, which show how sure its position is, with
#'   its posterior mean as a white dot. The units only sample the latent
#'   space of the GTM, and their cells mean nothing: by default (`form =
#'   "smooth"`), the responsibilities are smoothed over the map by a
#'   Gaussian of a standard deviation of half a unit spacing; with `form =
#'   "cells"`, each fills the cell of its unit.
#' - `"magnification"`: the magnification factors of the mapping, the
#'   ratio between the area of the image of a small region of the map in
#'   the space of the data and that of the region (see `form`). The
#'   mapping is defined over the whole map, not only at the units: by
#'   default, the factors are computed at the nodes of a fine regular grid
#'   (ten per unit spacing) and drawn as filled contours, in bands whose
#'   limits grow geometrically, as the smooth u-matrix of a self-organising
#'   map (see [autoplot.som_prototype_dist()]); maps of more than 1000
#'   units have fewer nodes, about 100,000. On a sphere, each node is
#'   brought back to the sphere by the inverse of the projection.
#' - `"mass"`: the posterior mass of each unit, the sum of the
#'   responsibilities of the unit for the observations (weighted by the
#'   weights of the training observations): the expected number of
#'   observations of the unit, a hit map in which each observation is
#'   shared among the units by its posterior distribution; smoothed or in
#'   cells, as the responsibilities.
#' - `"components"`: the component planes, one panel per variable: the
#'   value of the variable at each place of the map, the coordinate of the
#'   mapping, which is the mean of the observations generated there. By
#'   default (`form = "smooth"`), the values are computed over the whole
#'   map, at the nodes of the magnification; with `form = "cells"`, those
#'   of the prototypes are drawn in the cells of their units, as for a
#'   self-organising map (see [autoplot.som_fit()]). The planes are as
#'   detailed as the basis allows, and the noise has the same variance for
#'   every variable: a plane does not show how well the map explains its
#'   variable, which the title of the plane gives when the map keeps its
#'   data, as the share of its variance explained by the reconstructions
#'   of the observations (the means of the prototypes weighted by their
#'   responsibilities). A plane is also defined where no observation
#'   lies, between groups of observations and in the corners, where the
#'   mapping only interpolates or extrapolates (as the prototype of an
#'   empty unit of a self-organising map): with `fade = TRUE` (default,
#'   when the map keeps its data), the planes are faded there, from half
#'   the mean density of the observations over the map to none. The
#'   density is the posterior mass of the units (see `"mass"`) smoothed
#'   over a unit spacing. A GTM of principal coordinates draws the planes
#'   of the original variables (see the section "Principal coordinates" of
#'   [fit.gtm_model()]).
#'
#'   A GTM fitted with factors (see the section "Factors and formulas" of
#'   [fit.gtm_model()]) draws one plane per variable, and `variables` then
#'   names the variables of the data, not their columns. A factor is drawn
#'   whole, from the proportions of its levels that the mapping gives at
#'   each place of the map (the coordinates of its indicators, their
#'   coding undone): its main level, the level of largest proportion, whose
#'   colour fades to white as this proportion decreases. With `"bars"` in
#'   `form`, the proportions of the levels at each unit are drawn as bars,
#'   and with `"props"` each level has its own plane. The title of the
#'   plane of a factor gives the share of the variance of its indicators,
#'   taken together as the map codes them, that the map explains. The
#'   planes of several kinds are one plot each, combined by patchwork (in
#'   Suggests).
#'
#'   `planes`, a one-sided formula, chooses the planes, in its order, as
#'   for a self-organising map (see [autoplot.som_fit()]): each term
#'   separated by `+` gives one plane or more. A training variable shows
#'   the mapping, as above, a factor of the training data included. Any
#'   other term is evaluated in `data`, one row
#'   per training observation (by default the training data of a GTM of
#'   vector data), and drawn as a property landscape (Lin et al., 2018):
#'   - a term giving one number per observation, such as `log(gdp)`, gives
#'     the mean of these numbers at each unit, weighted by the
#'     responsibilities of the unit for the observations (and their
#'     weights), missing values left out. By default, the weighted sums are
#'     smoothed over the map by a Gaussian of a standard deviation of half
#'     a unit spacing, as the posterior mass, and the plane is their ratio;
#'     with `form = "cells"`, each unit fills its cell. The title of the
#'     plane gives the share of the variance of the numbers explained by
#'     the map, by leave-one-out: each observation is predicted by the mean
#'     of the values of the units weighted by its responsibilities, these
#'     values being computed without it (the landscape of all the
#'     observations would predict each one in part by itself). It is
#'     negative when the predictions are worse than the mean;
#'   - a factor (or characters or logicals), or `main(x)`, gives its main
#'     level: at each place of the map, the level of largest posterior
#'     count (the sum of the responsibilities for the observations of the
#'     level), the frequent levels being favoured. Its colour fades to
#'     white as the share of this level in the counts decreases, where
#'     several levels mix. `props(x)` gives one plane per level, its share
#'     in the counts, `counts(x)` its posterior count, and `bars(x)` the
#'     counts of the levels of each unit as bars. With `balanced = TRUE`,
#'     e.g. `main(x, balanced = TRUE)`, the counts of each level are
#'     divided by its total, then multiplied by the mean total of the
#'     levels, as if all the levels had the same weight: the class
#'     landscapes of Lin et al. (2018), which scale the responsibilities
#'     of a minority class by the ratio of the sizes of the classes. The
#'     map then shows where each level is over-represented, relatively to
#'     the whole data, even a rare one. `form` also chooses the
#'     form of a factor that is not summarised by these functions:
#'     `"main"` (default), `"props"` or `"bars"`, e.g. `form = c("cells",
#'     "bars")`.
#'
#'   The units of a GTM share each observation by their responsibilities,
#'   and hold none of their own: the summaries per unit of a
#'   self-organising map, such as `n()` or `median(x)`, are refused. The
#'   planes are faded where the observations are scarce, as above, and
#'   combined as those of a self-organising map: the facets of one plot
#'   when they are all numerical, otherwise one plot per plane combined
#'   by patchwork (in Suggests). A GTM of dissimilarities or of a kernel
#'   draws the planes of `data` only.
#'
#'   With `new_data`, the terms evaluated on observations describe the new
#'   observations instead of the training ones: `data` gives their
#'   variables, one row per new observation, their responsibilities weigh
#'   them, and the planes fade where they are scarce. A collection of
#'   compounds projected onto a map gives its property landscapes in Lin et
#'   al. (2018); two collections stacked in `new_data`, with a factor
#'   telling them apart, give their comparative landscape,
#'   `main(collection, balanced = TRUE)`: the collection over-represented
#'   at each place, relatively to its size, fading where they mix.
#' - `"prototypes"` and `"projection"`: the mapping, as for a
#'   self-organising map (see [autoplot.som_fit()]): the prototypes drawn
#'   as glyphs, and the map in the space of the data. A GTM with
#'   multinomial factors has no `"projection"` display: its principal axes
#'   are those of distances between the observations, which the model does
#'   not define (see the section "Multinomial factors" of
#'   [fit()][fit.gtm_model]).
#' - `"training"`: the log-likelihood of the training data at each
#'   iteration of the EM algorithm ([training_quality()] recomputes other
#'   measures).
#' - `"saliency"`: for a GTM fitted with the saliency of its variables
#'   (see [gtm_saliency()]), the saliencies as bars, the most salient
#'   variable at the top (`form = "bars"`, the default for estimated
#'   saliencies), the saliencies at each iteration of the EM algorithm
#'   (`form = "history"`), or the share of the variance of each variable
#'   that the map explains (`form = "explained"`, the default for given
#'   saliencies): one minus the ratio of the variance of its noise to the
#'   variance of its observations, which a variable of saliency 0 does
#'   not have.
#'
#' `borders` draws thick lines between the cells of neighbouring units of
#' different groups (see [grid_borders()]), e.g. different super-clusters
#' (see [super_cluster()]), over the displays drawn on the grid: all but
#' `"projection"`, `"training"` and `"saliency"`.
#'
#' The maps are drawn with equal scales on both axes and without axes.
#' Numerical values use the viridis scales, other values the default
#' scales of ggplot2: adding a scale to the plot replaces them. An argument
#' that does not apply to `type` is ignored with a warning.
#'
#' @param object,model a fitted GTM, an object of class `"gtm_fit"` (see
#'   [fit.gtm_model()]).
#' @param type the display (see Details).
#' @param new_data for `"means"`, `"responsibilities"`, `"mass"` and
#'   `"components"` with `planes`: `NULL` (default, the training
#'   observations, kept in the map) or new observations, represented as the
#'   training data.
#' @param colour for `"means"`: `NULL` (default) or the values used to
#'   colour the points, one per observation (a numerical vector, a factor,
#'   or a character or logical vector turned into a factor).
#' @param labels for `"means"`: `FALSE` (default), `TRUE` to write the
#'   names of the observations (the row names of the data) next to their
#'   points, or the labels, one per observation (the missing and empty ones
#'   being skipped).
#' @param background for `"means"`: `"magnification"` (default) or
#'   `"none"`.
#' @param form for `"magnification"`, the magnification behind `"means"`,
#'   `"responsibilities"`, `"mass"` and `"components"`: `"smooth"`
#'   (default), the values computed or smoothed over the whole map (filled
#'   contours of the magnification factors), or `"cells"`, the values of
#'   the units in their cells (the magnification factors on a logarithmic
#'   scale). For `"components"`, also the form of the factors, those of
#'   the training data and those of `planes`: `"main"` (default),
#'   `"props"` or `"bars"` (see Details). For `"saliency"`: `"bars"`,
#'   `"history"` or `"explained"`.
#' @param observation for `"responsibilities"`: the observation, its index
#'   or its name (a row name of the data).
#' @param variables,common_scale,order for `"components"`: see
#'   [autoplot.som_fit()].
#' @param planes for `"components"`: `NULL` (default) or a one-sided
#'   formula of the planes to draw, training variables or properties of
#'   the observations (see Details).
#' @param data for `"components"` with `planes`: `NULL` (default, the
#'   training data of a GTM of vector data) or a data frame with one row
#'   per training observation, or per new observation with `new_data`, in
#'   which the terms of `planes` are evaluated. For `fortify()`, the
#'   argument of the generic.
#' @param fade for `"components"`: whether to fade the planes where the
#'   observations are scarce (default `TRUE`, see Details); the map must
#'   keep its data.
#' @param values,glyph,global_scale,clock for `"prototypes"`: see
#'   [autoplot.som_fit()].
#' @param borders for the displays on the grid: `NULL` (default) or a group
#'   for each unit, a vector with one value per unit (see Details).
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns a data
#'   frame (which does not depend on `borders`):
#'
#'   - `"means"`: one row per observation, with columns `observation` (its
#'     index), `x` and `y` (its posterior mean, in the coordinates of the
#'     displays), `unit` (its unit of largest responsibility), and
#'     `colour` and `label` when they are given;
#'   - `"magnification"`: with `form = "smooth"`, one row per node of the
#'     regular grid, with columns `x`, `y` and `magnification` (missing
#'     outside the map of a sphere); with `form = "cells"`, as
#'     `"responsibilities"` in cells;
#'   - `"responsibilities"` and `"mass"`: with `form = "smooth"`, one row
#'     per node of the regular grid, with columns `x`, `y` and
#'     `responsibility` or `mass` (missing outside the map of a sphere);
#'     with `form = "cells"`, the cells of [grid_cells()], with the value
#'     of their unit in a column `responsibility` or `mass` (and
#'     `magnification` for `"magnification"` with `form = "cells"`);
#'   - `"components"`: with `form = "smooth"`, one row per node and
#'     variable, with columns `x`, `y`, `variable`, `value` and `relative`
#'     (the value rescaled between 0 and 1 for each variable), missing
#'     outside the map of a sphere; with `form = "cells"`, see
#'     [fortify.som_fit()]; in both forms, when the map keeps its data, a
#'     column `r_squared`, the share of the variance of the variable
#'     explained by the map, and with `fade = TRUE` a column `density`, the
#'     density of the observations relative to its mean over the map. With
#'     `planes`, and for a GTM fitted with factors, the columns of
#'     [fortify.som_fit()] (`unit`, `x`, `y`,
#'     `group`, `variable`, `kind`, `value`, `relative` and `level`): the
#'     smooth planes give their nodes, `unit` and `group` missing, the main
#'     level of a factor its share in `value`; the cells and the bars give
#'     their polygons. `r_squared` is missing for the planes of the levels
#'     of a factor that is not a training variable;
#'   - `"prototypes"` and `"projection"`: see [fortify.som_fit()];
#'   - `"training"`: one row per iteration, with columns `iteration` and
#'     `log_likelihood`;
#'   - `"saliency"`: one row per variable, with columns `variable`,
#'     `saliency` and `explained` (the share of its variance that the map
#'     explains, `NA` for a saliency of 0), or with `form = "history"` one
#'     row per iteration and variable, with columns `iteration`,
#'     `variable` and `saliency`.
#' @references Bishop, C. M., Svensén, M. and Williams, C. K. I. (1997)
#'   Magnification factors for the GTM algorithm, *Proceedings of the 5th
#'   IEE International Conference on Artificial Neural Networks*, 64--69,
#'   \doi{10.1049/cp:19970703}.
#'
#'   Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998) GTM: the
#'   generative topographic mapping, *Neural Computation*, 10(1), 215--234,
#'   \doi{10.1162/089976698300017953}.
#'
#'   Lin, A., Horvath, D., Afonina, V., Marcou, G., Reymond, J.-L. and
#'   Varnek, A. (2018) Mapping of the available chemical space versus the
#'   chemical universe of lead-like compounds, *ChemMedChem*, 13(6),
#'   540--554, \doi{10.1002/cmdc.201700561}.
#' @seealso [autoplot.som_fit()] for the displays of the self-organising
#'   maps.
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' X <- scale(iris[1:4])
#' gtm <- fit(gtm_model(som_grid(14, 10, topology = "hexagonal")), X)
#'
#' autoplot(gtm, colour = iris$Species)
#' autoplot(gtm, colour = iris$Species, background = "none")
#' autoplot(gtm, type = "responsibilities", observation = 71)
#' autoplot(gtm, type = "magnification")
#' autoplot(gtm, type = "mass")
#' autoplot(gtm, type = "components")
#' autoplot(gtm, type = "projection")
#' autoplot(gtm, type = "training")
#'
#' # the posterior means of new observations, with labels
#' some <- c(1, 51, 101)
#' species <- as.character(iris$Species[some])
#' autoplot(gtm, new_data = X[some, ], labels = species)
#'
#' # a training variable, a property and the class landscape of the species
#' autoplot(gtm,
#'   type = "components", data = iris,
#'   planes = ~ Petal.Length + I(Petal.Width / Petal.Length) + Species
#' )
#' @exportS3Method ggplot2::autoplot
autoplot.gtm_fit <- function(object,
                             type = c(
                               "means", "responsibilities", "magnification",
                               "mass", "components", "prototypes",
                               "projection", "training", "saliency"
                             ),
                             new_data = NULL,
                             colour = NULL,
                             labels = FALSE,
                             background = c("magnification", "none"),
                             form = c("smooth", "cells"),
                             observation = NULL,
                             variables = NULL,
                             planes = NULL,
                             data = NULL,
                             common_scale = FALSE,
                             order = c("data", "correlation"),
                             fade = TRUE,
                             values = NULL,
                             glyph = c("lines", "stars", "bars"),
                             global_scale = FALSE,
                             clock = FALSE,
                             borders = NULL,
                             ...) {
  rlang::check_dots_empty()
  ## the labels must be taken before the arguments are evaluated
  colour_label <- argument_label(rlang::enquo(colour))
  type <- match.arg(type)
  given <- given_arguments(gtm_display_arguments())
  options <- list(
    new_data = new_data, colour = colour, labels = labels,
    background = background, form = form, observation = observation,
    variables = variables, planes = planes, data = data,
    common_scale = common_scale, order = order,
    fade = fade,
    values = values, glyph = glyph, global_scale = global_scale,
    clock = clock, borders = borders, colour_label = colour_label,
    values_label = "values"
  )
  gtm_display(object, type, options, given)$draw()
}

#' @rdname autoplot.gtm_fit
#' @exportS3Method ggplot2::fortify
fortify.gtm_fit <- function(model, data,
                            type = c(
                              "means", "responsibilities", "magnification",
                              "mass", "components", "prototypes",
                              "projection", "training", "saliency"
                            ),
                            new_data = NULL,
                            colour = NULL,
                            labels = FALSE,
                            background = c("magnification", "none"),
                            form = c("smooth", "cells"),
                            observation = NULL,
                            variables = NULL,
                            planes = NULL,
                            common_scale = FALSE,
                            order = c("data", "correlation"),
                            fade = TRUE,
                            values = NULL,
                            glyph = c("lines", "stars", "bars"),
                            global_scale = FALSE,
                            clock = FALSE,
                            borders = NULL,
                            ...) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  given <- given_arguments(gtm_display_arguments())
  options <- list(
    new_data = new_data, colour = colour, labels = labels,
    background = background, form = form, observation = observation,
    variables = variables, planes = planes,
    data = if (!missing(data)) data, common_scale = common_scale,
    order = order,
    fade = fade,
    values = values, glyph = glyph, global_scale = global_scale,
    clock = clock, borders = borders, colour_label = "colour",
    values_label = "values"
  )
  gtm_display(model, type, options, given)$data
}

#' Arguments of the displays of a fitted GTM
#'
#' @returns The names of the arguments of `autoplot.gtm_fit()` that apply
#'   to some of the displays only.
#' @noRd
gtm_display_arguments <- function() {
  c(
    "new_data", "colour", "labels", "background", "form", "observation",
    "variables", "planes", "data", "common_scale", "order", "fade",
    "values", "glyph", "global_scale", "clock", "borders"
  )
}

#' Arguments used by a display of a fitted GTM
#'
#' @param type the display of `autoplot.gtm_fit()`.
#' @returns The names of the arguments of `gtm_display_arguments()` that
#'   the display uses.
#' @noRd
gtm_display_used <- function(type) {
  switch(type,
    means = c(
      "new_data", "colour", "labels", "background", "form", "borders"
    ),
    responsibilities = c("new_data", "observation", "form", "borders"),
    magnification = c("form", "borders"),
    mass = c("new_data", "form", "borders"),
    components = c(
      "variables", "planes", "data", "new_data", "common_scale", "order",
      "form", "fade", "borders"
    ),
    prototypes = c("values", "glyph", "global_scale", "clock", "borders"),
    saliency = "form",
    projection = ,
    training = character()
  )
}

#' Display of a fitted GTM
#'
#' @param object a fitted GTM.
#' @param type the display.
#' @param options a list of the arguments of `autoplot.gtm_fit()`, plus the
#'   labels of the `colour` and `values` arguments.
#' @param given the names of the arguments that were given.
#' @param call the environment of the call, for the error messages.
#' @param extra the names of other arguments that the display uses (those
#'   of the tooltips of the interactive displays).
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
gtm_display <- function(object, type, options, given,
                        call = rlang::caller_env(), extra = character()) {
  check_gtm_fit(object, arg = "object", call = call)
  used <- warn_unused_arguments(type, given, call, extra,
    used = gtm_display_used(type)
  )
  grid <- object$model$grid
  display <- switch(type,
    means = gtm_means_display(object, options, call),
    responsibilities = gtm_responsibility_display(object, options, call),
    magnification = gtm_magnification_display(object, options$form),
    mass = gtm_values_display(
      object, gtm_mass(object, options$new_data, call), "mass",
      "posterior mass", options$form
    ),
    components = gtm_components_display(object, options, call),
    prototypes = glyph_display(object, "prototypes", options, given, call,
      cells = FALSE
    ),
    projection = projection_display(object, call),
    training = gtm_training_display(object),
    saliency = gtm_saliency_display(
      object, if ("form" %in% given) options$form, call
    )
  )
  if ("borders" %in% used && !is.null(options$borders)) {
    display <- with_borders(display, grid, options$borders, call)
  }
  display
}

#' Display of values attached to the units of a GTM
#'
#' @param grid the prior structure.
#' @param values the value of each unit.
#' @param name the name of the column of the values.
#' @param label the title of the legend.
#' @param log whether the scale is logarithmic.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
gtm_cells_display <- function(grid, values, name, label, log = FALSE) {
  cells <- grid_cells(grid)
  cells[[name]] <- values[cells$unit]
  draw <- function() {
    ggplot2::ggplot(cells, ggplot2::aes(.data$x, .data$y,
      group = .data$unit, fill = .data[[name]]
    )) +
      ggplot2::geom_polygon() +
      ggplot2::scale_fill_viridis_c(
        name = label, transform = if (log) "log10" else "identity"
      ) +
      map_layers()
  }
  list(data = cells, draw = draw)
}

#' Display of values attached to the units of a GTM, smoothed or in cells
#'
#' @param object a fitted GTM.
#' @param values the value of each unit.
#' @param name the name of the column of the values.
#' @param label the title of the legend.
#' @param form `"smooth"` or `"cells"`.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`):
#'   with `form = "cells"`, the cells of the units (see
#'   `gtm_cells_display()`); otherwise the values smoothed over half a unit
#'   spacing (see `latent_smooth()`) at the nodes of a regular grid, and
#'   `outline` (see `latent_outline()`).
#' @noRd
gtm_values_display <- function(object, values, name, label, form) {
  form <- match.arg(form, c("smooth", "cells"))
  grid <- object$model$grid
  if (form == "cells") {
    return(gtm_cells_display(grid, values, name, label))
  }
  surface <- latent_surface(object, function(points) {
    latent_smooth(object, matrix(values), points, 0.5)
  })
  data <- data.frame(x = surface$x, y = surface$y)
  data[[name]] <- surface$value1
  sphere <- is_sphere(grid)
  if (sphere) {
    data[[name]][!surface$inside] <- NA
  }
  draw <- function() {
    layer <- if (sphere) {
      ## the values outside the map continue it, for its bands; the edges
      ## in the colour of the band hide the seams between bands
      full <- data.frame(
        x = surface$x, y = surface$y, variable = factor(name),
        inside = surface$inside, value = surface$value1
      )
      ggplot2::geom_polygon(
        ggplot2::aes(
          group = .data$group, subgroup = .data$subgroup, fill = .data$fill,
          colour = ggplot2::after_scale(.data$fill)
        ),
        data = plane_bands(full, grid, "value"), linewidth = 0.2
      )
    } else {
      ggplot2::geom_raster(ggplot2::aes(fill = .data[[name]]), data = data)
    }
    ggplot2::ggplot(mapping = ggplot2::aes(.data$x, .data$y)) +
      layer +
      ggplot2::scale_fill_viridis_c(label, na.value = NA) +
      map_layers()
  }
  list(
    data = data, draw = draw,
    outline = latent_outline(grid)
  )
}

#' Display of the magnification factors of a GTM
#'
#' @param object a fitted GTM.
#' @param form `"smooth"` or `"cells"`.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`),
#'   and for the smooth form `outline` (see `latent_outline()`) and
#'   `surface` (see `magnification_surface()`), whose factors continue the
#'   map of a sphere beyond its outline.
#' @noRd
gtm_magnification_display <- function(object, form) {
  form <- match.arg(form, c("smooth", "cells"))
  grid <- object$model$grid
  if (form == "cells") {
    return(gtm_cells_display(grid, magnification(object), "magnification",
      "magnification",
      log = TRUE
    ))
  }
  surface <- magnification_surface(object)
  data <- surface[c("x", "y", "magnification")]
  if (is_sphere(grid)) {
    data$magnification[!surface$inside] <- NA
  }
  draw <- function() {
    ggplot2::ggplot() +
      magnification_bands(surface, grid) +
      ggplot2::scale_fill_viridis_d("magnification", labels = band_labels) +
      map_layers()
  }
  list(
    data = data, draw = draw,
    outline = latent_outline(grid), surface = surface
  )
}

#' Smooth surface of the magnification factors of a GTM
#'
#' @param object a fitted GTM.
#' @returns A data frame with one row per node of a regular grid covering
#'   the map (see `latent_surface()`), and columns `x`, `y` and
#'   `magnification`, plus `inside` on a sphere.
#' @noRd
magnification_surface <- function(object) {
  surface <- latent_surface(object, function(points) {
    matrix(magnification_at(object, points))
  })
  names(surface)[3] <- "magnification"
  surface
}

#' Values of the mapping of a GTM at points of its latent space
#'
#' @param object a fitted GTM.
#' @param points points of the latent space (see `latent_basis()`).
#' @returns A matrix (points x variables), the image of each point, in the
#'   space of the data (scaled if the specification scales them): for the
#'   factors of a generalised GTM, the probabilities of their levels.
#' @noRd
mapping_at <- function(object, points) {
  blocks <- observation_blocks(nrow(points), nrow(object$mapping))
  values <- lapply(blocks, function(block) {
    latent_basis(object$model, points[block, , drop = FALSE],
      derivatives = FALSE
    )$phi %*%
      object$mapping
  })
  ## the probabilities of the levels of a generalised GTM
  apply_links(do.call(rbind, values), object$multinomial)
}

#' Smooth surface of values defined over the latent space of a GTM
#'
#' @param object a fitted GTM.
#' @param values a function of a matrix of points of the latent space (see
#'   `latent_basis()`) returning a matrix of values, one row per point.
#' @returns A data frame with one row per node of a regular grid covering
#'   the map (see `surface_grid()`), columns `x` and `y`, then one
#'   column per column of the values, named `value1`, `value2`, ...,
#'   computed at the point of the latent space under the node, and on a
#'   sphere a last column `inside`, whether the node is on the map (the
#'   nodes outside it continue the map across its outline, see
#'   `sphere_unmap()`).
#' @noRd
latent_surface <- function(object, values) {
  grid <- object$model$grid
  nodes <- surface_grid(grid, magnification_nodes(grid))
  known <- values(nodes$latent)
  surface <- data.frame(x = nodes$positions[, 1], y = nodes$positions[, 2])
  for (j in seq_len(ncol(known))) {
    surface[[paste0("value", j)]] <- known[, j]
  }
  if (is_sphere(grid)) {
    surface$inside <- nodes$inside
  }
  surface
}

#' Nodes of the smooth surfaces of a GTM
#'
#' @param grid the prior structure.
#' @param per_unit the number of nodes per unit spacing.
#' @returns A list: `x` and `y`, the coordinates of the columns and of the
#'   rows of the nodes, a regular grid covering the map (its extent, see
#'   `latent_extent()`, or the outline of a sphere); `positions`, the
#'   nodes, row by row; `latent`, the points of the latent space under
#'   them (see `latent_basis()`): the units are laid out as the latent
#'   points, translated by [with_shift()] along the directions that wrap,
#'   where the basis functions are periodic, and a line or a ring is drawn
#'   over the height of a unit, with the values along it; and on a sphere
#'   `inside`, whether each node is on the map.
#' @noRd
surface_grid <- function(grid, per_unit) {
  nodes <- surface_nodes(grid, per_unit)
  sphere <- is_sphere(grid)
  extent <- if (sphere) {
    outline <- sphere_outline(grid)
    apply(outline, 2, range)
  } else {
    latent_extent(grid)
  }
  x <- seq(extent[1, 1], extent[2, 1], length.out = nodes[1])
  y <- seq(extent[1, 2], extent[2, 2], length.out = nodes[2])
  positions <- cbind(rep(x, times = length(y)), rep(y, each = length(x)))
  if (sphere) {
    return(list(
      x = x, y = y, positions = positions,
      latent = sphere_unmap(grid, positions),
      inside = inside_polygon(positions, outline)
    ))
  }
  list(
    x = x, y = y, positions = positions,
    latent = latent_at(grid, positions)
  )
}

#' Points of the latent space under positions of a flat map
#'
#' @param grid a flat prior structure.
#' @param positions positions in the coordinates of the displays, a
#'   two-column matrix.
#' @returns The points of the latent space (see `latent_basis()`), a
#'   two-column matrix: the units are laid out as the latent points,
#'   translated by [with_shift()], and the points of a line or a ring are on
#'   it.
#' @noRd
latent_at <- function(grid, positions) {
  lattice <- lattice_positions(grid$xdim, grid$ydim, grid$topology)
  offset <- grid$pts[1, ] - lattice[1, ]
  cbind(
    positions[, 1] - offset[1],
    if (grid$ydim == 1L) lattice[1, 2] else positions[, 2] - offset[2]
  )
}

#' Density of the nodes of the smooth magnification factors
#'
#' @param grid the prior structure.
#' @returns The number of nodes per unit spacing: ten, as for the smooth
#'   u-matrix, up to 1000 units, then fewer (at least two), so that the
#'   map has about \eqn{10^5}{1e5} nodes, the factors being computed at
#'   each of them.
#' @noRd
magnification_nodes <- function(grid) {
  max(2, min(10, floor(sqrt(1e5 / grid$size))))
}

#' Filled contours of the magnification factors of a GTM
#'
#' @param surface the smooth surface (see `magnification_surface()`).
#' @param grid the prior structure.
#' @returns A layer of ggplot2, the bands of the factors (see
#'   `magnification_breaks()`), filled by their level (see
#'   `band_labels()` for the labels of the levels).
#' @noRd
magnification_bands <- function(surface, grid) {
  on_map <- surface$inside %||% TRUE
  breaks <- magnification_breaks(surface$magnification[on_map])
  if (is_sphere(grid)) {
    return(ggplot2::geom_polygon(
      ggplot2::aes(.data$x, .data$y,
        group = .data$group, subgroup = .data$subgroup, fill = .data$level
      ),
      data = sphere_contours(surface, grid, "magnification", breaks)
    ))
  }
  ggplot2::geom_contour_filled(
    ggplot2::aes(.data$x, .data$y, z = .data$magnification),
    data = surface, breaks = breaks
  )
}

#' Breaks of the bands of the magnification factors
#'
#' @param values the magnification factors.
#' @returns Breaks covering the range of the values that grow
#'   geometrically, from the coarsest of the sequences 1, 10, ..., 1, 3,
#'   10, ..., 1, 2, 5, 10, ... and 1, 1.5, 2, 3, 5, 7, 10, ... (and finer)
#'   that gives at least five bands, or the [pretty()] breaks when the
#'   range is too narrow or reaches 0.
#' @noRd
magnification_breaks <- function(values) {
  limits <- range(values, na.rm = TRUE)
  if (limits[1] <= 0) {
    return(pretty(limits, 8))
  }
  powers <- floor(log10(limits[1])):ceiling(log10(limits[2]))
  sequences <- list(
    1, c(1, 3), c(1, 2, 5), c(1, 1.5, 2, 3, 5, 7),
    c(1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 9)
  )
  for (steps in sequences) {
    candidates <- sort(signif(as.vector(outer(steps, 10^powers)), 6))
    lower <- max(candidates[candidates <= limits[1]])
    upper <- min(candidates[candidates >= limits[2]])
    breaks <- candidates[candidates >= lower & candidates <= upper]
    if (length(breaks) >= 6L) {
      return(breaks)
    }
  }
  pretty(limits, 8)
}

#' Labels of the bands of filled contours
#'
#' @param levels the levels of the bands, as computed by
#'   [ggplot2::stat_contour_filled()], such as `"(3e-04, 0.001]"`.
#' @returns The levels with their bounds written without exponent and
#'   without trailing zeros, such as `"(0.0003, 0.001]"`.
#' @noRd
band_labels <- function(levels) {
  bounds <- regmatches(levels, gregexpr("-?[0-9.]+(e[-+]?[0-9]+)?", levels))
  vapply(bounds, function(bound) {
    bound <- format(as.numeric(bound),
      scientific = FALSE, drop0trailing = TRUE, trim = TRUE, digits = 3
    )
    paste0("(", bound[1], ", ", bound[2], "]")
  }, character(1))
}

#' Component planes of a GTM
#'
#' @param object a fitted GTM.
#' @param options the options of the display (`variables`,
#'   `common_scale`, `order` and `form`).
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`):
#'   the planes of the self-organising maps with `form = "cells"`, the
#'   values of the mapping at the nodes of a regular grid otherwise, with
#'   the share of the variance of each variable explained by the map in
#'   the titles of the planes and the column `r_squared` when the map keeps
#'   its data.
#' @noRd
gtm_components_display <- function(object, options, call) {
  check_plane_arguments(
    options$variables, options$planes, options$data, call
  )
  if (!is.null(options$planes)) {
    return(gtm_planes_display(object, options, call))
  }
  if (!is.null(options$new_data)) {
    cli::cli_warn(
      c("{.arg new_data} is not used by the component planes of the mapping",
        "i" = "The terms of {.arg planes} evaluated on observations describe
               new observations."
      ),
      class = "yasomi_warning_unused_argument", call = call
    )
  }
  if (!inherits(object, "som_numeric")) {
    abort_not_numerical(object, arg = "object", call = call)
  }
  if (has_factors(object)) {
    ## the planes of the variables, each factor as a whole
    names <- names(variable_columns(object))
    selected <- select_variables(options$variables, names, call)
    options$new_data <- NULL
    return(gtm_planes_display(
      object, options, call, rlang::syms(names[selected])
    ))
  }
  form <- match.arg(options$form, c("smooth", "cells"))
  display <- if (form == "cells") {
    components_display(
      object, options$variables, options$common_scale, options$order, call
    )
  } else {
    smooth_components_display(object, options, call)
  }
  fade <- options$fade
  check_flag(fade, arg = "fade", call = call)
  ## the share of the variance of each variable explained by the map, in
  ## the titles of the planes, and the fade, need the data
  names <- levels(display$data$variable)
  r_squared <- gtm_r_squared(
    object, match(names, original_variable_names(object)), call
  )
  if (is.null(r_squared)) {
    return(display)
  }
  display$data$r_squared <- unname(
    r_squared[match(display$data$variable, names)]
  )
  labels <- stats::setNames(
    sprintf("%s (R\u00b2 %.2f)", names, r_squared),
    names
  )
  draw <- display$draw
  display$draw <- function() {
    draw() + ggplot2::facet_wrap(ggplot2::vars(.data$variable),
      labeller = ggplot2::as_labeller(labels)
    )
  }
  if (fade) {
    display <- with_fade(display, object, form)
  }
  display
}

#' Fade the component planes of a GTM where the observations are scarce
#'
#' @param display the display of the planes, with the R squared in their
#'   titles.
#' @param object a fitted GTM, with its data.
#' @param form `"smooth"` or `"cells"`.
#' @returns The display, whose data have a column `density` (see
#'   `mass_density()`) and whose planes are covered with white, more opaque
#'   where the density is lower (see `fade_alpha()`).
#' @noRd
with_fade <- function(display, object, form) {
  grid <- object$model$grid
  if (form == "cells") {
    density <- mass_density(object, latent_points(grid))
    display$data$density <- density[display$data$unit]
    cover <- grid_cells(object)
    cover$alpha <- fade_alpha(density[cover$unit])
    layer <- ggplot2::geom_polygon(
      ggplot2::aes(.data$x, .data$y, group = .data$unit, alpha = .data$alpha),
      data = cover, fill = "white", inherit.aes = FALSE
    )
  } else {
    surface <- latent_surface(object, function(points) {
      matrix(mass_density(object, points))
    })
    density <- surface$value1
    if (is_sphere(grid)) {
      layer <- ggplot2::geom_polygon(
        ggplot2::aes(.data$x, .data$y,
          group = .data$group, subgroup = .data$subgroup,
          alpha = .data$alpha
        ),
        data = fade_bands(surface, grid), fill = "white",
        inherit.aes = FALSE
      )
      density[!surface$inside] <- NA
    } else {
      cover <- data.frame(
        x = surface$x, y = surface$y, alpha = fade_alpha(density)
      )
      layer <- ggplot2::geom_raster(
        ggplot2::aes(.data$x, .data$y, alpha = .data$alpha),
        data = cover, fill = "white", inherit.aes = FALSE
      )
    }
    ## the nodes of each plane in turn
    display$data$density <- rep(density, length.out = nrow(display$data))
  }
  draw <- display$draw
  display$draw <- function() {
    draw() + layer + ggplot2::scale_alpha_identity()
  }
  display
}

#' Opacity of the cover of the faded component planes
#'
#' @param density the density of the posterior mass, relative to its mean
#'   (see `mass_density()`).
#' @returns The opacity of the white cover: 0 from half the mean density,
#'   growing linearly to 0.85 at a density of 0.
#' @noRd
fade_alpha <- function(density) {
  0.85 * pmax(0, 1 - density / 0.5)
}

#' Bands of the cover of the faded component planes on a sphere
#'
#' @param surface the density at the nodes, in a column `value1`, with the
#'   column `inside` (see `latent_surface()`).
#' @param grid the spherical prior structure, with its projection.
#' @returns The bands of the density below half its mean, clipped to the
#'   outline of the map (see `sphere_contours()`), with a column `alpha`,
#'   the opacity of the cover at the middle of the band; no row when the
#'   density is nowhere below half its mean on the map.
#' @noRd
fade_bands <- function(surface, grid) {
  breaks <- seq(0, 0.5, by = 0.05)
  breaks[1] <- -1
  scarce <- any(surface$value1[surface$inside] < 0.5)
  bands <- if (scarce) sphere_contours(surface, grid, "value1", breaks)
  if (is.null(bands)) {
    ## nothing to fade: an empty cover, which the layer draws as nothing
    return(data.frame(
      x = numeric(0), y = numeric(0), group = character(0),
      subgroup = integer(0), alpha = numeric(0)
    ))
  }
  middles <- (pmax(breaks[-1] - 0.05, 0) + breaks[-1]) / 2
  bands$alpha <- fade_alpha(middles[as.integer(bands$level)])
  bands
}

#' Density of the posterior mass of the observations of a GTM
#'
#' @param object a fitted GTM, with its data.
#' @param points points of the latent space (see `latent_basis()`).
#' @param mass `NULL` for the posterior masses of the units for the
#'   training observations (see `gtm_mass()`), or other masses, such as
#'   those of new observations.
#' @returns The posterior masses of the units (see `gtm_mass()`) smoothed
#'   over the map by a Gaussian of a standard deviation of one unit spacing
#'   (see `latent_smooth()`), at each point, relative to the mean mass of a
#'   unit. The smoothing only removes the graininess of the latent points:
#'   as they get finer, the density tends to that of the posterior
#'   distributions of the observations over the latent space.
#' @noRd
mass_density <- function(object, points, mass = NULL) {
  mass <- mass %||% gtm_mass(object, NULL, NULL)
  as.vector(latent_smooth(object, matrix(mass), points, 1)) / mean(mass)
}

#' Values of the units of a GTM smoothed over its latent space
#'
#' @param object a fitted GTM.
#' @param values a matrix of values, one row per unit.
#' @param points points of the latent space (see `latent_basis()`).
#' @param sd the standard deviation of the Gaussian, in unit spacings.
#' @returns A matrix with one row per point and one column per column of
#'   `values`: the values smoothed by a Gaussian (see `kernel_smooth()`) of
#'   the distances of the basis functions of the GTM: chords along the axes
#'   that wrap, chords of the sphere.
#' @noRd
latent_smooth <- function(object, values, points, sd) {
  grid <- object$model$grid
  if (is_sphere(grid)) {
    ## on the sphere of the distances, whose chords are those of the basis
    scale <- grid$diam / pi
    points <- points * scale
    centres <- grid$sphere * scale
    periods <- rep(Inf, 3)
  } else {
    centres <- lattice_positions(grid$xdim, grid$ydim, grid$topology)
    periods <- grid_periods(grid)
  }
  kernel_smooth(points, centres, values, sd, periods)
}

#' Latent points of a GTM
#'
#' @param grid the prior structure.
#' @returns The latent points, as `points` of `latent_basis()`.
#' @noRd
latent_points <- function(grid) {
  if (is_sphere(grid)) {
    return(grid$sphere)
  }
  lattice_positions(grid$xdim, grid$ydim, grid$topology)
}

#' Shares of the variance of the variables explained by a GTM
#'
#' The variables of a GTM of principal coordinates are its original
#' variables, whose values are the projections of the observations on the
#' principal axes (see `original_values()`).
#'
#' @param object a fitted GTM.
#' @param columns the indices of the variables, in the order of the
#'   result, or `NULL` for all of them.
#' @param call the environment of the call, for the error messages.
#' @param pooled whether the variables are measured together, as the
#'   indicators of a factor: the ratio of the sums of their residuals and
#'   of their totals, in the units of the map.
#' @returns `NULL` when the map keeps no data, otherwise the coefficient of
#'   determination of each variable, \eqn{1 - \sum_n w_n (t_{nj} -
#'   \hat{t}_{nj})^2 / \sum_n w_n (t_{nj} - \bar{t}_j)^2}{1 - sum w (t -
#'   hat t)^2 / sum w (t - mean t)^2}, over the observed values, the
#'   reconstruction \eqn{\hat{t}_n}{hat t_n} of an observation being the
#'   mean of the prototypes weighted by their responsibilities for it
#'   (missing for a constant variable).
#' @noRd
gtm_r_squared <- function(object, columns = NULL,
                          call = rlang::caller_env(), pooled = FALSE) {
  if (is.null(object$data)) {
    return(NULL)
  }
  columns <- columns %||% seq_along(original_variable_names(object))
  responsibilities <- gtm_responsibilities(object, NULL, call = call)$
    responsibilities
  data <- original_values(object, object$data, columns)
  rebuilt <- original_values(
    object, responsibilities %*% object$prototypes, columns
  )
  weights <- (object$weights %||% rep(1, nrow(data))) * !is.na(data)
  means <- colSums(weights * replace(data, is.na(data), 0)) / colSums(weights)
  residual <- colSums(weights * (data - rebuilt)^2, na.rm = TRUE)
  total <- colSums(weights * sweep(data, 2, means)^2, na.rm = TRUE)
  if (pooled) {
    r_squared <- 1 - sum(residual) / sum(total)
    ## a factor of a single level has no variance to explain
    if (sum(total) == 0) {
      r_squared <- NA_real_
    }
    return(r_squared)
  }
  r_squared <- 1 - residual / total
  ## a constant variable has no variance to explain
  r_squared[total == 0] <- NA
  stats::setNames(r_squared, original_variable_names(object)[columns])
}

#' Smooth component planes of a GTM
#'
#' @param object a fitted GTM.
#' @param options the options of the display (`variables`,
#'   `common_scale` and `order`).
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`):
#'   the values of the mapping at the nodes of a regular grid, and
#'   `outline` (see `latent_outline()`).
#' @noRd
smooth_components_display <- function(object, options, call) {
  common_scale <- options$common_scale
  check_flag(common_scale, arg = "common_scale", call = call)
  order <- options$order
  order <- rlang::arg_match(order, c("data", "correlation"),
    error_call = call
  )
  grid <- object$model$grid
  ## the original variables of a GTM of principal coordinates
  names <- original_variable_names(object)
  selected <- select_variables(options$variables, names, call)
  if (order == "correlation") {
    selected <- selected[
      correlation_order(original_prototypes(object, selected))
    ]
  }
  surface <- latent_surface(object, function(points) {
    original_values(object, mapping_at(object, points), selected)
  })
  ## the values outside the map of a sphere continue it, for its bands
  full <- smooth_planes_frame(surface, names[selected])
  draw <- function() {
    smooth_planes_plot(full, grid, common_scale)
  }
  list(
    data = smooth_planes_data(full), draw = draw,
    outline = latent_outline(grid)
  )
}

#' Fine bands of the component planes of a GTM on a sphere
#'
#' @param full the values of the planes at the nodes, those outside the
#'   map included, with columns `x`, `y`, `variable`, `inside` and
#'   `column`.
#' @param grid the spherical prior structure, with its projection.
#' @param column the name of the column of the values.
#' @param levels the number of bands of each plane.
#' @returns A data frame with one row per vertex of the bands of each
#'   plane clipped to the outline of the map (see `sphere_contours()`),
#'   with columns `variable`, `group` and `subgroup` (unique over the
#'   planes), `x`, `y` and `fill`, the value at the middle of the band.
#' @noRd
plane_bands <- function(full, grid, column, levels = 32L) {
  pieces <- lapply(split(full, full$variable), function(piece) {
    values <- piece[[column]]
    limits <- range(values[piece$inside])
    if (limits[2] == limits[1]) {
      limits <- limits + c(-0.5, 0.5)
    }
    breaks <- seq(limits[1], limits[2], length.out = levels + 1L)
    middles <- (breaks[-1] + breaks[-length(breaks)]) / 2
    ## the first and last bands take the values beyond the map
    breaks[1] <- min(breaks[1], values)
    breaks[length(breaks)] <- max(breaks[length(breaks)], values)
    bands <- sphere_contours(piece, grid, column, breaks)
    data.frame(
      variable = piece$variable[1],
      group = paste(as.integer(piece$variable[1]), bands$group),
      subgroup = bands$subgroup, x = bands$x, y = bands$y,
      fill = middles[as.integer(bands$level)]
    )
  })
  bands <- do.call(rbind, pieces)
  bands$variable <- factor(bands$variable, levels = levels(full$variable))
  rownames(bands) <- NULL
  bands
}

#' Posterior mass of the units of a GTM
#'
#' @param object a fitted GTM.
#' @param new_data `NULL` for the training observations, or new
#'   observations.
#' @param call the environment of the call, for the error messages.
#' @returns The sum of the responsibilities of each unit for the
#'   observations, weighted by the weights of the training observations.
#' @noRd
gtm_mass <- function(object, new_data, call) {
  responsibilities <- gtm_responsibilities(object, new_data, call = call)$
    responsibilities
  weights <- if (is.null(new_data)) object$weights
  if (is.null(weights)) {
    colSums(responsibilities)
  } else {
    as.vector(crossprod(responsibilities, weights))
  }
}

#' Display of the posterior means of the observations of a GTM
#'
#' @param object a fitted GTM.
#' @param options the options of the display (`new_data`, `colour`,
#'   `labels`, `background`, `form` and `colour_label`).
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`),
#'   `outline` (see `latent_outline()`) when the cells are not drawn, and
#'   the background: `surface`, the smooth magnification factors (see
#'   `magnification_surface()`), or `cells`, the cells of the units with
#'   their factors.
#' @noRd
gtm_means_display <- function(object, options, call) {
  background <- match.arg(options$background, c("magnification", "none"))
  form <- match.arg(options$form, c("smooth", "cells"))
  grid <- object$model$grid
  responsibilities <- gtm_responsibilities(
    object, options$new_data,
    call = call
  )$responsibilities
  n <- nrow(responsibilities)
  points <- data.frame(observation = seq_len(n))
  points[c("x", "y")] <- latent_means(grid, responsibilities)
  points$unit <- max.col(responsibilities, ties.method = "first")
  colour <- options$colour
  if (!is.null(colour)) {
    colour <- check_observation_values(colour, n, "colour", call)
    points$colour <- colour
  }
  labels <- point_labels(
    options$labels, rownames(responsibilities),
    n, call
  )
  if (!is.null(labels)) {
    points$label <- labels
  }
  smooth <- background == "magnification" && form == "smooth"
  if (smooth) {
    surface <- magnification_surface(object)
  } else if (background == "magnification") {
    cells <- grid_cells(grid)
    cells$magnification <- magnification(object)[cells$unit]
  } else {
    frame <- as.data.frame(latent_outline(grid))
  }
  draw <- function() {
    plot <- ggplot2::ggplot(mapping = ggplot2::aes(.data$x, .data$y))
    plot <- if (smooth) {
      plot + magnification_bands(surface, grid) +
        ggplot2::scale_fill_grey("magnification",
          start = 0.95, end = 0.55, labels = band_labels,
          guide = ggplot2::guide_legend(order = 2)
        )
    } else if (background == "magnification") {
      plot +
        ggplot2::geom_polygon(
          ggplot2::aes(group = .data$unit, fill = .data$magnification),
          data = cells
        ) +
        ggplot2::scale_fill_gradient("magnification",
          low = field_greys()[1], high = field_greys()[2],
          transform = "log10", guide = ggplot2::guide_colourbar(order = 2)
        )
    } else {
      plot + ggplot2::geom_polygon(
        data = frame, fill = NA, colour = "grey70"
      )
    }
    plot <- if (is.null(colour)) {
      plot + ggplot2::geom_point(data = points)
    } else {
      plot +
        ggplot2::geom_point(ggplot2::aes(colour = .data$colour),
          data = points
        ) +
        if (is.numeric(colour)) ggplot2::scale_colour_viridis_c()
    }
    if (!is.null(colour)) {
      ## legends in a fixed order, or ggplot2 may order them differently
      ## between sessions
      guide <- if (is.numeric(colour)) {
        ggplot2::guide_colourbar(order = 1)
      } else {
        ggplot2::guide_legend(order = 1)
      }
      plot <- plot + ggplot2::labs(colour = options$colour_label) +
        ggplot2::guides(colour = guide)
    }
    if (!is.null(labels)) {
      plot <- plot + ggplot2::geom_text(ggplot2::aes(label = .data$label),
        data = points[!is.na(labels) & nzchar(labels), ], size = 2.5,
        vjust = -0.7
      )
    }
    plot + map_layers()
  }
  ## the borders are clipped to the outline of a map drawn without its
  ## cells
  cells_drawn <- background == "magnification" && form == "cells"
  list(
    data = points, draw = draw,
    outline = if (!cells_drawn) latent_outline(grid),
    surface = if (smooth) surface,
    cells = if (cells_drawn) cells
  )
}

#' Outline of the latent space of a GTM
#'
#' @param grid the prior structure.
#' @returns A two-column matrix (`x`, `y`), the vertices of the outline of
#'   the map in the coordinates of the displays, anticlockwise (see
#'   `clip_segments()`): the rectangle covered by the smooth displays (see
#'   `latent_extent()`), or the outline of the map of a sphere.
#' @noRd
latent_outline <- function(grid) {
  if (is_sphere(grid)) {
    outline <- sphere_outline(grid)
    colnames(outline) <- c("x", "y")
    return(outline)
  }
  extent <- latent_extent(grid)
  cbind(x = extent[c(1, 2, 2, 1), 1], y = extent[c(1, 1, 2, 2), 2])
}

#' Extent of the latent space of a flat GTM
#'
#' @param grid a flat prior structure.
#' @returns A two-column matrix, the ranges of the horizontal and vertical
#'   coordinates of the smooth displays: those of the units, widened along
#'   a direction that wraps to a whole period, centred on them (the strip
#'   between the last and the first units belongs to the map), and to a
#'   height of one unit spacing around a single row.
#' @noRd
latent_extent <- function(grid) {
  extent <- apply(grid$pts, 2, range)
  periods <- grid_periods(grid)
  for (axis in 1:2) {
    if (is.finite(periods[axis])) {
      extent[, axis] <- mean(extent[, axis]) + periods[axis] * c(-0.5, 0.5)
    }
  }
  if (grid$ydim == 1L) {
    extent[, 2] <- grid$pts[1, 2] + c(-0.5, 0.5)
  }
  extent
}

#' Display of the responsibilities of the units of a GTM for an observation
#'
#' @param object a fitted GTM.
#' @param options the options of the display (`new_data`, `observation`
#'   and `form`).
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`),
#'   see `gtm_values_display()`.
#' @noRd
gtm_responsibility_display <- function(object, options, call) {
  grid <- object$model$grid
  responsibilities <- gtm_responsibilities(
    object, options$new_data,
    call = call
  )$responsibilities
  index <- observation_index(
    options$observation, rownames(responsibilities),
    nrow(responsibilities), call
  )
  row <- responsibilities[index, , drop = FALSE]
  mean <- latent_means(grid, row)
  display <- gtm_values_display(
    object, as.vector(row), "responsibility", "responsibility",
    options$form
  )
  draw <- display$draw
  display$draw <- function() {
    draw() + ggplot2::geom_point(ggplot2::aes(.data$x, .data$y),
      data = mean, inherit.aes = FALSE, shape = 21, size = 3,
      fill = "white", colour = "black"
    )
  }
  display
}

#' Display of the log-likelihood of a GTM along its training
#'
#' @param object a fitted GTM.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
gtm_training_display <- function(object) {
  data <- data.frame(
    iteration = object$trace$iteration,
    log_likelihood = object$trace$log_likelihood
  )
  draw <- function() {
    ggplot2::ggplot(data, ggplot2::aes(.data$iteration, .data$log_likelihood)) +
      ggplot2::geom_line() +
      ggplot2::geom_point(size = 1) +
      ggplot2::labs(x = "iteration", y = "log-likelihood")
  }
  list(data = data, draw = draw)
}

#' Display of the saliencies of the variables of a GTM
#'
#' @param object a fitted GTM.
#' @param form `"bars"`, `"history"` or `"explained"`, or `NULL` for the
#'   default: the saliencies when they are estimated, the shares of the
#'   variances explained when they are given.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
gtm_saliency_display <- function(object, form, call) {
  if (!is_saliency(object)) {
    cli::cli_abort(
      c("The GTM has no saliencies",
        "i" = "Fit it with {.code saliency = TRUE} in {.fn gtm_model}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  forms <- c("bars", "history", "explained")
  if (is.null(form) && !is.null(object$model$saliency$saliency)) {
    form <- "explained"
  }
  form <- match.arg(form %||% "bars", forms)
  history <- object$saliency_history
  variables <- colnames(history)
  if (form != "history") {
    data <- data.frame(
      variable = factor(variables, levels = variables),
      saliency = unname(object[["saliency"]]),
      explained = unname(saliency_explained(object))
    )
  } else {
    data <- data.frame(
      iteration = rep(object$trace$iteration, times = length(variables)),
      variable = factor(
        rep(variables, each = nrow(history)),
        levels = variables
      ),
      saliency = as.vector(history)
    )
  }
  draw <- function() {
    plot <- if (form == "bars") {
      ggplot2::ggplot(data, ggplot2::aes(
        .data$saliency, stats::reorder(.data$variable, .data$saliency)
      )) +
        ggplot2::geom_col() +
        ggplot2::labs(x = "saliency", y = NULL) +
        ggplot2::coord_cartesian(xlim = c(0, 1))
    } else if (form == "explained") {
      ## the variables left out keep their line, at the bottom
      ranks <- ifelse(is.na(data$explained), -Inf, data$explained)
      ggplot2::ggplot(data, ggplot2::aes(
        .data$explained, stats::reorder(.data$variable, ranks)
      )) +
        ggplot2::geom_col(na.rm = TRUE) +
        ggplot2::labs(x = "share of the variance explained", y = NULL) +
        ggplot2::coord_cartesian(xlim = c(0, 1))
    } else {
      ggplot2::ggplot(data, ggplot2::aes(
        .data$iteration, .data$saliency,
        colour = .data$variable
      )) +
        ggplot2::geom_line() +
        ggplot2::labs(x = "iteration", y = "saliency", colour = NULL) +
        ggplot2::coord_cartesian(ylim = c(0, 1))
    }
    plot
  }
  list(data = data, draw = draw)
}

#' Check values attached to the observations of a display
#'
#' @param values the values, one per observation.
#' @param n the number of observations.
#' @param arg the name of the argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns `values`, a character or logical vector being turned into a
#'   factor.
#' @noRd
check_observation_values <- function(values, n, arg, call) {
  if (!is.atomic(values) || is.matrix(values)) {
    cli::cli_abort(
      c("{.arg {arg}} must be a vector or a factor",
        "x" = "{.arg {arg}} is {.obj_type_friendly {values}}."
      ),
      call = call
    )
  }
  if (length(values) != n) {
    cli::cli_abort(
      c("{.arg {arg}} must have one value per observation",
        "x" = "{.arg {arg}} has length {.val {length(values)}}, expected
               {.val {n}}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  if (is.character(values) || is.logical(values)) {
    values <- factor(values)
  }
  values
}

#' Labels of the observations of a display
#'
#' @param labels `FALSE`, `TRUE` or the labels.
#' @param names the names of the observations, or `NULL`.
#' @param n the number of observations.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` for no labels, or the labels as a character vector.
#' @noRd
point_labels <- function(labels, names, n, call) {
  if (isFALSE(labels)) {
    return(NULL)
  }
  if (isTRUE(labels)) {
    if (is.null(names)) {
      cli::cli_abort(
        c("The observations have no names to write",
          "i" = "Give the labels in {.arg labels}, or name the rows of the
            data."
        ),
        class = "yasomi_error_missing_data", call = call
      )
    }
    return(names)
  }
  labels <- check_observation_values(labels, n, "labels", call)
  as.character(labels)
}

#' Index of an observation
#'
#' @param observation the index or the name of the observation.
#' @param names the names of the observations, or `NULL`.
#' @param n the number of observations.
#' @param call the environment of the call, for the error messages.
#' @returns The index of the observation.
#' @noRd
observation_index <- function(observation, names, n, call) {
  if (is.null(observation)) {
    cli::cli_abort(
      c("The {.val responsibilities} display needs an observation",
        "i" = "Give its index or its name in {.arg observation}."
      ),
      call = call
    )
  }
  if (rlang::is_string(observation)) {
    index <- match(observation, names)
    if (is.na(index)) {
      cli::cli_abort(
        c("{.arg observation} must name an observation",
          "x" = "No observation is named {.val {observation}}."
        ),
        call = call
      )
    }
    return(index)
  }
  check_count(observation, arg = "observation", call = call)
  if (observation > n) {
    cli::cli_abort(
      c("{.arg observation} must be the index of an observation",
        "x" = "{.arg observation} is {.val {observation}}, but there
          {cli::qty(n)}{?is/are} {.val {n}} observation{?s}."
      ),
      class = "yasomi_error_dimension", call = call
    )
  }
  observation
}
