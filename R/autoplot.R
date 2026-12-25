## ggplot2 displays: the fortify() and autoplot() methods draw the data layer
## of R/graphics-data.R. ggplot2 is in Suggests: the methods are registered
## by R when ggplot2 is loaded (@exportS3Method), and only called then.
##
## Each display is built by a function returning a list with `data`, the
## data frame given by fortify(), and `draw`, a function building the ggplot
## object returned by autoplot().

#' Plot the prior structure of a self-organising map
#'
#' `autoplot()` draws the cells of a prior structure (see [grid_cells()]):
#' squares for rectangular grids and regular hexagons for hexagonal grids.
#' `fill` colours them according to a quantity attached to the units, such as
#' a clustering of the prototypes, the majority class of the observations of
#' the units, or any numerical summary. `fortify()` gives the data drawn by
#' `autoplot()`.
#'
#' The cells are drawn with equal scales on both axes and without axes. A
#' numerical `fill` uses the viridis scale
#' ([ggplot2::scale_fill_viridis_c()]), other values the default discrete
#' scale of ggplot2: adding a scale to the plot replaces them.
#'
#' @param object,model a prior structure, an object of class `"som_grid"` (see
#'   [som_grid()]).
#' @param data not used (an argument of the generic).
#' @param fill `NULL` (default) or the values used to colour the cells, one
#'   per unit: a numerical vector, a factor, or a character or logical
#'   vector (turned into a factor).
#' @param labels whether to write the indices of the units in their cells.
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object; `fortify()` returns the data
#'   frame of [grid_cells()], with a `fill` column holding the values of
#'   `fill` when it is given.
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' grid <- som_grid(8, 6, topology = "hexagonal")
#' autoplot(grid)
#' autoplot(grid, labels = TRUE)
#'
#' # the units coloured by a clustering of the prototypes
#' map <- fit(som_model(grid), scale(iris[1:4]))
#' clusters <- cutree(hclust(prototype_distances(map), method = "ward.D2"), 3)
#' autoplot(grid, fill = factor(clusters))
#' @exportS3Method ggplot2::autoplot
autoplot.som_grid <- function(object, fill = NULL, labels = FALSE, ...) {
  rlang::check_dots_empty()
  ## the label must be taken before the argument is evaluated
  fill_label <- argument_label(rlang::enquo(fill))
  check_flag(labels)
  display <- grid_display(object, fill, labels, fill_label)
  display$draw()
}

#' @rdname autoplot.som_grid
#' @exportS3Method ggplot2::fortify
fortify.som_grid <- function(model, data, fill = NULL, ...) {
  rlang::check_dots_empty()
  grid_display(model, fill, FALSE, "fill")$data
}

#' Display of a prior structure
#'
#' @param grid a prior structure.
#' @param fill `NULL` or values, one per unit.
#' @param labels whether to write the unit indices.
#' @param fill_label the title of the fill legend.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of the file).
#' @noRd
grid_display <- function(grid, fill, labels, fill_label,
                         call = rlang::caller_env()) {
  check_som_grid(grid, arg = "object", call = call)
  cells <- grid_cells(grid)
  if (!is.null(fill)) {
    fill <- check_unit_values(fill, grid$size, call = call)
    cells$fill <- fill[cells$unit]
  }
  draw <- function() {
    plot <- ggplot2::ggplot(cells, ggplot2::aes(.data$x, .data$y,
      group = .data$unit
    ))
    if (is.null(fill)) {
      plot <- plot + ggplot2::geom_polygon(fill = NA, colour = "grey50")
    } else {
      plot <- plot +
        ggplot2::geom_polygon(ggplot2::aes(fill = .data$fill),
          colour = "grey50"
        ) +
        fill_scale(fill) +
        ggplot2::labs(fill = fill_label)
    }
    if (labels) {
      centres <- data.frame(
        x = grid$pts[, 1], y = grid$pts[, 2], unit = seq_len(grid$size)
      )
      plot <- plot + ggplot2::geom_text(
        ggplot2::aes(.data$x, .data$y, label = .data$unit),
        data = centres, inherit.aes = FALSE, size = 3
      )
    }
    plot + map_layers()
  }
  list(data = cells, draw = draw)
}

#' Plot a fitted self-organising map
#'
#' `autoplot()` draws one of the classical displays of a fitted
#' self-organising map (Vesanto, 2002), on the prior structure: the cells of
#' the units (see [grid_cells()]) or glyphs inside them. `fortify()` gives the
#' data drawn by `autoplot()`, for custom plots.
#'
#' The display is chosen by `type`:
#'
#' - `"hits"` (default): the hit map. Each unit is drawn as a cell whose area
#'   is proportional to its number of observations, inside the outline of the
#'   grid; empty units have no cell. `fill` colours the cells, e.g. by a
#'   clustering of the prototypes. Available for every map.
#' - `"u_matrix"`: the u-matrix, the mean distance between the prototype of
#'   each unit and those of its neighbours (see [u_matrix()]), in the form
#'   chosen by `form` (see [autoplot.som_prototype_dist()]). Available for
#'   every map.
#' - `"smoothed_hits"`: the smoothed data histogram (see
#'   [smoothed_hits()]), each cell coloured by the votes of the
#'   observations for their `smoothing` closest prototypes: the clusters of
#'   the data are islands of high values.
#' - `"p_matrix"`: the P-matrix (see [p_matrix()]), each cell coloured by
#'   the density of the data at its prototype, the number of observations
#'   at distance at most `radius`.
#' - `"u_star_matrix"`: the U*-matrix (see [u_star_matrix()]), the
#'   u-matrix of the units corrected by the density of the data, which
#'   reduces the distances inside the clusters.
#'
#'   These three displays need the training data, kept in the map
#'   (`keep_data = TRUE` in [fit()]) except for dissimilarities (and for
#'   the P- and U*-matrices of dissimilarities, the radius); the P- and
#'   U*-matrices are not available for contingency and disjunctive
#'   tables.
#' - `"gradient"`: the gradient field of the map (Pölzlbauer et al., 2006,
#'   see [gradient_field()]) over the mean u-matrix in shades of grey
#'   (light for small distances). Its kernel has the width `sigma`. With
#'   `form = "arrows"` (default), one arrow per unit points towards the
#'   centre of its cluster, the longest arrow being 0.8 units long; with
#'   `form = "borderlines"`, the arrows draw the borders between the
#'   clusters: they are turned by a right angle and centred on their units,
#'   wider when longer; `form = "both"` draws both. With a list of groups of
#'   variables in `variables`, the fields of the groups are drawn in
#'   different colours, on the same scale; `form = "difference"` then
#'   colours each unit by the length of the difference between the vectors
#'   of two groups (not weighted by their shares of the variables), small
#'   where the groups induce the same structure. On a sphere, the vectors
#'   are drawn by their chords on the map (see [gradient_field()]), the
#'   borderlines clipped to the outline of the map, and the units whose
#'   cells are the bands of the poles have a white dot instead of an arrow
#'   (their vectors leave the poles along meridians, which the bands
#'   stretch into lines). `variables` needs a map fitted to vector data.
#' - `"components"`: the component planes, one facet per variable of the
#'   prototypes (or per variable of `variables`), each cell coloured by the
#'   value of the variable in its prototype. As the facets share the fill
#'   scale, the values are rescaled to \[0, 1\] variable by variable, unless
#'   `common_scale` is `TRUE` (e.g. for standardised data). With `order =
#'   "correlation"`, planes that look alike are placed side by side
#'   (Vesanto, 1999): the planes follow the optimal order of the leaves
#'   (Bar-Joseph et al., 2001) of the average-linkage tree of the
#'   distances \eqn{1 - r} between them, \eqn{r} being the correlation of
#'   two variables over the prototypes. Maps fitted to vector data only,
#'   but with `planes`. A map fitted to reduced data (see
#'   [reduced_data()]) shows the planes of the original variables, which
#'   `variables` names: give it when there are many, such as the words of
#'   documents.
#'
#'   With `form = "smooth"`, the numerical planes are smooth surfaces
#'   rather than cells, as the smooth u-matrix and the planes of a GTM (see
#'   [autoplot.gtm_fit()]): the values of the units are interpolated at the
#'   nodes of a regular grid over the map (ten per unit spacing up to 1000
#'   units, fewer beyond) by Gaussian radial basis functions, on
#'   overlapping boxes blended together (a simplified version of the
#'   algorithm of Pouderoux et al., 2004), across the edges of a cylinder,
#'   a torus or a sphere, and leaving out the units without a value (the
#'   empty units of a summary of `planes`). The surfaces cover the units,
#'   and the borders of `borders` stop at their edges.
#'
#'   A map fitted with factors (see [fit()]) has one plane per variable of
#'   the data, and `variables` names these variables. The prototypes give
#'   the proportions of the levels of a factor around each unit, once their
#'   scaling is undone: its indicators averaged over the neighbourhood.
#'   `form` chooses how a factor is drawn, together with `"cells"` or
#'   `"smooth"` for the numerical planes (e.g. `form = c("smooth",
#'   "main")`):
#'   - `"bars"`: bars of the proportions, on a common scale from 0 to 1.
#'     The default up to six levels: the bars of more levels are too thin.
#'   - `"main"`: the level of the largest proportion, with the area of its
#'     cell proportional to this proportion. The default beyond six levels.
#'   - `"props"`: one plane per level, coloured by its proportion.
#'
#'   The planes of the factors are plots of their own, combined with those
#'   of the numerical variables as below.
#'
#'   `planes`, a one-sided formula, chooses the planes, in its order: each
#'   term separated by `+` gives one plane or more. A training variable
#'   shows its prototypes: a column of the prototypes, or a variable of the
#'   formula of [fit()], a factor being drawn by `form` as above. Any other
#'   term is evaluated in `data`, one row per training observation (by
#'   default the training data, in their units and with their factors,
#'   for a map that kept them), and summarised in each unit with the
#'   weights of the map:
#'   - a term giving one value per observation, such as `log(population)`,
#'     gives its weighted mean in each unit, or for a factor the bars of
#'     its counts (as `bars()`) or its main level (as `main()`), as `form`
#'     chooses (by default bars up to six levels); missing values are left
#'     out;
#'   - a term giving a single value, such as `median(gdp)` or `sum(error)`,
#'     is evaluated on the observations of each unit: `n()` gives the sum
#'     of their weights (their number without weights) and `.weights` their
#'     weights, e.g. `weighted.mean(gdp, .weights)`. Such a term can
#'     summarise a subset of the observations of the unit, such as
#'     `mean(price[cut == "Ideal"])`: the observations of a unit have
#'     similar profiles, so that the planes of several subsets compare them
#'     at an equal profile (see `vignette("interpretation", package =
#'     "yasomi")`);
#'   - `main(x)` colours each unit by the level of `x` that weighs most in
#'     it, its cell sized as in the hit map, its area proportional to the
#'     proportion of that level; `props(x)` gives one plane per level, its
#'     proportion in each unit, and `counts(x)` its weighted count; `bars(x)`
#'     draws the counts of the levels in each unit as bars, on a scale
#'     common to the units (as the `"data"` display). The frequent levels
#'     weigh most: with `balanced = TRUE`, e.g. `main(x, balanced = TRUE)`,
#'     the counts of each level are divided by its total, then multiplied
#'     by the mean total of the levels, as if all the levels had the same
#'     weight. A unit then takes the level most over-represented in it,
#'     relatively to the whole data.
#'
#'   The empty units have no value. When all the planes are numerical, they
#'   are facets of one plot, as above, as is a single plane; otherwise each
#'   plane is a plot, the plots being combined by patchwork (in Suggests),
#'   their identical legends collected, and the numerical planes sharing
#'   their scale with `common_scale = TRUE` (see [share_scales()]). With
#'   `order = "correlation"`, the numerical planes are reordered in their
#'   places.
#' - `"prototypes"`: one glyph per unit, representing its prototype, or the
#'   row of `values` given for the unit. Maps fitted to vector data, or any
#'   map with `values`; the prototypes of a map fitted to reduced data are
#'   drawn in the original variables.
#' - `"data"`: glyphs inside each unit for the observations assigned to it,
#'   or for `values` given for each training observation. A numerical
#'   `values` gives one glyph per observation, whether it is a vector, a
#'   matrix or a data frame of numbers. A factor gives one glyph per unit,
#'   from the numbers of observations of each level (bars by default, on a
#'   common scale), as does a character or logical vector, or a data frame
#'   with one such column. Maps fitted to vector data and kept
#'   (`keep_data = TRUE` in [fit()]), or any map with `values`.
#' - `"labels"`: the labels of the observations written in the cells of
#'   their units, the rows and the columns of a contingency table, or the
#'   individuals and the levels of a disjunctive table, in two colours. The
#'   labels are by default the names of the observations (the row names of
#'   the data or the labels of the dissimilarities kept in the map), or
#'   `values`, one per training observation; the missing and empty ones are
#'   skipped. Available for every map.
#' - `"projection"`: the map in the data space, with the observations, the
#'   prototypes, and segments joining the prototypes of neighbouring units
#'   (see [grid_edges()]). Two-dimensional data are shown as they are; other
#'   data are projected on their first two principal components, oriented
#'   as in [som_init_pca()]. Maps fitted
#'   to vector data, with at least two variables (the observations are shown
#'   when they were kept).
#' - `"mds"`: the prototypes placed by the classical multidimensional
#'   scaling of their distances (see [prototype_distances()]), with
#'   segments joining the prototypes of neighbouring units (see
#'   [grid_edges()]): how the grid folds in the space of the prototypes, for
#'   every type of data. Each prototype is a point whose area is
#'   proportional to the number of observations of its unit (empty units are
#'   crosses), filled by `fill` when given. The axes give the share of each
#'   dimension in the sum of the absolute values of the eigenvalues of the
#'   scaling (negative eigenvalues come from non-Euclidean dissimilarities).
#' - `"training"`: the radius and the quantisation error at each assignment
#'   of the observations during the training, and the other quality
#'   measures of [training_quality()] when the map was fitted with
#'   `keep_history = TRUE` (see [autoplot.som_training()]). Available for
#'   every map.
#' - `"weights"`: the adaptive weights of the map (see [som_adaptive()]),
#'   as the share of each view (a variable, a group of variables or a
#'   dissimilarity) in the total dispersion of the weighted data. The
#'   views start standardised, with equal shares. With `form = "history"`
#'   (default), the shares after each update of the training, from the
#'   start (assignment 0); with `form = "bars"`, the final shares, the
#'   dashed line marking equal shares. Available for maps fitted with
#'   adaptive weights.
#'
#' The glyphs are chosen by `glyph`: parallel coordinates (`"lines"`, the
#' default), star plots (`"stars"`) or bar plots (`"bars"`, not available for
#' numerical observations). Each variable is rescaled to the size of the
#' glyphs separately, unless `global_scale` is `TRUE`, which suits variables
#' in the same unit, such as the values of a curve. The rays of a star
#' start on the right and turn anticlockwise, as in [graphics::stars()];
#' with `clock = TRUE`, they start at the top and turn clockwise, as the
#' hands of a clock, which suits cyclic variables, such as the hours of a
#' day. The bars of the variables have different colours, without a legend
#' when there are more than 12 variables, whose colours could not be told
#' apart (`ggplot2::guides(fill = "legend")` restores it).
#'
#' `borders` draws thick lines between the cells of neighbouring units of
#' different groups (see [grid_borders()]), e.g. different super-clusters
#' (see [super_cluster()] and [autoplot.som_super_cluster()]), thinner on
#' maps more than 15 units wide, over the displays drawn on the grid:
#' `"hits"`, `"u_matrix"`, `"smoothed_hits"`, `"p_matrix"`,
#' `"u_star_matrix"`, `"gradient"`, `"components"`, `"prototypes"`,
#' `"data"` and `"labels"`.
#'
#' `values`, given for each training observation, draws the observations
#' over the displays on the grid that colour the cells, `"hits"`,
#' `"u_matrix"`, `"components"`, `"smoothed_hits"`, `"p_matrix"` and
#' `"u_star_matrix"`, to show where the groups or the values of a
#' variable lie with respect to the structure of the map, its valleys and
#' its ridges, e.g. on a large map, whose units hold few observations each,
#' whereas the `"data"` display shows the values in each unit. Each
#' observation is a point with a black outline, coloured by its value (a
#' level, or a number on the viridis scale), spread with the others of its
#' unit on a spiral around the centre of its cell; the missing values are
#' not drawn. The points are smaller on wider maps and in crowded units,
#' sized for panels of about 5 cm, as in a figure combining several
#' displays with patchwork. The numerical
#' fills of the cells then turn to shades of grey, from light to dark grey.
#'
#' The maps are drawn with equal scales on both axes and without axes.
#' Numerical fills use the viridis scale ([ggplot2::scale_fill_viridis_c()]),
#' other values the default scales of ggplot2: adding a scale to the plot
#' replaces them. An argument that does not apply to `type` is ignored with a
#' warning.
#'
#' @param object,model a fitted map, an object of class `"som_fit"` (see
#'   [fit()]).
#' @param data for `"components"` with `planes`: `NULL` (default, the
#'   training data kept in a map of vector data) or a data frame with one
#'   row per training observation, in which the terms of `planes` are
#'   evaluated.
#' @param type the display (see Details).
#' @param fill for `"hits"` and `"mds"`: `NULL` (default) or the values
#'   used to colour the cells or the points, one per unit (a numerical
#'   vector, a factor, or a character or logical vector turned into a
#'   factor).
#' @param form for `"u_matrix"`: `NULL` or `"mean"` (default), `"full"`,
#'   `"smooth"` or `"polygon"` (see [autoplot.som_prototype_dist()]). For
#'   `"gradient"`: `NULL` or `"arrows"` (default), `"borderlines"`,
#'   `"both"` or `"difference"` (see Details). For `"components"`: `NULL`
#'   (default) or the form of the numerical planes, `"cells"` (default) or
#'   `"smooth"`, and that of the factors, `"bars"`, `"main"` or `"props"`,
#'   one of each at most (see Details). For `"weights"`: `NULL` or
#'   `"history"` (default), or `"bars"`.
#' @param variables for `"components"`: `NULL` (default, all the variables)
#'   or the names or indices of the variables to display (the variables of
#'   the data for a map fitted with factors). For
#'   `"gradient"`: `NULL` (default, the distances between the prototypes),
#'   the names or indices of the variables of the field, or a list of
#'   disjoint groups of them, one field per group (see [gradient_field()]).
#' @param planes for `"components"`: `NULL` (default) or a one-sided
#'   formula of the planes to draw, training variables or summaries per
#'   unit of the variables of `data` (see Details), instead of
#'   `variables`, e.g. `~ gdp + mean(log(population)) + main(region)`.
#' @param common_scale for `"components"`: whether the values are shown on a
#'   common scale rather than rescaled variable by variable (default).
#' @param order for `"components"`: the order of the planes, `"data"`
#'   (default: the order of the variables, or of `variables`) or
#'   `"correlation"` (see Details).
#' @param values for `"prototypes"`: `NULL` (default, the prototypes) or a
#'   matrix or a data frame of numbers with one row per unit. For `"hits"`,
#'   `"u_matrix"`, `"components"`, `"smoothed_hits"`, `"p_matrix"` and
#'   `"u_star_matrix"`: `NULL` (default) or the values of the observations
#'   drawn over the display (see Details), one per training observation (a
#'   numerical vector, a factor, or a character or logical vector turned
#'   into a factor). For `"data"`:
#'   `NULL` (default, the observations kept in the map) or values with one
#'   element or row per training observation (see Details). For
#'   `"labels"`: `NULL` (default, the names of the observations) or the
#'   labels, one per training observation.
#' @param glyph for `"prototypes"` and `"data"`: `"lines"`, `"stars"` or
#'   `"bars"` (see Details).
#' @param global_scale for `"prototypes"` and `"data"`: whether all the
#'   values are rescaled together rather than variable by variable (the
#'   default, except for the numbers of observations of the levels of a
#'   factor).
#' @param clock for `"prototypes"` and `"data"` with the `"stars"` glyph:
#'   whether the stars start at the top and turn clockwise, as a clock,
#'   rather than on the right, turning anticlockwise (default).
#' @param smoothing for `"smoothed_hits"`: the number of units each
#'   observation votes for (3 by default, see [smoothed_hits()]).
#' @param radius for `"p_matrix"` and `"u_star_matrix"`: `NULL` (default,
#'   the Pareto radius) or the radius of the spheres around the prototypes
#'   (see [p_matrix()]).
#' @param sigma the standard deviation of a Gaussian kernel, in unit
#'   spacings. For `"gradient"`: `NULL` (default, one sixth of the number
#'   of units along the shorter side of the map, or of the diameter of a
#'   sphere) or the width of the kernel of the field (see
#'   [gradient_field()]). For the smooth u-matrix (`"u_matrix"` with `form
#'   = "smooth"`): `NULL` (default, 0.3) or the width of the kernel that
#'   smooths the distances between neighbouring prototypes (see
#'   [distance_surface()]); a larger value smooths their variations, as on
#'   maps with many more units than observations.
#' @param neighbourhood for `"gradient"`: the kernel, `"gaussian"`
#'   (default), `"linear"` or `"zero_one"` (see [gradient_field()]).
#' @param borders for the displays on the grid: `NULL` (default) or a group
#'   for each unit, a vector with one value per unit (see Details).
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns a data
#'   frame (which depends neither on `borders` nor on the observations drawn
#'   over the displays on the grid):
#'
#'   - `"hits"`: the cells of [grid_cells()] of the non-empty units, scaled,
#'     with a `size` column (the number of observations) and a `fill` column
#'     when `fill` is given;
#'   - `"u_matrix"`: see [fortify.som_prototype_dist()];
#'   - `"smoothed_hits"`, `"p_matrix"` and `"u_star_matrix"`: the cells of
#'     [grid_cells()], with the value of their unit in a column `hits`,
#'     `density` or `distance`, as in [smoothed_hits()], [p_matrix()] and
#'     [u_star_matrix()];
#'   - `"gradient"`: the vectors of [gradient_field()], weighted for groups
#'     of variables, with a column `length`, their length relative to the
#'     longest one; for `form = "difference"`, the cells of [grid_cells()]
#'     with the length of the difference of their unit in a column
#'     `difference`;
#'   - `"components"`: the cells of [grid_cells()] for each variable, with
#'     columns `variable`, `value` and `relative` (the value rescaled to
#'     \[0, 1\] for the variable); with `planes`, or for a map fitted with
#'     factors, the polygons of each plane (`variable`, the term or the
#'     variable), with columns `group` (the polygon),
#'     `kind` (`"value"`, `"main"` or `"bars"`) and `level` (the level of
#'     the main level or of the bar), `value` being the proportion of the
#'     main level or the count (or the proportion in the prototype) of the
#'     bar. With `form = "smooth"`, the numerical planes are the nodes of
#'     their surfaces, with columns `x`, `y`, `variable`, `value` and
#'     `relative` (rescaled over the nodes), `NA` outside the map of a
#'     sphere (and `unit`, `group` and `level` missing among planes of
#'     several kinds);
#'   - `"prototypes"` and `"data"`: one row per point of each glyph, with
#'     columns `group` (the glyph), `unit`, `variable` and `x` and `y` for
#'     lines and stars, or `xmin`, `xmax`, `ymin` and `ymax` for bars;
#'   - `"labels"`: one row per label drawn, with columns `label`,
#'   `observation` (the index of the training observation), `unit`, `x` and
#'   `y` (the position of the label), and `type` (`"row"` or `"column"`)
#'   for a contingency table, `"individual"` or `"level"` for a disjunctive
#'   table;
#'   - `"projection"`: one row per observation and per prototype, with
#'     columns `kind` (`"observation"` or `"prototype"`), `unit`, `x` and
#'     `y`;
#'   - `"mds"`: one row per unit, with columns `unit`, `x` and `y` (its
#'     coordinates), `size` (its number of observations) and `fill` when
#'     `fill` is given;
#'   - `"training"`: see [fortify.som_training()];
#'   - `"weights"`: one row per view and per update of the weights
#'     (`"history"`, the first row of each view giving its initial weight)
#'     or per view (`"bars"`, the final weights), with columns `assignment`
#'     (the assignment before the update, 0 for the start), `view` (the
#'     variable, group or dissimilarity), `weight` (the weight of the view)
#'     and `share` (its share of the dispersion).
#' @references Bar-Joseph, Z., Gifford, D. K. and Jaakkola, T. S. (2001)
#'   Fast optimal leaf ordering for hierarchical clustering,
#'   *Bioinformatics*, 17(suppl. 1), S22--S29.
#'
#'   Pölzlbauer, G., Dittenbach, M. and Rauber, A. (2006) Advanced
#'   visualization of self-organizing maps with vector fields, *Neural
#'   Networks*, 19(6--7), 911--922.
#'
#'   Pouderoux, J., Tobor, I., Gonzato, J.-C. and Guitton, P. (2004) Adaptive
#'   hierarchical RBF interpolation for creating smooth digital elevation
#'   models, in: *Proceedings of the Twelfth ACM International Symposium on
#'   Advances in Geographical Information Systems 2004*, pp. 232--240.
#'
#'   Vesanto, J. (1999) SOM-based data visualization methods, *Intelligent
#'   Data Analysis*, 3(2), 111--126.
#'
#'   Vesanto, J. (2002) *Data Exploration Process Based on the
#'   Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
#'   Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
#'   Computing Series No. 115.
#' @seealso [som_plotly()] for interactive versions of these displays.
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(10, 7, topology = "hexagonal")), X)
#'
#' autoplot(map)
#' autoplot(map, type = "u_matrix")
#' autoplot(map, type = "smoothed_hits")
#' autoplot(map, type = "u_star_matrix")
#' autoplot(map, type = "gradient")
#' autoplot(map, type = "gradient", form = "borderlines", sigma = 2)
#' autoplot(map, type = "components")
#' autoplot(map, type = "components", order = "correlation")
#' autoplot(map, type = "prototypes", glyph = "stars")
#' autoplot(map, type = "data", values = iris$Species)
#' # the flowers over the u-matrix
#' autoplot(map, type = "u_matrix", values = iris$Species)
#' # planes of a training variable and of summaries of the flowers
#' autoplot(map,
#'   type = "components", data = iris,
#'   planes = ~ Petal.Length + median(Sepal.Width) + n()
#' )
#' if (requireNamespace("patchwork", quietly = TRUE)) {
#'   autoplot(map,
#'     type = "components", data = iris,
#'     planes = ~ Petal.Length + main(Species) + bars(Species)
#'   )
#' }
#'
#' # daily curves of electricity demand, drawn as curves and as clocks
#' days <- matrix(adelaide_demand$demand, ncol = 48, byrow = TRUE)
#' daily <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), days)
#' autoplot(daily, type = "prototypes", global_scale = TRUE)
#' autoplot(daily,
#'   type = "prototypes", glyph = "stars", global_scale = TRUE,
#'   clock = TRUE
#' )
#' autoplot(map, type = "projection")
#'
#' # the hit map coloured by a clustering of the prototypes
#' clusters <- cutree(hclust(prototype_distances(map), method = "ward.D2"), 3)
#' autoplot(map, fill = factor(clusters))
#'
#' # a custom display of the u-matrix
#' ggplot(map, type = "u_matrix") +
#'   geom_polygon(aes(x, y, group = cell, fill = distance)) +
#'   scale_fill_distiller(palette = "Greys") +
#'   coord_equal()
#' @exportS3Method ggplot2::autoplot
autoplot.som_fit <- function(object,
                             type = c(
                               "hits", "u_matrix", "components",
                               "prototypes", "data", "labels",
                               "projection", "mds", "training",
                               "smoothed_hits", "p_matrix", "u_star_matrix",
                               "gradient", "weights"
                             ),
                             fill = NULL,
                             form = NULL,
                             variables = NULL,
                             planes = NULL,
                             data = NULL,
                             common_scale = FALSE,
                             order = c("data", "correlation"),
                             values = NULL,
                             glyph = c("lines", "stars", "bars"),
                             global_scale = FALSE,
                             clock = FALSE,
                             smoothing = 3,
                             radius = NULL,
                             sigma = NULL,
                             neighbourhood = c(
                               "gaussian", "linear", "zero_one"
                             ),
                             borders = NULL,
                             ...) {
  rlang::check_dots_empty()
  ## the labels must be taken before the arguments are evaluated
  fill_label <- argument_label(rlang::enquo(fill))
  values_label <- argument_label(rlang::enquo(values))
  type <- match.arg(type)
  given <- given_arguments(display_arguments())
  options <- list(
    fill = fill, form = form, variables = variables, planes = planes,
    data = data, common_scale = common_scale, order = order,
    values = values, glyph = glyph, global_scale = global_scale,
    clock = clock, smoothing = smoothing, radius = radius, sigma = sigma,
    neighbourhood = neighbourhood, borders = borders,
    fill_label = fill_label, values_label = values_label
  )
  som_fit_display(object, type, options, given)$draw()
}

#' @rdname autoplot.som_fit
#' @exportS3Method ggplot2::fortify
fortify.som_fit <- function(model, data,
                            type = c(
                              "hits", "u_matrix", "components",
                              "prototypes", "data", "labels",
                              "projection", "mds", "training",
                              "smoothed_hits", "p_matrix", "u_star_matrix",
                              "gradient", "weights"
                            ),
                            fill = NULL,
                            form = NULL,
                            variables = NULL,
                            planes = NULL,
                            common_scale = FALSE,
                            order = c("data", "correlation"),
                            values = NULL,
                            glyph = c("lines", "stars", "bars"),
                            global_scale = FALSE,
                            clock = FALSE,
                            smoothing = 3,
                            radius = NULL,
                            sigma = NULL,
                            neighbourhood = c(
                              "gaussian", "linear", "zero_one"
                            ),
                            borders = NULL,
                            ...) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  given <- given_arguments(display_arguments())
  options <- list(
    fill = fill, form = form, variables = variables, planes = planes,
    data = if (!missing(data)) data, common_scale = common_scale,
    order = order, values = values, glyph = glyph,
    global_scale = global_scale, clock = clock, smoothing = smoothing,
    radius = radius, sigma = sigma, neighbourhood = neighbourhood,
    borders = borders, fill_label = "fill", values_label = "values"
  )
  som_fit_display(model, type, options, given)$data
}

#' Arguments of the displays of fitted maps
#'
#' @returns The names of the arguments of `autoplot.som_fit()` that apply to
#'   some of the displays only.
#' @noRd
display_arguments <- function() {
  c(
    "fill", "form", "variables", "planes", "data", "common_scale", "order",
    "values", "glyph", "global_scale", "clock", "smoothing", "radius",
    "sigma", "neighbourhood", "borders"
  )
}

#' Warn that a glyph ignores `clock`
#'
#' @param glyph the glyph, or the glyphs switched by the buttons of a
#'   display of `som_plotly()`, which use `clock` when one of them is a
#'   star.
#' @param given the names of the arguments that were given.
#' @param call the environment of the call, for the warning.
#' @returns `NULL`, invisibly.
#' @noRd
warn_unused_clock <- function(glyph, given, call) {
  if ("clock" %in% given && !("stars" %in% glyph)) {
    cli::cli_warn(
      c("The argument {.arg clock} is ignored by the {.val {glyph}}
         glyph{?s}.",
        "i" = "{.arg clock} applies to the {.val stars} glyph."
      ),
      class = "yasomi_warning_unused_argument",
      call = call
    )
  }
  invisible()
}

#' Label of an argument
#'
#' A column of a data frame, `data$name` or `data[["name"]]`, is labelled
#' by its name, as ggplot2 names the variables mapped in [ggplot2::aes()];
#' another expression by its text.
#'
#' @param quo the quosure of the argument (see [rlang::enquo()]).
#' @returns A string, the title of the legend of the argument.
#' @noRd
argument_label <- function(quo) {
  expr <- rlang::quo_get_expr(quo)
  ## data$name, data$"name" or data[["name"]], not data[[i]]
  column <- rlang::is_call(expr, "$", n = 2) ||
    (rlang::is_call(expr, "[[", n = 2) && rlang::is_string(expr[[3]]))
  if (column) {
    return(as.character(expr[[3]]))
  }
  rlang::as_label(quo)
}

#' Arguments given in a call
#'
#' @param names the names of formal arguments of the calling function.
#' @param env the environment of the calling function.
#' @returns The names of the arguments that were given, not missing.
#' @noRd
given_arguments <- function(names, env = rlang::caller_env()) {
  missing_args <- vapply(names, function(name) {
    eval(call("missing", as.name(name)), env)
  }, logical(1))
  names[!missing_args]
}

#' Display of a fitted map
#'
#' @param object a fitted map.
#' @param type the display.
#' @param options a list of the arguments of `autoplot.som_fit()`, plus the
#'   labels of the `fill` and `values` arguments.
#' @param given the names of the arguments that were given.
#' @param call the environment of the call, for the error messages.
#' @param extra the names of other arguments that the display uses (those
#'   of `som_plotly()`).
#' @param overlay whether the displays on the grid draw the observations
#'   coloured by `values` (see `with_observations()`): not those of
#'   `som_plotly()`, for which `values` is not used.
#' @returns A list with `data` and `draw` (see the top of the file).
#' @noRd
som_fit_display <- function(object, type, options, given,
                            call = rlang::caller_env(), extra = character(),
                            overlay = TRUE) {
  check_som_fit(object, arg = "object", call = call)
  used <- display_used(type)
  if (!overlay && type %in% observation_displays()) {
    used <- setdiff(used, "values")
  }
  used <- warn_unused_arguments(type, given, call, extra, used = used)
  ## the observations drawn over the display, its cells in shades of grey
  grey <- type %in% observation_displays() && "values" %in% used &&
    !is.null(options$values)
  form <- if (type == "u_matrix") {
    match.arg(options$form, c("mean", "full", "smooth", "polygon"))
  }
  display <- switch(type,
    hits = hits_display(object, options$fill, options$fill_label, call,
      grey = grey
    ),
    u_matrix = distances_display(
      prototype_distances(object), form, grey,
      surface_sigma(options$sigma, call)
    ),
    components = components_display(
      object, options$variables, options$common_scale, options$order, call,
      grey, options$planes, options$data, options$form
    ),
    prototypes = ,
    data = glyph_display(object, type, options, given, call),
    labels = labels_display(object, options$values, call),
    projection = projection_display(object, call),
    mds = mds_display(object, options$fill, options$fill_label, call),
    training = training_display(training_quality(object)),
    smoothed_hits = ,
    p_matrix = ,
    u_star_matrix = density_display(object, type, options, call, grey),
    gradient = gradient_display(object, options, call),
    weights = weights_display(object, options$form, call)
  )
  if ("borders" %in% used && !is.null(options$borders)) {
    display <- with_borders(
      display, object$model$grid, options$borders, call
    )
  }
  if (grey) {
    ## the cells of the full u-matrix are half as wide
    radius <- if (identical(form, "full")) 0.2 else 0.35
    display <- with_observations(
      display, object, options$values, options$values_label, radius, call
    )
  }
  display
}

#' Displays on the grid that draw the observations
#'
#' @returns The displays of `autoplot.som_fit()` whose `values` are the
#'   values of the training observations drawn over them (see
#'   `with_observations()`).
#' @noRd
observation_displays <- function() {
  c(
    "hits", "u_matrix", "components", "smoothed_hits", "p_matrix",
    "u_star_matrix"
  )
}

#' Draw the observations over a display on the grid
#'
#' Each training observation is a point spread around its unit on a
#' sunflower spiral (`spread_positions()`, the positions of the plotly
#' landscape), coloured by its value, with a black outline; the
#' observations whose value is missing are not drawn. The points are
#' smaller on wider maps and in crowded units (`observation_size()`).
#'
#' @param display a list with `data` and `draw` (see the top of the file),
#'   whose cells are in shades of grey.
#' @param object a fitted map.
#' @param values the value of each training observation, a number or a
#'   level.
#' @param label the title of the colour legend.
#' @param radius the radius of the discs of the observations around their
#'   units.
#' @param call the environment of the call, for the error messages.
#' @returns The display, whose `draw()` adds the observations, with their
#'   positions in `observations` (columns `observation`, `unit`, `x`, `y`
#'   and `value`).
#' @noRd
with_observations <- function(display, object, values, label, radius, call) {
  values <- check_observation_values(
    values, length(object$unit), "values", call
  )
  grid <- object$model$grid
  units <- unname(object$unit)
  positions <- spread_positions(units, grid$pts, radius)
  points <- data.frame(
    observation = seq_along(units), unit = units,
    x = positions[, 1], y = positions[, 2], value = values
  )
  points <- points[!is.na(points$value), , drop = FALSE]
  size <- observation_size(grid, units, radius)
  display$observations <- points
  draw <- display$draw
  display$draw <- function() {
    ## the legend of the observations first: without an order, ggplot2
    ## orders the legends by a hash, which differs between platforms
    colour <- if (is.numeric(values)) {
      list(
        ggplot2::scale_colour_viridis_c(),
        ggplot2::guides(colour = ggplot2::guide_colourbar(order = 1))
      )
    } else {
      ## the keys of the levels, whatever the size of the points
      list(ggplot2::guides(colour = ggplot2::guide_legend(
        override.aes = list(size = 2), order = 1
      )))
    }
    add_layers(draw(), c(
      list(
        ggplot2::geom_point(ggplot2::aes(.data$x, .data$y),
          data = points, inherit.aes = FALSE, colour = "black",
          size = 1.3 * size + 0.1
        ),
        ggplot2::geom_point(
          ggplot2::aes(.data$x, .data$y, colour = .data$value),
          data = points, inherit.aes = FALSE, size = size
        ),
        ggplot2::labs(colour = label)
      ),
      colour
    ))
  }
  display
}

#' Size of the observations drawn over a display on the grid
#'
#' The sizes of ggplot2 are absolute, whereas the cells shrink with the
#' panel: the points are sized for a panel of about 5 cm wide, which a
#' display combined with others by patchwork often has, as a fraction of
#' the spacing of the points of the most crowded unit on the spiral
#' (`spread_positions()`), between 0.4 and 2.
#'
#' @param grid the prior structure of the map.
#' @param units the unit of each observation.
#' @param radius the radius of the discs of the observations around their
#'   units.
#' @returns The size of the points (see [ggplot2::geom_point()]), smaller on
#'   wider maps, whose cells are smaller, and in crowded units.
#' @noRd
observation_size <- function(grid, units, radius) {
  crowding <- max(tabulate(units, grid$size))
  ## the spacing of n points spread over a disc of radius r
  spacing <- sqrt(pi) * radius / sqrt(crowding)
  min(2, max(0.4, 30 * spacing / grid_span(grid)))
}

#' Arguments used by a display of a fitted map
#'
#' @param type the display (of `autoplot.som_fit()` or `som_plotly()`).
#' @returns The names of the arguments of `display_arguments()` that the
#'   display uses.
#' @noRd
display_used <- function(type) {
  switch(type,
    hits = c("fill", "values", "borders"),
    u_matrix = c("form", "sigma", "values", "borders"),
    components = c(
      "variables", "planes", "data", "common_scale", "order", "form",
      "values", "borders"
    ),
    prototypes = ,
    data = c("values", "glyph", "global_scale", "clock", "borders"),
    labels = c("values", "borders"),
    mds = "fill",
    smoothed_hits = c("smoothing", "values", "borders"),
    p_matrix = ,
    u_star_matrix = c("radius", "values", "borders"),
    gradient = c("form", "variables", "sigma", "neighbourhood", "borders"),
    surface = c("values", "sigma"),
    selection = "values",
    weights = "form",
    projection = ,
    training = character()
  )
}

#' Warn about the arguments that a display ignores
#'
#' @param type the display.
#' @param given the names of the arguments that were given.
#' @param call the environment of the call, for the warning.
#' @param extra the names of other arguments that the display uses.
#' @param used the names of the arguments that the display uses, by
#'   default those of a display of a self-organising map.
#' @returns The names of the arguments that the display uses, invisibly.
#' @noRd
warn_unused_arguments <- function(type, given, call, extra = character(),
                                  used = display_used(type)) {
  used <- c(used, extra)
  unused <- setdiff(given, used)
  if (length(unused) > 0L) {
    cli::cli_warn(
      c("{cli::qty(length(unused))}The argument{?s} {.arg {unused}}
         {?is/are} ignored by the {.val {type}} display.",
        "i" = if (length(used) > 0L) {
          "The {.val {type}} display uses {.arg {used}}."
        } else {
          "The {.val {type}} display has no option."
        }
      ),
      class = "yasomi_warning_unused_argument",
      call = call
    )
  }
  invisible(used)
}

#' Add the borders between groups of units to a display
#'
#' The sides of the cells that jut out of a map drawn without its cells
#' are clipped to its outline: the smooth u-matrix of a sphere, and the
#' smooth displays of a GTM, end there.
#'
#' @param display a list with `data` and `draw` (see the top of the file),
#'   and `outline`, the outline of a map drawn without its cells, to which
#'   the borders are clipped: that of a sphere for its smooth u-matrix
#'   (whose display also has `surface`, the surface over the whole
#'   rectangle, see `sphere_surface()`), or of the smooth displays of a
#'   GTM.
#' @param grid the prior structure of the map.
#' @param borders the group of each unit.
#' @param call the environment of the call, for the error messages.
#' @returns The display, whose `draw()` adds the borders, with the
#'   segments of the borders in `borders` (see `grid_borders()`), thinner
#'   on wider maps (`border_width()`).
#' @noRd
with_borders <- function(display, grid, borders, call) {
  borders <- check_unit_values(borders, grid$size, arg = "borders", call = call)
  segments <- grid_borders(grid, borders)
  if (!is.null(display$outline)) {
    segments <- clip_segments(segments, display$outline)
  }
  display$borders <- segments
  draw <- display$draw
  display$draw <- function() {
    add_layers(draw(), ggplot2::geom_segment(
      ggplot2::aes(.data$x, .data$y, xend = .data$xend, yend = .data$yend),
      data = segments, inherit.aes = FALSE, linewidth = border_width(grid),
      lineend = "round"
    ))
  }
  display
}

#' Add layers to a plot or to every plot of a patchwork
#'
#' @param plot a ggplot, or plots combined by patchwork (the planes of
#'   several kinds, see `planes_display()`).
#' @param layers a layer, or a list of layers, scales and labels.
#' @returns `plot` with `layers`, added to each of its plots.
#' @noRd
add_layers <- function(plot, layers) {
  if (inherits(plot, "patchwork")) plot & layers else plot + layers
}

#' Width of the borders between groups of units
#'
#' The widths of ggplot2 are absolute, whereas the cells shrink with the
#' panel: as the observations (`observation_size()`), the borders are sized
#' for a panel of about 5 cm wide, 1 on maps up to 15 units wide, thinner
#' on wider maps, down to 0.4.
#'
#' @param grid the prior structure of the map.
#' @returns The width of the borders (see [ggplot2::geom_segment()]).
#' @noRd
border_width <- function(grid) {
  min(1, max(0.4, 15 / grid_span(grid)))
}

#' Width of a map
#'
#' @param grid the prior structure of the map.
#' @returns The width of the map drawn by the displays on the grid, in
#'   units of the distance between neighbouring units: the range of the
#'   abscissae of the units, plus one cell.
#' @noRd
grid_span <- function(grid) {
  diff(range(grid$pts[, 1])) + 1
}

#' Hit map
#'
#' @param object a fitted map.
#' @param fill `NULL` or values, one per unit.
#' @param fill_label the title of the fill legend.
#' @param call the environment of the call, for the error messages.
#' @param limits the limits of the scale of numerical values of `fill`,
#'   `NULL` for their range.
#' @param grey whether the cells are in shades of grey, under the
#'   observations (see `with_observations()`).
#' @returns A list with `data` and `draw` (see the top of the file).
#' @noRd
hits_display <- function(object, fill, fill_label, call, limits = NULL,
                         grey = FALSE) {
  grid <- object$model$grid
  size <- tabulate(object$unit, grid$size)
  scale <- sqrt(size / max(size))
  scale[size == 0] <- NA
  cells <- grid_cells(grid, scale = scale)
  cells$size <- size[cells$unit]
  if (!is.null(fill)) {
    fill <- check_unit_values(fill, grid$size, arg = "fill", call = call)
    cells$fill <- fill[cells$unit]
  }
  draw <- function() {
    plot <- ggplot2::ggplot(cells, ggplot2::aes(.data$x, .data$y,
      group = .data$unit
    )) +
      ggplot2::geom_polygon(
        data = grid_cells(grid), fill = NA, colour = "grey70"
      )
    if (is.null(fill)) {
      plot <- plot + if (grey) {
        ggplot2::geom_polygon(fill = cell_greys()[2])
      } else {
        ggplot2::geom_polygon()
      }
    } else {
      # every level of a scale kept with drop = FALSE has its key
      plot <- plot + ggplot2::geom_polygon(ggplot2::aes(fill = .data$fill),
        show.legend = TRUE
      ) +
        fill_scale(fill, limits, grey) +
        ggplot2::labs(fill = fill_label)
    }
    plot + map_layers()
  }
  list(data = cells, draw = draw)
}

#' Labels of the observations in the cells of their units
#'
#' @param object a fitted map.
#' @param values `NULL` or the labels of the observations.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of the file), and
#'   `size`, the font size of the labels.
#' @noRd
labels_display <- function(object, values, call) {
  grid <- object$model$grid
  unit <- unname(object$unit)
  n <- length(unit)
  if (is.null(values)) {
    values <- map_observation_names(object)
    if (is.null(values)) {
      values <- seq_len(n)
    }
  } else if (!is.atomic(values) || length(values) != n) {
    cli::cli_abort(
      c("{.arg values} must give one label per training observation",
        "x" = "It has length {length(values)}, expected {n}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  values <- as.character(values)
  type <- if (inherits(object, "som_korresp")) korresp_types(object)
  # the missing and empty labels are not drawn
  drawn <- which(!is.na(values) & nzchar(values))
  unit <- unit[drawn]
  stacked <- stacked_labels(unit, values[drawn], grid)
  labels <- data.frame(
    label = values[drawn], observation = drawn, unit = unit,
    x = stacked$x, y = stacked$y
  )
  if (!is.null(type)) {
    labels$type <- type[drawn]
  }
  size <- stacked$size
  draw <- function() {
    mapping <- if (is.null(labels$type)) {
      ggplot2::aes(.data$x, .data$y, label = .data$label)
    } else {
      ggplot2::aes(.data$x, .data$y,
        label = .data$label, colour = .data$type
      )
    }
    ggplot2::ggplot(labels, mapping) +
      ggplot2::geom_polygon(
        ggplot2::aes(.data$x, .data$y, group = .data$unit),
        data = grid_cells(grid), fill = NA, colour = "grey70",
        inherit.aes = FALSE
      ) +
      ggplot2::geom_text(size = size) +
      map_layers()
  }
  list(data = labels, draw = draw, size = size)
}

#' Positions of labels stacked in the cells of their units
#'
#' The labels of a unit are stacked around the centre of its cell, with the
#' same spacing in all the cells, so that the most crowded one fits.
#'
#' @param unit the unit of each label.
#' @param labels the labels.
#' @param grid the prior structure.
#' @returns A list with components `x` and `y` (the position of each
#'   label) and `size` (the font size, from the most crowded cell and from
#'   the longest label).
#' @noRd
stacked_labels <- function(unit, labels, grid) {
  rank <- stats::ave(seq_along(unit), unit, FUN = seq_along)
  counts <- tabulate(unit, grid$size)
  spacing <- min(0.25, 0.7 / max(counts - 1, 1))
  offset <- spacing * ((counts[unit] - 1) / 2 - (rank - 1))
  # a label of k characters takes about 0.6 * k * size mm, and a display
  # of usual width about 130 mm for the width of the grid
  width <- diff(range(grid$pts[, 1])) + 1
  longest <- max(nchar(labels), 1)
  size <- min(3.5, 14 / max(counts, 1), 220 / (width * longest))
  list(
    x = unname(grid$pts[unit, 1]), y = unname(grid$pts[unit, 2]) + offset,
    size = max(size, 1.5)
  )
}

#' Check the arguments choosing the component planes
#'
#' @param variables `NULL` or the names or indices of the variables.
#' @param planes `NULL` or the formula of the planes.
#' @param data `NULL` or the data of the summaries of the planes.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL`, invisibly; aborts when `variables` and `planes` are both
#'   given, or `data` without `planes`.
#' @noRd
check_plane_arguments <- function(variables, planes, data, call) {
  if (!is.null(planes) && !is.null(variables)) {
    cli::cli_abort(
      c("{.arg variables} and {.arg planes} cannot be given together",
        "i" = "Name the variables in the formula of {.arg planes}."
      ),
      call = call
    )
  }
  if (is.null(planes) && !is.null(data)) {
    cli::cli_abort(
      c("{.arg data} needs {.arg planes}",
        "i" = "Choose the planes of {.arg data} by a formula, e.g.
               {.code planes = ~ mean(gdp)}."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Component planes
#'
#' @param object a fitted map.
#' @param variables `NULL` or the names or indices of the variables.
#' @param common_scale whether the values are on a common scale.
#' @param order the order of the planes, `"data"` or `"correlation"`.
#' @param call the environment of the call, for the error messages.
#' @param grey whether the cells are in shades of grey, under the
#'   observations (see `with_observations()`).
#' @param planes,data `NULL`, or the planes chosen by a formula and the data
#'   of their summaries (see `planes_display()`).
#' @param form `NULL`, or the forms of the numerical planes and of the
#'   factors (see `plane_forms()`).
#' @returns A list with `data` and `draw` (see the top of the file). The
#'   smooth planes (see `smooth_prototype_planes()`) add `outline` and
#'   `planes`.
#' @noRd
components_display <- function(object, variables, common_scale, order,
                               call, grey = FALSE, planes = NULL,
                               data = NULL, form = NULL) {
  forms <- plane_forms(form, call)
  check_plane_arguments(variables, planes, data, call)
  if (!is.null(planes)) {
    terms <- plane_terms(planes, call)
    return(planes_display(
      object, terms, rlang::f_env(planes), data, common_scale, order, call,
      grey, forms
    ))
  }
  check_flag(common_scale, call = call)
  order <- rlang::arg_match(order, c("data", "correlation"),
    error_call = call
  )
  if (!inherits(object, "som_numeric")) {
    abort_not_numerical(object, arg = "object", call = call)
  }
  if (has_factors(object)) {
    ## the planes of the variables, each factor as a whole
    names <- names(variable_columns(object))
    selected <- select_variables(variables, names, call)
    return(planes_display(
      object, rlang::syms(names[selected]), rlang::empty_env(), NULL,
      common_scale, order, call, grey, forms
    ))
  }
  ## the original variables of a map of reduced data
  names <- original_variable_names(object)
  selected <- select_variables(variables, names, call)
  prototypes <- original_prototypes(object, selected)
  if (order == "correlation") {
    ordered <- correlation_order(prototypes)
    selected <- selected[ordered]
    prototypes <- prototypes[, ordered, drop = FALSE]
  }
  if (forms$smooth) {
    return(smooth_unit_planes(
      object$model$grid, lapply(seq_along(selected), function(k) {
        unname(prototypes[, k])
      }), names[selected], common_scale, grey, call
    ))
  }
  cells <- grid_cells(object)
  pieces <- lapply(seq_along(selected), function(k) {
    value <- unname(prototypes[, k])
    data.frame(cells,
      variable = names[selected[k]],
      value = value[cells$unit],
      relative = rescale_unit(value)[cells$unit]
    )
  })
  data <- do.call(rbind, pieces)
  data$variable <- factor(data$variable, levels = names[selected])
  draw <- function() {
    if (common_scale) {
      aesthetic <- ggplot2::aes(fill = .data$value)
      scale <- continuous_fill(grey)
    } else {
      aesthetic <- ggplot2::aes(fill = .data$relative)
      ## the limits keep the breaks when every value is 0.5 (a single unit)
      scale <- continuous_fill(grey,
        limits = c(0, 1), breaks = c(0, 1), labels = c("min", "max")
      )
    }
    ## the title by labs(), which labs() and share_scales() can replace
    ggplot2::ggplot(data, ggplot2::aes(.data$x, .data$y,
      group = .data$unit
    )) +
      ggplot2::geom_polygon(aesthetic) +
      ggplot2::facet_wrap(ggplot2::vars(.data$variable)) +
      scale +
      ggplot2::labs(fill = "value") +
      map_layers()
  }
  list(data = data, draw = draw)
}

#' Whether a map was fitted with factors coded by indicators
#'
#' @param object a fitted map.
#' @returns `TRUE` when its coding has a factor coded by the indicators of
#'   its levels (not an ordered factor coded by integers).
#' @noRd
has_factors <- function(object) {
  any(vapply(
    object$coding$variables, function(variable) variable$kind == "factor",
    logical(1)
  ))
}

#' Order of the component planes by their correlations
#'
#' Planes that look alike side by side (Vesanto, 1999): the optimal order
#' of the leaves of the average-linkage tree of the distances `1 - r`
#' between the planes, `r` being the correlation of two variables over the
#' prototypes. A constant plane is uncorrelated with the others. Of an
#' order and its reverse, the one starting at the end that holds the first
#' column is chosen.
#'
#' @param values the values of the planes, one column per plane.
#' @returns The indices of the columns, in order.
#' @noRd
correlation_order <- function(values) {
  n <- ncol(values)
  if (n < 3L) {
    return(seq_len(n))
  }
  ## a constant plane has no correlation (a warning of cor()); the empty
  ## units of the summaries of observations are left out
  r <- suppressWarnings(stats::cor(values, use = "pairwise.complete.obs"))
  r[is.na(r)] <- 0
  diag(r) <- 1
  distances <- 1 - r
  tree <- stats::hclust(stats::as.dist(distances), method = "average")
  leaves <- leaf_order(tree$merge, distances)
  if (leaves[1L] > leaves[n]) {
    leaves <- rev(leaves)
  }
  leaves
}

#' Display of the density of the data on the map
#'
#' The smoothed data histogram, the P-matrix and the U*-matrix: one value
#' per unit, coloured on the cells of the units.
#'
#' @param object a fitted map.
#' @param type `"smoothed_hits"`, `"p_matrix"` or `"u_star_matrix"`.
#' @param options the options of the display (`smoothing` or `radius`).
#' @param call the environment of the call, for the error messages.
#' @param grey whether the cells are in shades of grey, under the
#'   observations (see `with_observations()`).
#' @returns A list with `data` and `draw` (see the top of the file), plus
#'   `values`, the value of each unit, and `label`, the title of their
#'   scale.
#' @noRd
density_display <- function(object, type, options, call, grey = FALSE) {
  what <- paste0("The {.val ", type, "} display")
  if (type == "smoothed_hits") {
    values <- smoothed_hit_values(object, options$smoothing, what, call)
    name <- "hits"
    label <- "smoothed hits"
  } else {
    density <- data_density(object, options$radius, what, "object", call)
    if (type == "p_matrix") {
      values <- density$values
      name <- "density"
      label <- "density"
    } else {
      values <- u_star_values(object, density$values)
      name <- "distance"
      label <- "U* distance"
    }
  }
  cells <- grid_cells(object$model$grid)
  cells[[name]] <- values[cells$unit]
  draw <- function() {
    ggplot2::ggplot(cells, ggplot2::aes(.data$x, .data$y,
      group = .data$unit, fill = .data[[name]]
    )) +
      ggplot2::geom_polygon() +
      continuous_fill(grey) +
      ggplot2::labs(fill = label) +
      map_layers()
  }
  list(data = cells, draw = draw, values = values, label = label)
}

#' Display of the gradient fields of a map
#'
#' The vectors of the fields (see `gradient_field()`) drawn as arrows or
#' borderlines over the mean u-matrix in shades of grey, or the map of the
#' differences between the fields of two groups of variables.
#'
#' @param object a fitted map.
#' @param options the options of the display (`form`, `sigma`,
#'   `neighbourhood` and `variables`).
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of the file), plus
#'   `form`, `field` (see `field_values()`) and, for the differences,
#'   `values` and `label`, as the displays of the density, or the mean
#'   u-matrix of the units, `distance`, and the texts of `field_meridians()`,
#'   `meridians`, for the arrows and borderlines.
#' @noRd
gradient_display <- function(object, options, call) {
  form <- match.arg(
    options$form, c("arrows", "borderlines", "both", "difference")
  )
  neighbourhood <- options$neighbourhood
  neighbourhood <- rlang::arg_match(neighbourhood,
    c("gaussian", "linear", "zero_one"),
    error_call = call
  )
  field <- field_values(object, options$sigma, neighbourhood,
    options$variables,
    arg = "object", call = call
  )
  grid <- object$model$grid
  cells <- grid_cells(grid)
  if (form == "difference") {
    values <- field_difference(field, call)
    cells$difference <- values[cells$unit]
    draw <- function() {
      ggplot2::ggplot(cells, ggplot2::aes(.data$x, .data$y,
        group = .data$unit, fill = .data$difference
      )) +
        ggplot2::geom_polygon() +
        ggplot2::scale_fill_viridis_c() +
        map_layers()
    }
    return(list(
      data = cells, draw = draw, form = form, field = field,
      values = values, label = "difference"
    ))
  }
  data <- field_frame(grid, field)
  lengths <- field_lengths(data)
  longest <- max(lengths)
  data$length <- if (longest > 0) lengths / longest else lengths
  distance <- u_matrix(object)$distance
  cells$distance <- distance[cells$unit]
  draw <- function() {
    plot <- ggplot2::ggplot(cells, ggplot2::aes(.data$x, .data$y,
      group = .data$unit
    )) +
      ggplot2::geom_polygon(ggplot2::aes(fill = .data$distance)) +
      ggplot2::scale_fill_gradient(
        low = field_greys()[1], high = field_greys()[2]
      )
    if (form != "arrows") {
      plot <- plot + borderline_layers(data, longest, grid)
    }
    if (form != "borderlines") {
      plot <- plot + arrow_layers(data, longest, grid)
    }
    if (!is.null(field$groups)) {
      ## the legends in a fixed order: ggplot2 orders them differently
      ## between sessions otherwise
      plot <- plot + ggplot2::scale_colour_manual(
        values = group_colours(length(field$groups)), name = NULL
      ) + ggplot2::guides(
        colour = ggplot2::guide_legend(order = 1),
        fill = ggplot2::guide_colourbar(order = 2)
      )
    }
    plot + map_layers()
  }
  list(
    data = data, draw = draw, form = form, field = field, distance = distance,
    meridians = field_meridians(grid, data)
  )
}

#' Lengths of the vectors of gradient fields
#'
#' @param data the vectors of the fields (see `gradient_field()`).
#' @returns The length of each vector: that of the tangent vector on a
#'   sphere, which its chord on the map keeps, except at the units of the
#'   bands, which have none.
#' @noRd
field_lengths <- function(data) {
  if (is.null(data$tz)) {
    return(sqrt(data$dx^2 + data$dy^2))
  }
  sqrt(data$tx^2 + data$ty^2 + data$tz^2)
}

#' Meridians of the vectors of the units of the bands of a sphere
#'
#' @param grid the prior structure of the map.
#' @param data the vectors of the fields (see `gradient_field()`).
#' @returns For each row of `data`, a text for the tooltips. It is `""`,
#'   except at the units whose cells are the bands of the poles of the map
#'   of a sphere, drawn without arrow: there, it is the longitude on the map
#'   of the meridian along which their vector leaves the pole.
#' @noRd
field_meridians <- function(grid, data) {
  text <- character(nrow(data))
  if (!is_sphere(grid)) {
    return(text)
  }
  banded <- data$unit %in% pole_units(grid) & field_lengths(data) > 0
  vectors <- as.matrix(data[banded, c("tx", "ty", "tz")]) %*%
    t(grid$projection$rotation)
  longitudes <- round(atan2(vectors[, 2], vectors[, 1]) * 180 / pi)
  text[banded] <- paste0(" (towards longitude ", longitudes, "\u00b0)")
  text
}

#' Lengths of the differences between two gradient fields
#'
#' @param field the gradient fields (see `field_values()`).
#' @param call the environment of the call, for the error messages.
#' @returns The length of the difference between the vectors of the two
#'   fields at each unit, not weighted.
#' @noRd
field_difference <- function(field, call) {
  n <- length(field$vectors)
  if (n != 2L || is.null(field$groups)) {
    cli::cli_abort(
      c("The {.val difference} form needs two groups of variables",
        "x" = if (is.null(field$groups)) {
          "{.arg variables} gives a single field."
        } else {
          "{.arg variables} gives {n} groups."
        },
        "i" = "Give {.arg variables} as a list of two groups."
      ),
      call = call
    )
  }
  sqrt(rowSums((field$vectors[[1]] - field$vectors[[2]])^2))
}

#' Shades of grey of the u-matrix under the gradient fields
#'
#' @returns The colours of the smallest and of the largest distances.
#' @noRd
field_greys <- function() {
  c("#F2F2F2", "#8C8C8C")
}

#' Colours of the groups of variables of the gradient fields
#'
#' @param n the number of groups.
#' @returns `n` colours: the palette of Okabe and Ito, without its black,
#'   blue and vermilion first, then the hues of ggplot2 beyond seven groups.
#' @noRd
group_colours <- function(n) {
  palette <- c(
    "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
    "#F0E442"
  )
  if (n > length(palette)) hue_colours(n) else palette[seq_len(n)]
}

#' Width of the lines of the gradient fields
#'
#' @param grid the prior structure of the map.
#' @returns The width of the arrows (in millimetres, as `linewidth` in
#'   ggplot2), smaller on larger maps.
#' @noRd
field_width <- function(grid) {
  span <- max(diff(range(grid$pts[, 1])), diff(range(grid$pts[, 2])), 1) + 1
  min(0.5, 12 / span)
}

#' Shapes of arrows
#'
#' @param x,y the starts of the arrows.
#' @param dx,dy the arrows.
#' @returns A list with `shafts`, a data frame with one row per arrow and
#'   columns `x`, `y`, `xend` and `yend`, the shaft ending at the base of
#'   the head, and `heads`, a data frame of the vertices of the triangles of
#'   the heads, with columns `arrow` (the index of the arrow), `x` and `y`,
#'   for the arrows of positive length. A head is at most 0.18 units long
#'   and 45% of its arrow, and 0.8 times as wide as long.
#' @noRd
arrow_shapes <- function(x, y, dx, dy) {
  lengths <- sqrt(dx^2 + dy^2)
  head <- pmin(0.18, 0.45 * lengths)
  ## the unit vector of each arrow, 0 for an arrow of length 0
  ux <- ifelse(lengths > 0, dx / lengths, 0)
  uy <- ifelse(lengths > 0, dy / lengths, 0)
  base_x <- x + dx - head * ux
  base_y <- y + dy - head * uy
  half <- 0.4 * head
  drawn <- which(lengths > 0)
  heads <- data.frame(
    arrow = rep(drawn, each = 3L),
    x = as.vector(rbind(
      x + dx, base_x - half * uy, base_x + half * uy
    )[, drawn]),
    y = as.vector(rbind(
      y + dy, base_y + half * ux, base_y - half * ux
    )[, drawn])
  )
  list(
    shafts = data.frame(x = x, y = y, xend = base_x, yend = base_y),
    heads = heads
  )
}

#' Layers of the arrows of the gradient fields
#'
#' @param data the vectors of the fields, with their `length` relative to
#'   the longest one.
#' @param longest the length of the longest vector.
#' @param grid the prior structure of the map.
#' @returns The layers of the arrows, the longest 0.8 units long, coloured
#'   by group, if any, black otherwise: the shafts, then the heads, one
#'   layer per colour, as the fill scale is that of the u-matrix, and on a
#'   sphere the dots of the units of the bands (see `field_dots()`).
#' @noRd
arrow_layers <- function(data, longest, grid) {
  layers <- arrow_shape_layers(data, longest, grid)
  dots <- field_dots(grid)
  if (is.null(dots)) {
    return(layers)
  }
  width <- field_width(grid)
  c(layers, list(ggplot2::geom_point(
    ggplot2::aes(.data$x, .data$y),
    data = dots, inherit.aes = FALSE, shape = 21, fill = "white",
    colour = "black", size = 4 * width, stroke = width
  )))
}

#' Units of a gradient field drawn without arrow
#'
#' @param grid the prior structure of the map.
#' @returns `NULL` on a flat grid; on a sphere, a data frame with columns
#'   `unit`, `x` and `y`: the two units whose cells are the bands of the
#'   poles of the map (see `pole_units()`), whose vectors are drawn as
#'   dots.
#' @noRd
field_dots <- function(grid) {
  if (!is_sphere(grid)) {
    return(NULL)
  }
  units <- pole_units(grid)
  data.frame(
    unit = units, x = unname(grid$pts[units, 1]),
    y = unname(grid$pts[units, 2])
  )
}

#' Layers of the shafts and heads of the arrows of the gradient fields
#'
#' @inheritParams arrow_layers
#' @returns The layers of the arrows, without the dots of `arrow_layers()`.
#' @noRd
arrow_shape_layers <- function(data, longest, grid) {
  scale <- if (longest > 0) 0.8 / longest else 0
  shapes <- arrow_shapes(data$x, data$y, scale * data$dx, scale * data$dy)
  shafts <- shapes$shafts
  heads <- shapes$heads
  width <- field_width(grid)
  if (is.null(data$group)) {
    return(list(
      ggplot2::geom_segment(
        ggplot2::aes(.data$x, .data$y, xend = .data$xend, yend = .data$yend),
        data = shafts, inherit.aes = FALSE, linewidth = width,
        colour = "black"
      ),
      ggplot2::geom_polygon(
        ggplot2::aes(.data$x, .data$y, group = .data$arrow),
        data = heads, inherit.aes = FALSE, fill = "black"
      )
    ))
  }
  shafts$group <- data$group
  heads$group <- data$group[heads$arrow]
  colours <- group_colours(nlevels(data$group))
  head_layers <- lapply(seq_along(colours), function(k) {
    ggplot2::geom_polygon(
      ggplot2::aes(.data$x, .data$y, group = .data$arrow),
      data = heads[as.integer(heads$group) == k, , drop = FALSE],
      inherit.aes = FALSE, fill = colours[k]
    )
  })
  c(list(ggplot2::geom_segment(
    ggplot2::aes(.data$x, .data$y,
      xend = .data$xend, yend = .data$yend, colour = .data$group
    ),
    data = shafts, inherit.aes = FALSE, linewidth = width
  )), head_layers)
}

#' Layers of the borderlines of the gradient fields
#'
#' @param data the vectors of the fields, with their `length` relative to
#'   the longest one.
#' @param longest the length of the longest vector.
#' @param grid the prior structure of the map.
#' @returns The layers of the borderlines (see `borderline_segments()`),
#'   wider when longer, coloured by group, if any, in vermilion otherwise.
#' @noRd
borderline_layers <- function(data, longest, grid) {
  segments <- borderline_segments(data, longest, grid)
  grouped <- !is.null(data$group)
  aesthetics <- if (grouped) {
    ggplot2::aes(.data$x, .data$y,
      xend = .data$xend, yend = .data$yend, linewidth = .data$length,
      colour = .data$group
    )
  } else {
    ggplot2::aes(.data$x, .data$y,
      xend = .data$xend, yend = .data$yend, linewidth = .data$length
    )
  }
  width <- field_width(grid)
  list(
    do.call(ggplot2::geom_segment, c(list(
      aesthetics,
      data = segments, inherit.aes = FALSE, lineend = "round"
    ), compact_list(list(colour = if (!grouped) "#D55E00")))),
    ggplot2::scale_linewidth(
      range = c(0.4, 3.2) * width, limits = c(0, 1), guide = "none"
    )
  )
}

#' Segments of the borderlines of the gradient fields
#'
#' @param data the vectors of the fields (see `gradient_field()`), with
#'   their `length` relative to the longest one.
#' @param longest the length of the longest vector.
#' @param grid the prior structure of the map.
#' @returns A data frame with one row per borderline and columns `x`, `y`,
#'   `xend`, `yend`, `length` and, for groups of variables, `group`: the
#'   vectors turned by a right angle and centred on their units, the
#'   longest 1.2 units long. On a sphere, the vectors are turned on the
#'   sphere and drawn by their chords (see `sphere_offsets()`), the
#'   borderlines clipped to the outline of the map, none at the units of
#'   the bands.
#' @noRd
borderline_segments <- function(data, longest, grid) {
  scale <- if (longest > 0) 0.6 / longest else 0
  sphere <- is_sphere(grid)
  turned <- if (sphere) {
    points <- grid$sphere[data$unit, , drop = FALSE]
    vectors <- as.matrix(data[c("tx", "ty", "tz")])
    sphere_offsets(grid, cross_products(points, vectors), data$unit)
  } else {
    cbind(-data$dy, data$dx)
  }
  segments <- data.frame(
    x = data$x - scale * turned[, 1], y = data$y - scale * turned[, 2],
    xend = data$x + scale * turned[, 1], yend = data$y + scale * turned[, 2],
    length = data$length
  )
  segments$group <- data$group
  if (sphere) {
    segments <- segments[!data$unit %in% pole_units(grid), , drop = FALSE]
    segments <- clip_segments(segments, sphere_outline(grid))
  }
  segments
}

#' Glyphs of the prototypes or of the data
#'
#' @param object a fitted map.
#' @param type `"prototypes"` or `"data"`.
#' @param options the arguments of `autoplot.som_fit()`.
#' @param given the names of the arguments that were given.
#' @param call the environment of the call, for the error messages.
#' @param cells whether to draw the outlines of the cells of the units
#'   (not for a GTM, whose units only sample its latent space).
#' @returns A list with `data` and `draw` (see the top of the file), and
#'   what `som_plotly()` draws: the `glyph`, the `values` drawn (a matrix
#'   with one row per glyph and named columns), the `units` of the rows,
#'   whether they are rescaled together (`global_scale`), the `alpha` of
#'   the lines and the stars, the title of the `legend` of the bars,
#'   whether they are `crowded` (no legend), `counts`, `NULL` or, when
#'   `values` are the counts of the levels of a factor, these counts, and
#'   whether the glyphs are the `prototypes` of the map.
#' @noRd
glyph_display <- function(object, type, options, given, call,
                          cells = TRUE) {
  grid <- object$model$grid
  glyph <- match.arg(options$glyph, c("lines", "stars", "bars"))
  global_scale <- options$global_scale
  check_flag(global_scale, arg = "global_scale", call = call)
  clock <- options$clock
  check_flag(clock, arg = "clock", call = call)
  values <- options$values
  counts <- FALSE
  prototypes <- type == "prototypes" && is.null(values)
  if (type == "prototypes") {
    if (is.null(values)) {
      if (!inherits(object, "som_numeric")) {
        abort_not_numerical(object, arg = "object", call = call)
      }
      values <- original_prototypes(object)
    } else {
      values <- check_glyph_values(values, grid$size, "one row per unit",
        arg = "values", call = call
      )
    }
    units <- seq_len(grid$size)
  } else {
    observations <- length(object$unit)
    if (is.null(values)) {
      if (!inherits(object, "som_numeric")) {
        abort_not_numerical(object, arg = "object", call = call)
      }
      if (is.null(object$data)) {
        abort_missing_data(
          "The {.val data} display without {.arg values}",
          "Give the values to display in {.arg values}, or fit the map with
           {.code keep_data = TRUE}.",
          call = call
        )
      }
      values <- completed_data(object)
    } else {
      values <- observation_values(values, observations, call)
    }
    if (is.factor(values)) {
      counts <- TRUE
      table <- table(factor(object$unit, levels = seq_len(grid$size)), values)
      values <- matrix(table,
        nrow = grid$size,
        dimnames = list(NULL, levels(values))
      )
      units <- which(rowSums(values) > 0)
      values <- values[units, , drop = FALSE]
      if (!("glyph" %in% given)) {
        glyph <- "bars"
      }
      if (!("global_scale" %in% given)) {
        global_scale <- TRUE
      }
    } else {
      units <- object$unit
      if (glyph == "bars") {
        cli::cli_abort(
          c("The {.val bars} glyph is not available for numerical
             observations",
            "i" = "Use {.code glyph = \"lines\"} or
                   {.code glyph = \"stars\"}, or give a factor in
                   {.arg values}."
          ),
          class = "yasomi_error_unsupported",
          call = call
        )
      }
    }
  }
  warn_unused_clock(glyph, given, call)
  if (is.null(colnames(values))) {
    colnames(values) <- prototype_variable_names(values)
  }
  data <- glyph_data(
    values, grid$pts[units, , drop = FALSE], units,
    grid$topology, glyph, global_scale, clock
  )
  ## the colours of more variables cannot be told apart
  crowded <- glyph == "bars" && ncol(values) > 12L
  fill_label <- if (counts) options$values_label else "variable"
  alpha <- if (type == "data" && !counts) 0.4 else 1
  draw <- function() {
    plot <- ggplot2::ggplot(data)
    if (cells) {
      plot <- plot + ggplot2::geom_polygon(
        ggplot2::aes(.data$x, .data$y, group = .data$unit),
        data = grid_cells(grid), fill = NA, colour = "grey85"
      )
    }
    plot <- plot + switch(glyph,
      lines = ggplot2::geom_path(
        ggplot2::aes(.data$x, .data$y, group = .data$group),
        alpha = alpha
      ),
      stars = ggplot2::geom_polygon(
        ggplot2::aes(.data$x, .data$y, group = .data$group),
        fill = NA, colour = "black", alpha = alpha
      ),
      bars = list(
        ggplot2::geom_rect(ggplot2::aes(
          xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin,
          ymax = .data$ymax, fill = .data$variable
        )),
        ggplot2::labs(fill = fill_label),
        if (crowded) ggplot2::guides(fill = "none")
      )
    )
    plot + map_layers()
  }
  list(
    data = data, draw = draw, glyph = glyph, values = values, units = units,
    global_scale = global_scale, alpha = alpha, legend = fill_label,
    crowded = crowded, counts = if (counts) values, prototypes = prototypes,
    cells = cells
  )
}

#' Values of glyphs rescaled to the unit interval
#'
#' @param values a numerical matrix with one row per glyph.
#' @param global_scale whether the values are rescaled together, or each
#'   column on its own.
#' @param limits `NULL`, or the values mapped to 0 and 1, the values
#'   beyond them being clipped (for counts, from 0).
#' @returns The matrix of the rescaled values.
#' @noRd
glyph_scale <- function(values, global_scale, limits = NULL) {
  if (!is.null(limits)) {
    scaled <- (values - limits[1]) / (limits[2] - limits[1])
    scaled <- pmin(pmax(scaled, 0), 1)
  } else if (global_scale) {
    scaled <- rescale_unit(values)
  } else {
    scaled <- apply(values, 2, rescale_unit)
  }
  matrix(scaled, nrow = nrow(values))
}

#' Coordinates of glyphs
#'
#' The glyphs of yasomi 0.3: parallel coordinates and bar plots in a box of
#' half-width 0.4 and half-height 0.45 (rectangular grid) or 0.33 (hexagonal
#' grid), star plots of radius at most 0.5, whose rays start on the right
#' and turn anticlockwise, or start at the top and turn clockwise (a
#' clock). A single variable is a horizontal dash across the box at the
#' height of its value (lines), or a ray from the centre (stars): one point
#' would draw nothing.
#'
#' @param values a numerical matrix with one row per glyph and named
#'   columns.
#' @param centres a two-column matrix of the centres of the glyphs.
#' @param units the unit of each glyph.
#' @param topology the topology of the grid.
#' @param glyph `"lines"`, `"stars"` or `"bars"`.
#' @param global_scale whether the values are rescaled together.
#' @param clock whether the stars start at the top and turn clockwise.
#' @param limits `NULL`, or the values at the bottom and the top of the
#'   glyphs (see `glyph_scale()`).
#' @returns A data frame with one row per point (lines, stars) or per bar,
#'   with columns `group` (the index of the glyph), `unit`, `variable`, and
#'   `x` and `y`, or `xmin`, `xmax`, `ymin` and `ymax`; with a single
#'   variable, two points per line or star.
#' @noRd
glyph_data <- function(values, centres, units, topology, glyph,
                       global_scale, clock = FALSE, limits = NULL) {
  n <- nrow(values)
  p <- ncol(values)
  width <- 0.4
  height <- glyph_half_height(topology)
  scaled <- as.vector(t(glyph_scale(values, global_scale, limits)))
  base <- data.frame(
    group = rep(seq_len(n), each = p),
    unit = rep(units, each = p),
    variable = factor(rep(colnames(values), times = n),
      levels = colnames(values)
    )
  )
  centre_x <- rep(centres[, 1], each = p)
  centre_y <- rep(centres[, 2], each = p)
  if (glyph == "lines") {
    offsets <- if (p == 1L) 0 else seq(-width, width, length.out = p)
    base$x <- centre_x + rep(offsets, times = n)
    base$y <- centre_y - height + 2 * height * scaled
  } else if (glyph == "stars") {
    angles <- rep(2 * pi * (seq_len(p) - 1) / p, times = n)
    if (clock) {
      ## from the top, clockwise: the mirror image of the default star
      ## across the first diagonal
      base$x <- centre_x + 0.5 * scaled * sin(angles)
      base$y <- centre_y + 0.5 * scaled * cos(angles)
    } else {
      base$x <- centre_x + 0.5 * scaled * cos(angles)
      base$y <- centre_y + 0.5 * scaled * sin(angles)
    }
  } else {
    bar_width <- 0.9 * 2 * width / p
    if (p == 1L) {
      ## a single bar, centred in the box
      left <- -0.5 * bar_width
    } else {
      bar_space <- 0.1 * 2 * width / (p - 1)
      left <- -width + (seq_len(p) - 1) * (bar_width + bar_space)
    }
    left <- rep(left, times = n)
    base$xmin <- centre_x + left
    base$xmax <- base$xmin + bar_width
    base$ymin <- centre_y - height
    base$ymax <- base$ymin + 2 * height * scaled
  }
  if (p == 1L && glyph != "bars") {
    base <- single_variable_glyphs(base, centres, glyph, width)
  }
  base
}

#' Glyphs of a single variable
#'
#' A glyph of a single point draws nothing: the point of each glyph is
#' doubled into a dash across the box (lines) or a ray from the centre of
#' the glyph (stars).
#'
#' @param base the data of the glyphs, one point per glyph (see
#'   `glyph_data()`).
#' @param centres a two-column matrix of the centres of the glyphs.
#' @param glyph `"lines"` or `"stars"`.
#' @param width the half-width of the box of the lines.
#' @returns `base` with two rows per glyph, in the order of the glyphs.
#' @noRd
single_variable_glyphs <- function(base, centres, glyph, width) {
  start <- base
  if (glyph == "lines") {
    start$x <- base$x - width
    base$x <- base$x + width
  } else {
    start$x <- centres[, 1]
    start$y <- centres[, 2]
  }
  both <- rbind(start, base)
  both <- both[order(both$group, rep(1:2, each = nrow(base))), , drop = FALSE]
  rownames(both) <- NULL
  both
}

#' Half-height of the box of a glyph
#'
#' @param topology the topology of the grid.
#' @returns The half-height of the box of the lines and the bars.
#' @noRd
glyph_half_height <- function(topology) {
  if (topology == "rectangular") 0.45 else 0.33
}

#' The map in the data space
#'
#' @param object a fitted map.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of the file),
#'   `edges` (the segments between the neighbouring units), `axes` (the
#'   titles of the axes) and `project`, the function that projects a matrix
#'   of prototypes (or of observations) onto the plane of the display.
#' @noRd
projection_display <- function(object, call) {
  if (!inherits(object, "som_numeric")) {
    abort_not_numerical(object, arg = "object", call = call)
  }
  ## the principal axes are those of the Euclidean distances between the
  ## coded observations
  check_model_metric(
    object, "The {.val projection} display needs", "observations",
    call = call
  )
  prototypes <- object$prototypes
  if (ncol(prototypes) < 2L) {
    cli::cli_abort(
      c("The {.val projection} display needs at least two variables",
        "x" = "{.arg object} is fitted to one variable."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  observations <- if (is.null(object$data)) NULL else completed_data(object)
  names <- prototype_variable_names(prototypes)
  if (ncol(prototypes) == 2L) {
    project <- function(x) unname(as.matrix(x))
    projected <- project(prototypes)
    projected_data <- if (is.null(observations)) NULL else project(observations)
    axes <- names
  } else {
    pca <- stats::prcomp(
      if (is.null(observations)) prototypes else observations
    )
    ## the signs of the axes do not depend on the platform
    pca$rotation <- orient_axes(pca$rotation, pca$x)
    ## not predict(): with scale. = FALSE, prcomp() takes its scale from the
    ## "scaled:scale" attribute that scale() leaves on the data, and
    ## predict() would divide by it
    project <- function(x) {
      unname(sweep(x, 2, pca$center) %*% pca$rotation[, 1:2])
    }
    projected <- project(prototypes)
    projected_data <- if (is.null(observations)) NULL else project(observations)
    variance <- pca$sdev^2 / sum(pca$sdev^2)
    axes <- sprintf("PC%d (%.1f%% of the variance)", 1:2, 100 * variance[1:2])
  }
  data <- data.frame(
    kind = "prototype", unit = seq_len(nrow(prototypes)),
    x = projected[, 1], y = projected[, 2]
  )
  if (!is.null(projected_data)) {
    data <- rbind(data.frame(
      kind = "observation", unit = object$unit,
      x = projected_data[, 1], y = projected_data[, 2]
    ), data)
  }
  edges <- grid_edges(object, positions = projected)
  draw <- function() {
    ggplot2::ggplot(data, ggplot2::aes(.data$x, .data$y)) +
      ggplot2::geom_point(
        data = data[data$kind == "observation", ],
        colour = "grey55", size = 1
      ) +
      ggplot2::geom_segment(
        ggplot2::aes(xend = .data$xend, yend = .data$yend),
        data = edges
      ) +
      ggplot2::geom_point(
        data = data[data$kind == "prototype", ], size = 1.5
      ) +
      ggplot2::coord_equal() +
      ggplot2::labs(x = axes[1], y = axes[2])
  }
  list(
    data = data, draw = draw, edges = edges, axes = axes, project = project
  )
}

#' Multidimensional scaling of the prototypes of a map
#'
#' @param object a fitted map.
#' @param fill `NULL` or values, one per unit.
#' @param fill_label the title of the fill legend.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of the file),
#'   `edges` (the segments between the neighbouring units) and `axes` (the
#'   titles of the axes).
#' @noRd
mds_display <- function(object, fill, fill_label, call) {
  grid <- object$model$grid
  if (grid$size < 3L) {
    cli::cli_abort(
      c("The {.val mds} display needs at least three units",
        "x" = "{.arg object} has {grid$size} unit{?s}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  scaling <- classical_scaling(prototype_distances(object))
  data <- data.frame(
    unit = seq_len(grid$size),
    x = scaling$points[, 1], y = scaling$points[, 2],
    size = tabulate(object$unit, grid$size)
  )
  if (!is.null(fill)) {
    fill <- check_unit_values(fill, grid$size, arg = "fill", call = call)
    data$fill <- fill
  }
  edges <- grid_edges(object, positions = scaling$points)
  axes <- sprintf("MDS%d (%.1f%%)", 1:2, 100 * scaling$share)
  draw <- function() {
    points <- if (is.null(fill)) {
      ggplot2::geom_point(
        ggplot2::aes(size = .data$size),
        data = data[data$size > 0, ], shape = 21, fill = "grey35",
        colour = "white"
      )
    } else {
      list(
        ggplot2::geom_point(
          ggplot2::aes(size = .data$size, fill = .data$fill),
          data = data[data$size > 0, ], shape = 21, colour = "white"
        ),
        fill_scale(fill),
        ggplot2::labs(fill = fill_label),
        ## the keys of the sizes would be white on white, those of the
        ## levels of a factor too small
        ggplot2::guides(
          size = ggplot2::guide_legend(override.aes = list(fill = "grey35")),
          fill = if (is.numeric(fill)) {
            "colourbar"
          } else {
            ggplot2::guide_legend(override.aes = list(size = 4))
          }
        )
      )
    }
    ggplot2::ggplot(data, ggplot2::aes(.data$x, .data$y)) +
      ggplot2::geom_segment(
        ggplot2::aes(xend = .data$xend, yend = .data$yend),
        data = edges, colour = "grey60"
      ) +
      ggplot2::geom_point(
        data = data[data$size == 0, ], shape = 4, colour = "grey35"
      ) +
      points +
      ggplot2::scale_size_area(max_size = 6) +
      ggplot2::coord_equal() +
      ggplot2::labs(x = axes[1], y = axes[2], size = "observations")
  }
  list(data = data, draw = draw, edges = edges, axes = axes)
}

#' Classical multidimensional scaling in two dimensions
#'
#' The signs of the axes, arbitrary in an eigendecomposition, are chosen so
#' that the point farthest from the origin along each axis has a positive
#' coordinate, so that the result does not depend on the platform.
#'
#' @param d a `dist` object.
#' @returns A list with components `points` (a matrix with two columns) and
#'   `share` (the eigenvalues of the two dimensions divided by the sum of
#'   the absolute values of all the eigenvalues).
#' @noRd
classical_scaling <- function(d) {
  squared <- as.matrix(d)^2
  n <- nrow(squared)
  centring <- diag(n) - 1 / n
  inner <- -centring %*% squared %*% centring / 2
  decomposition <- eigen((inner + t(inner)) / 2, symmetric = TRUE)
  values <- decomposition$values[1:2]
  points <- decomposition$vectors[, 1:2] %*% diag(sqrt(pmax(values, 0)))
  farthest <- points[cbind(apply(abs(points), 2, which.max), 1:2)]
  points <- sweep(points, 2, ifelse(farthest < 0, -1, 1), `*`)
  total <- sum(abs(decomposition$values))
  list(
    points = points,
    share = if (total > 0) values / total else c(0, 0)
  )
}

#' Plot the distances between the prototypes of a self-organising map
#'
#' `autoplot()` draws the u-matrix of a fitted self-organising map (Ultsch
#' and Siemon, 1990), from the distances between its prototypes. `fortify()`
#' gives the data drawn by `autoplot()`.
#'
#' There are three forms:
#'
#' - `"mean"` (default): the cells of the prior structure, coloured by the
#'   mean distance between the prototype of each unit and the prototypes of
#'   its neighbours (see [u_matrix()]).
#' - `"full"`: the cells of `"mean"` at half size, with cells of the same
#'   size between neighbouring units, coloured by the distance between their
#'   prototypes.
#' - `"smooth"`: the filled contours of the smooth surface of the distances
#'   between neighbouring prototypes (see [distance_surface()]): close to
#'   the mean distances at the units, with ridges between the units whose
#'   prototypes are far apart.
#' - `"polygon"`: a polygon for each unit, coloured as in `"mean"`, with a
#'   vertex in the direction of each of its neighbours (at distance 1 in the
#'   prior structure). The vertex is at the middle of the segment joining
#'   the two units for the smallest distance between neighbouring
#'   prototypes, and closer to the centre of the unit as the distance
#'   between their prototypes grows, at a tenth of this length for the
#'   largest one: the polygons of similar units touch, and gaps separate
#'   the groups of units. The vertices of the directions without a neighbour,
#'   on the sides of the grid, are placed by the mean distance to the
#'   neighbours of the unit. A similar display is offered by SOMbrero.
#'
#' The cells are drawn with equal scales on both axes and without axes, with
#' the viridis scale ([ggplot2::scale_fill_viridis_c()]); adding a fill scale
#' to the plot replaces it.
#'
#' @param object,model the distances between the prototypes of a fitted map,
#'   an object of class `"som_prototype_dist"` returned by
#'   [prototype_distances()]. Those of a GTM are refused: a GTM has no
#'   u-matrix (see [u_matrix()]).
#' @param data not used (an argument of the generic).
#' @param form `"mean"`, `"full"`, `"smooth"` or `"polygon"` (see
#'   Details).
#' @param sigma for `"smooth"`: `NULL` (default, 0.3) or the standard
#'   deviation of the Gaussian kernel, in unit spacings (see
#'   [distance_surface()]). A larger value smooths the variations of the
#'   distances between neighbouring units, as on maps with many more units
#'   than observations.
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns a data
#'   frame: for `"mean"`, `"full"` and `"polygon"`, one row per vertex of
#'   each cell or polygon, with columns `cell` (the index of the cell),
#'   `unit` (the index of the unit, `NA` for the cells between units), `x`,
#'   `y` and `distance`; for `"smooth"`, the surface of
#'   [distance_surface()].
#' @references Ultsch, A. and Siemon, H. P. (1990) Kohonen's self organizing
#'   feature maps for exploratory data analysis, in: *Proceedings of the
#'   International Neural Network Conference (INNC'90)*.
#' @seealso [u_matrix()] and [distance_surface()] for the values, and
#'   [autoplot.som_fit()], whose `"u_matrix"` display is this one.
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(10, 7, topology = "hexagonal")), X)
#' pd <- prototype_distances(map)
#' autoplot(pd)
#' autoplot(pd, form = "full")
#' autoplot(pd, form = "smooth")
#' autoplot(pd, form = "polygon")
#' @exportS3Method ggplot2::autoplot
autoplot.som_prototype_dist <- function(object,
                                        form = c(
                                          "mean", "full", "smooth", "polygon"
                                        ),
                                        sigma = NULL,
                                        ...) {
  rlang::check_dots_empty()
  check_no_gtm(object, "u-matrix")
  distances_display(object, match.arg(form),
    sigma = surface_sigma(sigma)
  )$draw()
}

#' @rdname autoplot.som_prototype_dist
#' @exportS3Method ggplot2::fortify
fortify.som_prototype_dist <- function(model, data,
                                       form = c(
                                         "mean", "full", "smooth", "polygon"
                                       ),
                                       sigma = NULL,
                                       ...) {
  rlang::check_dots_empty()
  check_no_gtm(model, "u-matrix")
  distances_display(model, match.arg(form),
    sigma = surface_sigma(sigma)
  )$data
}

#' Display of the u-matrix
#'
#' @param pd the distances between the prototypes.
#' @param form `"mean"`, `"full"`, `"smooth"` or `"polygon"`.
#' @param grey whether the cells are in shades of grey, under the
#'   observations (see `with_observations()`).
#' @param sigma the standard deviation of the kernel of the smooth form, in
#'   unit spacings (see [distance_surface()]).
#' @returns A list with `data` and `draw` (see the top of the file).
#' @noRd
distances_display <- function(pd, form, grey = FALSE, sigma = 0.3) {
  grid <- attr(pd, "grid")
  if (form == "smooth" && is_sphere(grid)) {
    nodes <- surface_nodes(grid, 10)
    surface <- sphere_surface(pd, nodes[1], nodes[2], sigma)
    data <- surface[c("x", "y", "distance")]
    data$distance[!surface$inside] <- NA
    draw <- function() {
      ggplot2::ggplot(sphere_contours(surface, grid), ggplot2::aes(
        .data$x, .data$y,
        group = .data$group, subgroup = .data$subgroup, fill = .data$level
      )) +
        ggplot2::geom_polygon() +
        grey_levels(grey) +
        ggplot2::labs(fill = "distance") +
        map_layers()
    }
    return(list(
      data = data, draw = draw, outline = sphere_outline(grid),
      surface = surface
    ))
  }
  if (form == "smooth") {
    nodes <- surface_nodes(grid, 10)
    data <- distance_surface(pd, nx = nodes[1], ny = nodes[2], sigma = sigma)
    draw <- function() {
      ggplot2::ggplot(data, ggplot2::aes(.data$x, .data$y,
        z = .data$distance
      )) +
        ggplot2::geom_contour_filled() +
        grey_levels(grey) +
        ggplot2::labs(fill = "distance") +
        map_layers()
    }
    return(list(data = data, draw = draw))
  }
  if (form == "polygon") {
    um <- u_matrix(pd)
    cells <- distance_polygons(pd)
  } else {
    um <- u_matrix(pd, form = form)
    cells <- if (is_sphere(grid)) {
      sphere_value_cells(grid, form)
    } else {
      cell_polygons(cbind(um$x, um$y), grid$topology,
        scale = if (form == "mean") 1 else 0.5
      )
    }
  }
  data <- data.frame(
    cell = cells$cell,
    unit = um$unit[cells$cell],
    x = cells$x,
    y = cells$y,
    distance = um$distance[cells$cell]
  )
  draw <- function() {
    ggplot2::ggplot(data, ggplot2::aes(.data$x, .data$y,
      group = .data$cell, fill = .data$distance
    )) +
      ggplot2::geom_polygon() +
      continuous_fill(grey) +
      map_layers()
  }
  list(data = data, draw = draw)
}

#' Shades of grey of the bands of a smooth surface
#'
#' @param grey whether the bands are in shades of grey (`cell_greys()`),
#'   under the observations (see `with_observations()`).
#' @returns The discrete fill scale of the shades of grey, or `NULL` (the
#'   colours of viridis of the filled contours).
#' @noRd
grey_levels <- function(grey) {
  if (grey) ggplot2::scale_fill_grey(start = 0.95, end = 0.4)
}

#' Polygons of the distances between neighbouring prototypes
#'
#' @param pd the distances between the prototypes.
#' @returns A data frame with one row per vertex of the polygon of each
#'   unit, with columns `cell` (the unit), `x` and `y` (see the `"polygon"`
#'   form of `autoplot.som_prototype_dist()`).
#' @noRd
distance_polygons <- function(pd) {
  grid <- attr(pd, "grid")
  n_directions <- if (grid$topology == "rectangular") 4L else 6L
  angles <- 2 * pi * (seq_len(n_directions) - 1) / n_directions
  pairs <- neighbour_pairs(grid)
  distances <- as.matrix(pd)[pairs]
  spread <- if (length(distances) > 0L) diff(range(distances)) else 0
  relative <- if (spread > 0) {
    (distances - min(distances)) / spread
  } else {
    0 * distances
  }
  if (is_sphere(grid)) {
    return(sphere_distance_polygons(grid, pairs, relative))
  }
  ## the direction from the first unit of each pair to the second (to its
  ## copy across the edges of a cylinder or a torus), and back
  step <- grid$pts[pairs[, 2], , drop = FALSE] + attr(pairs, "shift") -
    grid$pts[pairs[, 1], , drop = FALSE]
  direction <- round(atan2(step[, 2], step[, 1]) / (2 * pi / n_directions))
  shrink <- matrix(NA_real_, grid$size, n_directions)
  back <- direction + n_directions / 2
  shrink[cbind(pairs[, 1], direction %% n_directions + 1L)] <- relative
  shrink[cbind(pairs[, 2], back %% n_directions + 1L)] <- relative
  mean_shrink <- rowMeans(shrink, na.rm = TRUE)
  mean_shrink[is.nan(mean_shrink)] <- 0
  missing <- which(is.na(shrink), arr.ind = TRUE)
  shrink[missing] <- mean_shrink[missing[, 1]]
  radius <- 0.5 * (1 - 0.9 * t(shrink))
  data.frame(
    cell = rep(seq_len(grid$size), each = n_directions),
    x = rep(grid$pts[, 1], each = n_directions) + c(radius * cos(angles)),
    y = rep(grid$pts[, 2], each = n_directions) + c(radius * sin(angles))
  )
}

#' Plot the results of the tuning of a self-organising map
#'
#' `autoplot()` displays the results of [som_tune()].
#'
#' - `type = "measures"` (default): one point per fitted map, giving its
#'   error against the tuned parameter, with one panel for the
#'   quantisation error, one for the criterion of the tuning when it is
#'   another measure and one for each measure recorded with `measures`.
#'   The best map according to the criterion is circled. When several maps
#'   are fitted with the same parameters (random initialisations), a line
#'   joins the means of their values.
#' - `type = "pareto"`: the Pareto front of a tuning with `measures` (see
#'   the section "Pareto front" of [som_tune()]), in the plane of two of
#'   its objectives: one point per fitted map, coloured by the tuned
#'   parameter, the maps of the front circled. A staircase joins the maps
#'   that no other map dominates in this plane, which are those of the
#'   front with two objectives; with more objectives, the front also holds
#'   maps better for the objectives that are not drawn.
#'
#' `fortify()` gives the data drawn by `autoplot()`.
#'
#' The horizontal axis of the measures and the colours of the front give
#' the values of the tuned parameters: the values of the parameter that
#' varies, the combinations of the parameters when several vary, or the
#' runs of a random initialisation when no parameter varies.
#'
#' @param object,model an object of class `"som_tune"` returned by
#'   [som_tune()].
#' @param data not used (an argument of the generic).
#' @param type the display: `"measures"` or `"pareto"` (see Details).
#' @param objectives with `type = "pareto"`, the two objectives drawn,
#'   named by their columns in the results of the tuning: `"criterion"`,
#'   the names of the measures or `"quantisation_error"` (always recorded,
#'   even when it is not an objective of the front). The default draws the
#'   criterion and the first measure.
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns a data
#'   frame:
#'
#'   - with `type = "measures"`, with one row per fitted map and per
#'     measure, and columns `setting` (the values on the horizontal axis),
#'     `run`, `measure`, `value` and `best` (whether the map is the best
#'     one); when several tuned arguments vary, `setting` holds the values
#'     of the first one and `group`, drawn in colours, the values of the
#'     others;
#'   - with `type = "pareto"`, with one row per fitted map, and columns
#'     `fit` (the row of the map in the results), `setting`, `run`, `x` and
#'     `y` (the two objectives), `pareto` (whether the map is on the
#'     front), `staircase` (whether no other map dominates it in the plane
#'     of the two objectives) and `best`.
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' X <- scale(iris[1:4])
#' model <- som_model(som_grid(8, 8, topology = "hexagonal"))
#' tuned <- som_tune(model, X,
#'   max_radius = seq(2, 6, length.out = 5),
#'   criterion = kaski_lagus_error
#' )
#' autoplot(tuned)
#'
#' # the trade-off between the quantisation and the organisation
#' tuned <- som_tune(model, X,
#'   min_radius = seq(0, 2, by = 0.25),
#'   measures = c("organisation", "topographic_error")
#' )
#' autoplot(tuned)
#' autoplot(tuned, type = "pareto")
#' autoplot(tuned,
#'   type = "pareto",
#'   objectives = c("organisation", "topographic_error")
#' )
#' @exportS3Method ggplot2::autoplot
autoplot.som_tune <- function(object, type = c("measures", "pareto"),
                              objectives = NULL, ...) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  tune_display(object, type, objectives)$draw()
}

#' @rdname autoplot.som_tune
#' @exportS3Method ggplot2::fortify
fortify.som_tune <- function(model, data, type = c("measures", "pareto"),
                             objectives = NULL, ...) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  tune_display(model, type, objectives)$data
}

#' Display of the results of a tuning
#'
#' @param x an object of class `"som_tune"`.
#' @param type `"measures"` or `"pareto"`.
#' @param objectives the objectives drawn by the Pareto display, or `NULL`.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of the file).
#' @noRd
tune_display <- function(x, type = "measures", objectives = NULL,
                         call = rlang::caller_env()) {
  if (type == "pareto") {
    return(pareto_display(x, objectives, call))
  }
  results <- x$results
  n <- nrow(results)
  settings <- tune_settings(x)
  columns <- "quantisation_error"
  if (!x$is_quantisation) {
    columns <- c(columns, "criterion")
  }
  columns <- unique(c(columns, names(x$objectives)[-1]))
  measures <- vapply(columns, tune_measure_label, character(1), x = x)
  ## a measure that repeats the criterion is drawn once
  columns <- columns[!duplicated(measures)]
  measures <- measures[!duplicated(measures)]
  data <- data.frame(
    setting = rep(settings$axis, times = length(measures)),
    run = rep(results$run, times = length(measures)),
    measure = factor(rep(measures, each = n), levels = measures),
    value = unlist(results[columns], use.names = FALSE),
    best = rep(seq_len(n) == x$best_index, times = length(measures))
  )
  if (!is.null(settings$group)) {
    data$group <- rep(settings$group, times = length(measures))
  }
  xlab <- settings$axis_label
  draw <- function() {
    if (is.null(data$group)) {
      return(measures_plot(data, xlab, length(settings$varying) == 1L, x))
    }
    grouped_measures_plot(data, xlab, settings$group_label, x)
  }
  list(data = data, draw = draw)
}

#' Plot of the measures of a tuning
#'
#' @param data the data of the display (see `tune_display()`).
#' @param xlab the label of the horizontal axis.
#' @param lines whether to join the means of the settings by lines, when
#'   they are numerical.
#' @param x the tuning results.
#' @returns A ggplot object.
#' @noRd
measures_plot <- function(data, xlab, lines, x) {
  plot <- ggplot2::ggplot(data, ggplot2::aes(.data$setting, .data$value)) +
    ggplot2::geom_point()
  if (is.numeric(data$setting) && lines) {
    plot <- plot + ggplot2::stat_summary(
      ggplot2::aes(group = .data$measure),
      fun = mean, geom = "line"
    )
  }
  plot +
    ggplot2::geom_point(
      data = data[data$best, ], shape = 21, size = 4, stroke = 1,
      colour = "#D55E00"
    ) +
    ggplot2::facet_wrap(ggplot2::vars(.data$measure), scales = "free_y") +
    ggplot2::labs(x = xlab, y = if (is.null(x$objectives)) "error")
}

#' Plot of the measures of a tuning of several parameters
#'
#' The first parameter that varies is on the horizontal axis, the others
#' give the colours: numerical settings are joined by lines, the points of
#' the groups at a setting that is not numerical are set side by side.
#'
#' @param data the data of the display, with `group` (see
#'   `tune_display()`).
#' @param xlab the label of the horizontal axis.
#' @param colour the title of the legend of the groups.
#' @param x the tuning results.
#' @returns A ggplot object.
#' @noRd
grouped_measures_plot <- function(data, xlab, colour, x) {
  numerical <- is.numeric(data$setting)
  if (numerical) {
    data$position <- data$setting
  } else {
    groups <- nlevels(data$group)
    offset <- (as.integer(data$group) - (groups + 1) / 2) * 0.6 / groups
    data$position <- as.integer(data$setting) + offset
  }
  plot <- ggplot2::ggplot(data, ggplot2::aes(.data$position, .data$value)) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$group))
  if (numerical) {
    plot <- plot +
      ggplot2::stat_summary(
        ggplot2::aes(
          colour = .data$group,
          group = interaction(.data$group, .data$measure)
        ),
        fun = mean, geom = "line"
      )
  } else {
    ## the labels of grids and initialisations are long
    labels <- vapply(levels(data$setting), function(level) {
      paste(strwrap(level, 12), collapse = "\n")
    }, character(1))
    plot <- plot + ggplot2::scale_x_continuous(
      breaks = seq_along(labels), labels = labels, minor_breaks = NULL
    )
  }
  plot +
    ggplot2::geom_point(
      data = data[data$best, ], shape = 21, size = 4, stroke = 1,
      colour = "#D55E00"
    ) +
    ggplot2::scale_colour_viridis_d(end = 0.85) +
    ggplot2::facet_wrap(ggplot2::vars(.data$measure), scales = "free_y") +
    ggplot2::labs(
      x = xlab, y = if (is.null(x$objectives)) "error", colour = colour
    )
}

#' Values of the tuned parameters of a tuning
#'
#' @param x an object of class `"som_tune"`.
#' @returns A list with `setting`, the value of each fit (the value of the
#'   parameter that varies, a factor when it is not numerical, the
#'   combination of the parameters that vary or the run of a random
#'   initialisation), `label`, its label, `varying`, the names of the
#'   parameters that vary, and the horizontal axis of the display of the
#'   measures: `axis`, the value of the first parameter that varies (as
#'   `setting` for a single one), `axis_label`, its label, and, when several
#'   parameters vary, `group`, the combination of the others, a factor
#'   (the values of the other parameter when there are two, otherwise
#'   their names and values), and `group_label`, the label of the other
#'   parameter when there are two, otherwise their names.
#' @noRd
tune_settings <- function(x) {
  results <- x$results
  varying <- x$parameters[vapply(x$parameters, function(name) {
    length(unique(results[[name]])) > 1L
  }, logical(1))]
  if (length(varying) == 1L) {
    setting <- results[[varying]]
    if (!is.numeric(setting)) {
      setting <- factor(setting, levels = unique(setting))
    }
    label <- tune_axis_label(varying)
  } else if (length(varying) == 0L) {
    setting <- results$run
    label <- tune_axis_label("run")
  } else {
    labels <- do.call(paste, c(lapply(varying, function(name) {
      paste(name, "=", results[[name]])
    }), sep = ", "))
    setting <- factor(labels, levels = unique(labels))
    label <- "Parameters"
    axis <- results[[varying[1]]]
    if (!is.numeric(axis)) {
      axis <- factor(axis, levels = unique(axis))
    }
    others <- if (length(varying) == 2L) {
      as.character(results[[varying[2]]])
    } else {
      do.call(paste, c(lapply(varying[-1], function(name) {
        paste(name, "=", results[[name]])
      }), sep = ", "))
    }
    return(list(
      setting = setting, label = label, varying = varying, axis = axis,
      axis_label = tune_axis_label(varying[1]),
      group = factor(others, levels = unique(others)),
      group_label = if (length(varying) == 2L) {
        tune_axis_label(varying[2])
      } else {
        paste(varying[-1], collapse = ", ")
      }
    ))
  }
  list(
    setting = setting, label = label, varying = varying, axis = setting,
    axis_label = label
  )
}

#' Display of the Pareto front of a tuning
#'
#' @param x an object of class `"som_tune"`, tuned with `measures`.
#' @param objectives the two objectives drawn, or `NULL` for the criterion
#'   and the first measure.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of the file).
#' @noRd
pareto_display <- function(x, objectives, call) {
  if (is.null(x$objectives)) {
    cli::cli_abort(
      c("The tuning has no Pareto front",
        "i" = "Tune the map with {.arg measures}, e.g. {.code som_tune(model,
          data, ..., measures = \"organisation\")}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  ## the quantisation error, always recorded, can be drawn too
  directions <- c(x$objectives, quantisation_error = "min")
  directions <- directions[!duplicated(names(directions))]
  available <- names(directions)
  objectives <- objectives %||% available[1:2]
  valid <- is.character(objectives) && length(objectives) == 2L &&
    all(objectives %in% available) && objectives[1] != objectives[2]
  if (!valid) {
    cli::cli_abort(
      c("{.arg objectives} must name two distinct objectives of the tuning",
        "i" = "The tuning recorded {.val {available}}."
      ),
      call = call
    )
  }
  results <- x$results
  settings <- tune_settings(x)
  directions <- directions[objectives]
  values <- minimised(as.matrix(results[objectives]), directions)
  complete <- stats::complete.cases(values)
  staircase <- complete
  staircase[complete] <- pareto_ranks(values[complete, , drop = FALSE]) == 1L
  data <- data.frame(
    fit = seq_len(nrow(results)),
    setting = settings$setting,
    run = results$run,
    x = results[[objectives[1]]],
    y = results[[objectives[2]]],
    pareto = results$pareto,
    staircase = staircase,
    best = seq_len(nrow(results)) == x$best_index
  )
  labels <- vapply(objectives, tune_measure_label, character(1), x = x)
  draw <- function() {
    steps <- data[data$staircase, ]
    steps <- steps[order(steps$x, steps$y), ]
    plot <- ggplot2::ggplot(data, ggplot2::aes(.data$x, .data$y)) +
      ggplot2::geom_step(
        data = steps, colour = "grey50",
        direction = if (directions[1] == "min") "hv" else "vh"
      ) +
      ggplot2::geom_point(ggplot2::aes(colour = .data$setting), size = 2) +
      ggplot2::geom_point(
        ggplot2::aes(shape = "Pareto front"),
        data = data[data$pareto, ], size = 4, stroke = 1, colour = "#D55E00"
      ) +
      ggplot2::scale_shape_manual(
        values = 21, name = NULL,
        guide = ggplot2::guide_legend(order = 2)
      ) +
      ggplot2::labs(x = labels[1], y = labels[2], colour = settings$label)
    ## a fixed order of the legends: ggplot2 chooses one otherwise
    if (is.numeric(data$setting)) {
      plot + ggplot2::scale_colour_viridis_c(
        guide = ggplot2::guide_colourbar(order = 1)
      )
    } else {
      plot + ggplot2::scale_colour_viridis_d(
        guide = ggplot2::guide_legend(order = 1)
      )
    }
  }
  list(data = data, draw = draw)
}

#' Common layers of the maps
#'
#' @returns Equal scales on both axes, and a theme without axes and grid
#'   lines (the other elements of the current theme are kept).
#' @noRd
map_layers <- function() {
  list(
    ggplot2::coord_equal(),
    ggplot2::theme(
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()
    )
  )
}

#' Fill scale of values attached to the units
#'
#' @param values the values.
#' @param limits the limits of the scale of numerical values, `NULL` for
#'   the range of the values.
#' @param grey whether the cells are in shades of grey, under the
#'   observations (see `with_observations()`).
#' @returns The viridis scale (or the shades of grey) for numerical values,
#'   `NULL` (the default scale of ggplot2) otherwise.
#' @noRd
fill_scale <- function(values, limits = NULL, grey = FALSE) {
  if (is.numeric(values)) {
    continuous_fill(grey, limits = limits)
  } else {
    NULL
  }
}

#' Continuous fill scale of the cells of a display
#'
#' @param grey whether the cells are in shades of grey (`cell_greys()`),
#'   under the observations (see `with_observations()`), rather than in the
#'   colours of viridis.
#' @param ... the arguments of the scale (`name`, `limits`, `breaks`,
#'   `labels`).
#' @returns A continuous fill scale of ggplot2.
#' @noRd
continuous_fill <- function(grey, ...) {
  if (grey) {
    ggplot2::scale_fill_gradient(...,
      low = cell_greys()[1], high = cell_greys()[2]
    )
  } else {
    ggplot2::scale_fill_viridis_c(...)
  }
}

#' Shades of grey of the cells under the observations
#'
#' Darker than those of the gradient fields (`field_greys()`), whose
#' arrows are thin: the points of the observations, coloured and outlined
#' in black, stand out on both ends.
#'
#' @returns The colours of the smallest and of the largest values.
#' @noRd
cell_greys <- function() {
  c("#F2F2F2", "#666666")
}

#' Rescale values to the unit interval
#'
#' @param x numerical values.
#' @returns `x` mapped linearly to \[0, 1\]; 0.5 when all the values are
#'   equal.
#' @noRd
rescale_unit <- function(x) {
  limits <- range(x, na.rm = TRUE)
  if (limits[1] == limits[2]) {
    return(ifelse(is.na(x), NA_real_, 0.5))
  }
  (x - limits[1]) / (limits[2] - limits[1])
}

#' Names of the variables of prototypes
#'
#' @param prototypes a matrix.
#' @returns Its column names, or `V1`, `V2`, ... as in `tidy()`.
#' @noRd
prototype_variable_names <- function(prototypes) {
  names <- colnames(prototypes)
  if (is.null(names)) {
    names <- paste0("V", seq_len(ncol(prototypes)))
  }
  names
}

#' Select variables by names or indices
#'
#' @param variables `NULL`, names or indices.
#' @param names the names of the variables.
#' @param call the environment of the call, for the error messages.
#' @returns The indices of the selected variables.
#' @noRd
select_variables <- function(variables, names, call) {
  if (is.null(variables)) {
    return(seq_along(names))
  }
  if (is.character(variables)) {
    selected <- match(variables, names)
    unknown <- variables[is.na(selected)]
  } else if (is.numeric(variables) && all(variables == round(variables))) {
    selected <- as.integer(variables)
    unknown <- variables[selected < 1L | selected > length(names)]
  } else {
    cli::cli_abort(
      c("{.arg variables} must be names or indices of variables",
        "x" = "{.arg variables} is {.obj_type_friendly {variables}}."
      ),
      call = call
    )
  }
  if (length(unknown) > 0L || length(variables) == 0L) {
    cli::cli_abort(
      c("{.arg variables} must select variables of the prototypes",
        "x" = "Unknown: {.val {unknown}}.",
        "i" = "The variables are {.val {names}}."
      ),
      call = call
    )
  }
  selected
}

#' Check values attached to the units
#'
#' @param values the value to check.
#' @param size the number of units.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `values`, character and logical vectors being turned into
#'   factors.
#' @noRd
check_unit_values <- function(values, size, arg = rlang::caller_arg(values),
                              call = rlang::caller_env()) {
  if (!is.atomic(values) || is.matrix(values)) {
    cli::cli_abort(
      c("{.arg {arg}} must be a vector or a factor",
        "x" = "{.arg {arg}} is {.obj_type_friendly {values}}."
      ),
      call = call
    )
  }
  if (length(values) != size) {
    cli::cli_abort(
      c("{.arg {arg}} must have one value per unit",
        "x" = "{.arg {arg}} has length {.val {length(values)}}, expected
               {.val {size}}."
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

#' Check numerical values displayed as glyphs
#'
#' @param values the value to check.
#' @param rows the expected number of rows.
#' @param what the expected shape, for the error message.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `values` as a numerical matrix.
#' @noRd
check_glyph_values <- function(values, rows, what, arg, call) {
  if (is.data.frame(values)) {
    if (!all(vapply(values, is.numeric, logical(1)))) {
      cli::cli_abort(
        c("{.arg {arg}} must contain numbers",
          "x" = "{.arg {arg}} has non-numerical columns."
        ),
        call = call
      )
    }
    values <- as.matrix(values)
  } else if (is.numeric(values) && is.null(dim(values))) {
    values <- matrix(values, ncol = 1)
  }
  if (!is.matrix(values) || !is.numeric(values)) {
    cli::cli_abort(
      c("{.arg {arg}} must be a numerical vector, matrix or data frame",
        "x" = "{.arg {arg}} is {.obj_type_friendly {values}}."
      ),
      call = call
    )
  }
  check_dimension(values, rows, what, arg = arg, call = call)
  values
}

#' Values attached to the training observations
#'
#' @param values the value to check.
#' @param observations the number of training observations.
#' @param call the environment of the call, for the error message.
#' @returns A factor, or a numerical matrix with one row per observation.
#' @noRd
observation_values <- function(values, observations, call) {
  non_numeric_column <- is.data.frame(values) && ncol(values) == 1L &&
    !is.numeric(values[[1]])
  if (non_numeric_column) {
    values <- values[[1]]
  }
  if (is.character(values) || is.logical(values)) {
    values <- factor(values)
  }
  if (is.factor(values)) {
    if (length(values) != observations) {
      cli::cli_abort(
        c("{.arg values} must have one value per training observation",
          "x" = "{.arg values} has length {.val {length(values)}}, expected
                 {.val {observations}}."
        ),
        class = "yasomi_error_dimension",
        call = call
      )
    }
    return(values)
  }
  check_glyph_values(values, observations, "one row per training observation",
    arg = "values", call = call
  )
}
