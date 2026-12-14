#' Decomposition of the distortion of a self-organising map
#'
#' `distortion_decomposition()` computes the distortion of a fitted
#' self-organising map and splits it into three terms, unit by unit
#' (Vesanto, Sulkava and Hollmén, 2003): the local data variance, which
#' measures the quantisation of the data, the neighbourhood variance, which
#' measures the cost of the organisation of the map, and the neighbourhood
#' bias, the stress between the two.
#'
#' The distortion is the weighted mean over the observations of
#' \deqn{\sum_j h_{b_i j} \|x_i - m_j\|^2,}{sum_j h_(b_i j) ||x_i -
#' m_j||^2,} where \eqn{b_i}{b_i} is the best matching unit of the
#' observation \eqn{x_i}{x_i}, the unit of its closest prototype (for the
#' training data, its unit in the map), \eqn{m_j}{m_j} the prototype of
#' unit `j` and \eqn{h_{cj}}{h_cj} the influence of unit `j` on unit `c` at
#' the given radius, computed with the neighbourhood kernel and the
#' normalisation of the map (see the section "Neighbourhood kernels" of
#' [som_model()]). The energy of [som_energy()] (Heskes, 1999) replaces the
#' best matching unit by the unit that minimises the sum: the distortion is
#' never smaller than the energy, and equals it when the best matching unit
#' of each observation minimises its sum, as at radius 0 with the
#' `"linear"` and `"zero_one"` kernels, where both are the quantisation
#' error.
#'
#' The cell of a unit \eqn{c}{c} holds the observations of which it is the
#' best matching unit. With \eqn{W_c}{W_c} their total weight,
#' \eqn{\bar{x}_c}{xbar_c} their weighted mean, \eqn{H_c = \sum_j
#' h_{cj}}{H_c = sum_j h_cj} the sum of the influences on the unit and
#' \eqn{\bar{m}_c = \sum_j h_{cj} m_j / H_c}{mbar_c = sum_j h_cj m_j / H_c}
#' the mean of the prototypes weighted by these influences, the
#' contribution of the cell to the distortion is the sum of
#'
#' - the local data variance, \eqn{H_c \sum_i w_i \|x_i -
#'   \bar{x}_c\|^2}{H_c sum_i w_i ||x_i - xbar_c||^2}, the spread of the
#'   observations of the cell around their mean: the quantisation of the
#'   data, whatever the organisation of the map;
#' - the neighbourhood variance, \eqn{W_c \sum_j h_{cj} \|m_j -
#'   \bar{m}_c\|^2}{W_c sum_j h_cj ||m_j - mbar_c||^2}, the spread of the
#'   prototypes in the neighbourhood of the unit: the cost of the
#'   organisation, which grows when neighbouring units have distant
#'   prototypes, and with the radius;
#' - the neighbourhood bias, \eqn{W_c H_c \|\bar{x}_c - \bar{m}_c\|^2}{W_c
#'   H_c ||xbar_c - mbar_c||^2}, the distance between the mean of the
#'   observations of the cell and the weighted mean of the prototypes of
#'   its neighbourhood.
#'
#' The sum \eqn{H_c}{H_c} weights the local data variance and the bias of
#' the cell. With unnormalised influences (`normalised = FALSE` in
#' [som_model()], the default with the single assignment rule), it is
#' smaller for the units of the border of the grid, which have fewer
#' neighbours: their cells count less than those of the centre, a border
#' effect that Vesanto et al. observe on these two terms. With normalised
#' influences (`normalised = TRUE`), \eqn{H_c = 1}{H_c = 1}: all the cells
#' count the same, and the local data variance is the sum of squares within
#' the cells, a quantisation error measured from the means of the cells
#' rather than from their prototypes. The normalisation is part of the
#' specification of the map, given to [som_model()] before the training.
#'
#' The terms depend on the neighbourhood kernel, on its normalisation and on
#' the radius: the decompositions of two maps are comparable when these are
#' the same, which `glance()` reports.
#'
#' The identity is exact: it applies twice the decomposition of a sum of
#' squares into a variance and a squared bias. As in [som_energy()], the
#' contributions are divided by the total weight of the observations, so
#' that the distortion is the sum of the three terms over the units. With
#' missing values, the terms are computed variable by variable on the
#' observed values, as the distances skip the missing ones, and their sum
#' is still the distortion.
#'
#' For relational and kernel maps, the terms are computed from the
#' coefficients of the prototypes, with the squared dissimilarities or the
#' kernel between the training observations: the map must keep its data
#' (`keep_data = TRUE` in [fit()]), and new data are not supported, as they
#' do not give the dissimilarities between the new observations. When the
#' dissimilarities are not Euclidean (or the kernel not positive
#' semi-definite), the terms can be negative, and their sum differs from
#' the distortion, which replaces the negative squared distances by zero.
#'
#' @inheritParams som_energy
#' @returns An object of class `"som_distortion_decomposition"`, a list with
#'   components:
#'   - `units`: a data frame with one row per unit and columns `unit`,
#'     `weight` (the share of the total weight of the observations in the
#'     cell of the unit), `local_variance`, `neighbourhood_variance`,
#'     `neighbourhood_bias` and `distortion` (the contribution of the cell
#'     to the distortion), the last four divided by the total weight;
#'   - `radius`: the radius of the neighbourhood;
#'   - `neighbourhood`: the neighbourhood kernel of the map;
#'   - `normalised`: whether its influences are normalised;
#'   - `grid`: the prior structure of the map.
#'
#'   `glance()` gives the radius, the kernel, its normalisation and the
#'   totals of the distortion and of its terms (one row), `tidy()` the
#'   units; [autoplot()][autoplot.som_distortion_decomposition()] draws the
#'   terms on the map.
#' @references Vesanto, J., Sulkava, M. and Hollmén, J. (2003) On the
#'   decomposition of the self-organizing map distortion measure, in:
#'   *Proceedings of the Workshop on Self-Organizing Maps (WSOM'03)*,
#'   Hibikino, Kitakyushu, Japan, pp. 11--16.
#'
#'   Heskes, T. (1999) Energy functions for self-organizing maps, in: E. Oja
#'   and S. Kaski (eds.), *Kohonen Maps*, Elsevier, pp. 303--315.
#' @family quality measures
#' @examples
#' X <- scale(na.omit(countries[, 8:26]))
#' model <- som_model(som_grid(8, 6, topology = "hexagonal"),
#'   normalised = TRUE, min_radius = 1
#' )
#' map <- fit(model, X)
#' decomposition <- distortion_decomposition(map)
#' decomposition
#' glance(decomposition)
#' head(tidy(decomposition))
#'
#' # the distortion is never smaller than the energy
#' som_energy(map)
#'
#' # the cost of the organisation grows with the radius
#' do.call(rbind, lapply(c(0, 1, 2, 3), function(radius) {
#'   glance(distortion_decomposition(map, radius = radius))
#' }))
#' @export
distortion_decomposition <- function(object, new_data = NULL, weights = NULL,
                                     radius = NULL, ...) {
  UseMethod("distortion_decomposition")
}

#' @export
distortion_decomposition.som_fit <- function(object, new_data = NULL,
                                             weights = NULL, radius = NULL,
                                             ...) {
  call <- rlang::current_env()
  radius <- energy_radius(object, radius)
  what <- "The decomposition of the distortion"
  coefficients <- inherits(object, c("som_relational", "som_kernel"))
  if (coefficients) {
    if (!is.null(new_data)) {
      cli::cli_abort(
        c("{what} of a {som_type(object)} map does not support new data",
          "x" = "The dissimilarities between the new observations are not
          given.",
          "i" = "Decompose the distortion of the training data."
        ),
        class = "yasomi_error_unsupported", call = call
      )
    }
    if (is.null(object$data)) {
      abort_missing_data(what,
        hint = "Fit the map with {.code keep_data = TRUE}.", call = call
      )
    }
  }
  if (is.null(new_data)) {
    weights <- measure_weights(object, weights, NULL)
  }
  distances <- observation_distances(object, new_data, ...,
    what = what, call = call
  )
  if (!is.null(new_data)) {
    weights <- measure_weights(object, weights, new_data, nrow(distances))
  }
  if (is.null(weights)) {
    weights <- rep(1, nrow(distances))
  }
  ## the best matching units, from the distances: those of the map for the
  ## training data, but training_quality() changes the prototypes only
  cells <- max.col(-distances, ties.method = "first")
  influences <- energy_influences(object$model, radius)
  local <- energy_sums(distances, influences)[cbind(seq_along(cells), cells)]
  terms <- if (coefficients) {
    coefficient_distortion_terms(object, distances, weights, cells, influences)
  } else if (inherits(object, "som_korresp")) {
    korresp_distortion_terms(object, weights, cells, influences)
  } else {
    data <- if (is.null(new_data)) {
      object$data
    } else {
      prepare_new_vectors(object, new_data, arg = "new_data", call = call)
    }
    vector_distortion_terms(
      data, object$prototypes, weights, cells, influences
    )
  }
  size <- object$model$grid$size
  total <- sum(weights)
  units <- data.frame(
    unit = seq_len(size),
    weight = weighted_counts(cells, weights, size) / total,
    terms / total,
    distortion = weighted_counts(cells, weights * local, size) / total
  )
  structure(
    list(
      units = units, radius = radius,
      neighbourhood = object$model$neighbourhood,
      normalised = object$model$normalised, grid = object$model$grid
    ),
    class = "som_distortion_decomposition"
  )
}

#' Terms of the distortion of vector data
#'
#' Computed variable by variable over the observed values, so that the
#' identity holds with missing values.
#'
#' @param data the observations, a matrix (possibly with missing values).
#' @param prototypes the prototypes, a matrix.
#' @param weights the weights of the observations.
#' @param cells the best matching unit of each observation.
#' @param influences the influences between the units.
#' @returns A matrix with one row per unit and columns `local_variance`,
#'   `neighbourhood_variance` and `neighbourhood_bias`, the weighted sums
#'   over the observations of the cell (not divided by the total weight).
#' @noRd
vector_distortion_terms <- function(data, prototypes, weights, cells,
                                    influences) {
  size <- nrow(prototypes)
  ## the terms do not depend on the origin: centring reduces the
  ## cancellations of the neighbourhood variance
  origin <- colMeans(prototypes)
  data <- sweep(as.matrix(data), 2, origin)
  prototypes <- sweep(prototypes, 2, origin)
  observed <- !is.na(data)
  data[!observed] <- 0
  totals <- weighted_unit_sums(observed, cells, weights, size)
  means <- weighted_unit_sums(data, cells, weights, size) / totals
  means[totals == 0] <- 0
  residuals <- data - means[cells, , drop = FALSE]
  residuals[!observed] <- 0
  spread <- rowSums(influences)
  centres <- (influences %*% prototypes) / spread
  dispersion <- pmax(influences %*% prototypes^2 - spread * centres^2, 0)
  cbind(
    local_variance = spread *
      rowSums(weighted_unit_sums(residuals^2, cells, weights, size)),
    neighbourhood_variance = rowSums(totals * dispersion),
    neighbourhood_bias = spread * rowSums(totals * (means - centres)^2)
  )
}

#' Terms of the distortion of a map of a contingency table
#'
#' The rows and the columns are compared with the prototypes on their own
#' parts (see `korresp_distances()`): the terms are computed on each part
#' for its observations, then added.
#'
#' @param object a map fitted to a contingency table.
#' @inheritParams vector_distortion_terms
#' @returns The matrix of `vector_distortion_terms()`.
#' @noRd
korresp_distortion_terms <- function(object, weights, cells, influences) {
  parts <- korresp_parts(object$korresp$rows, object$korresp$columns)
  part_terms <- function(obs, part) {
    vector_distortion_terms(
      object$data[obs, part, drop = FALSE],
      object$prototypes[, part, drop = FALSE],
      weights[obs], cells[obs], influences
    )
  }
  part_terms(parts$row_obs, parts$row_part) +
    part_terms(parts$column_obs, parts$column_part)
}

#' Terms of the distortion of a relational or kernel map
#'
#' A prototype is a combination of the training observations with the
#' coefficients `alpha`; the inner products of such combinations are given
#' by `G`, the kernel, or minus half the squared dissimilarities for
#' combinations whose coefficients sum to one (relational maps). The local
#' data variance comes from the squared distances between the observations
#' of each cell, the neighbourhood variance from the squared distances
#' between the prototypes, and the bias from the rest of the distortion of
#' the cell (an exact identity, which needs no cancellation of norms).
#'
#' @param object a relational or kernel map, with its training data.
#' @param distances the squared distances between the observations and the
#'   prototypes, unchanged (see `observation_distances()`).
#' @inheritParams vector_distortion_terms
#' @returns The matrix of `vector_distortion_terms()`.
#' @noRd
coefficient_distortion_terms <- function(object, distances, weights, cells,
                                         influences) {
  size <- object$model$grid$size
  alpha <- object$prototypes
  if (inherits(object, "som_relational")) {
    squared <- as.matrix(object$data^2, diag = 0)
    products <- -0.5 * alpha %*% object$cache$Dalpha
  } else {
    gram <- unclass(object$data)
    norms <- diag(gram)
    squared <- outer(norms, norms, "+") - 2 * gram
    products <- alpha %*% object$cache$Kp
  }
  products <- (products + t(products)) / 2
  prototype_norms <- diag(products)
  between <- outer(prototype_norms, prototype_norms, "+") - 2 * products
  spread <- rowSums(influences)
  ## sum_j h_cj ||m_j - mbar_c||^2 = sum_jk h_cj h_ck ||m_j - m_k||^2 / 2H_c
  dispersion <- rowSums((influences %*% between) * influences) / (2 * spread)
  ## sum over the pairs of observations of each cell
  by_cell <- rowsum(squared * weights, cells)
  pairs <- by_cell[cbind(match(cells, rownames(by_cell)), seq_along(cells))]
  cell_weights <- weighted_counts(cells, weights, size)
  within <- weighted_counts(cells, weights * pairs, size) /
    (2 * pmax(cell_weights, .Machine$double.xmin))
  ## the distortion of each cell without replacing negative distances
  local <- rowSums(distances * influences[cells, , drop = FALSE])
  distortion <- weighted_counts(cells, weights * local, size)
  cbind(
    local_variance = spread * within,
    neighbourhood_variance = cell_weights * dispersion,
    neighbourhood_bias = distortion - cell_weights * dispersion -
      spread * within
  )
}

#' Totals of the decomposition of the distortion
#'
#' @param x an object of class `"som_distortion_decomposition"`.
#' @returns A named vector: the distortion and its three terms.
#' @noRd
distortion_totals <- function(x) {
  colSums(x$units[c(
    "distortion", "local_variance", "neighbourhood_variance",
    "neighbourhood_bias"
  )])
}

#' @rdname distortion_decomposition
#' @param x an object of class `"som_distortion_decomposition"`.
#' @export
format.som_distortion_decomposition <- function(x, ...) {
  rlang::check_dots_empty()
  totals <- distortion_totals(x)
  four_digits <- function(value) format(value, digits = 4)
  shares <- function(term) {
    paste0(
      four_digits(totals[[term]]), " (",
      format_percent(totals[[term]] / totals[["distortion"]]), ")"
    )
  }
  # nolint start: object_usage_linter. Used in cli messages.
  normalisation <- if (x$normalised) "normalised" else "not normalised"
  distortion <- four_digits(totals[["distortion"]])
  local <- shares("local_variance")
  neighbourhood <- shares("neighbourhood_variance")
  bias <- shares("neighbourhood_bias")
  # nolint end
  cli::cli_format_method({
    cli::cli_h2("Decomposition of the distortion of a self-organising map")
    cli::cli_bullets(c(
      "*" = "{x$grid$size} unit{?s}, radius {x$radius}.",
      "*" = "Neighbourhood: {x$neighbourhood} kernel, {normalisation}.",
      "*" = "Distortion: {distortion}.",
      "*" = "Local data variance (quantisation): {local}.",
      "*" = "Neighbourhood variance (organisation): {neighbourhood}.",
      "*" = "Neighbourhood bias: {bias}."
    ))
  })
}

#' @rdname distortion_decomposition
#' @export
print.som_distortion_decomposition <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' @rdname distortion_decomposition
#' @export
glance.som_distortion_decomposition <- function(x, ...) {
  rlang::check_dots_empty()
  data.frame(
    radius = x$radius, neighbourhood = x$neighbourhood,
    normalised = x$normalised, as.list(distortion_totals(x))
  )
}

#' @rdname distortion_decomposition
#' @export
tidy.som_distortion_decomposition <- function(x, ...) {
  rlang::check_dots_empty()
  x$units
}

#' Plot the decomposition of the distortion of a self-organising map
#'
#' `autoplot()` draws the three terms of the distortion of a map (see
#' [distortion_decomposition()]) on its prior structure, one panel per term,
#' each cell coloured by the contribution of its unit: the local data
#' variance shows where the map quantises the data coarsely, the
#' neighbourhood variance where it pays for its organisation. `fortify()`
#' gives the data drawn by `autoplot()`.
#'
#' @param object,model an object of class
#'   `"som_distortion_decomposition"` (see [distortion_decomposition()]).
#' @param data not used (an argument of the generic).
#' @param common_scale whether the panels share the scale of the
#'   contributions (default), which compares the terms; with `FALSE`, the
#'   contributions are rescaled to \[0, 1\] term by term, which shows the
#'   pattern of each term.
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns the
#'   data frame of [grid_cells()] repeated for each term, with columns
#'   `term` (`"local variance"`, `"neighbourhood variance"` or
#'   `"neighbourhood bias"`, a factor), `value` (the contribution of the
#'   unit) and `relative` (the contribution rescaled to \[0, 1\] term by
#'   term).
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' X <- scale(na.omit(countries[, 8:26]))
#' model <- som_model(som_grid(8, 6, topology = "hexagonal"),
#'   normalised = TRUE, min_radius = 1
#' )
#' map <- fit(model, X)
#' autoplot(distortion_decomposition(map))
#' autoplot(distortion_decomposition(map), common_scale = FALSE)
#' @exportS3Method ggplot2::autoplot
autoplot.som_distortion_decomposition <- function(object,
                                                  common_scale = TRUE, ...) {
  rlang::check_dots_empty()
  check_flag(common_scale)
  distortion_display(object, common_scale)$draw()
}

#' @rdname autoplot.som_distortion_decomposition
#' @exportS3Method ggplot2::fortify
fortify.som_distortion_decomposition <- function(model, data, ...) {
  rlang::check_dots_empty()
  distortion_display(model, TRUE)$data
}

#' Display of the decomposition of the distortion of a map
#'
#' @param x an object of class `"som_distortion_decomposition"`.
#' @param common_scale whether the panels share the scale of the values.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
distortion_display <- function(x, common_scale) {
  labels <- c(
    local_variance = "local variance",
    neighbourhood_variance = "neighbourhood variance",
    neighbourhood_bias = "neighbourhood bias"
  )
  cells <- grid_cells(x$grid)
  pieces <- lapply(names(labels), function(term) {
    value <- x$units[[term]]
    data.frame(cells,
      term = labels[[term]],
      value = value[cells$unit],
      relative = rescale_unit(value)[cells$unit]
    )
  })
  data <- do.call(rbind, pieces)
  data$term <- factor(data$term, levels = unname(labels))
  draw <- function() {
    if (common_scale) {
      aesthetic <- ggplot2::aes(fill = .data$value)
      scale <- ggplot2::scale_fill_viridis_c("contribution")
    } else {
      aesthetic <- ggplot2::aes(fill = .data$relative)
      scale <- ggplot2::scale_fill_viridis_c("contribution",
        limits = c(0, 1), breaks = c(0, 1), labels = c("min", "max")
      )
    }
    ggplot2::ggplot(data, ggplot2::aes(.data$x, .data$y,
      group = .data$unit
    )) +
      ggplot2::geom_polygon(aesthetic) +
      ggplot2::facet_wrap(ggplot2::vars(.data$term)) +
      scale +
      map_layers()
  }
  list(data = data, draw = draw)
}
