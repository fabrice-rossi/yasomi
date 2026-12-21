#' Co-ranking of the data and of a self-organising map or a projection
#'
#' `co_ranking()` compares the neighbourhoods of the points in the data
#' space and on a fitted self-organising map, seen as a projection of the
#' data onto the prior structure, by the co-ranking matrix of Lee and
#' Verleysen (2009, 2010): the points are the observations placed at their
#' units, or the prototypes. Its curves measure how well the map preserves
#' the neighbourhoods of `K` points, for all `K`. It measures any other
#' projection of the observations the same way, from their coordinates.
#'
#' Let \eqn{\rho_{ij}}{rho_ij} be the rank of the point \eqn{j} among the
#' neighbours of the point \eqn{i} in the data space, and \eqn{r_{ij}}{r_ij}
#' its rank on the map, from 1 to \eqn{N - 1} for \eqn{N} points. The
#' co-ranking matrix \eqn{Q}{Q} counts the pairs of points by their two
#' ranks: \eqn{Q_{kl}}{Q_kl} is the number of pairs \eqn{(i, j)} with
#' \eqn{\rho_{ij} = k}{rho_ij = k} and \eqn{r_{ij} = l}{r_ij = l}. A pair
#' brought closer by the map (\eqn{r_{ij} < \rho_{ij}}{r_ij < rho_ij}) is an
#' *intrusion*, below the diagonal of \eqn{Q}{Q}; a pair taken apart
#' (\eqn{r_{ij} > \rho_{ij}}{r_ij > rho_ij}) is an *extrusion*, above it.
#' For each size \eqn{K} of the neighbourhoods:
#'
#' - \eqn{Q_{NX}(K)}{Q_NX(K)} is the mean proportion of the \eqn{K} nearest
#'   neighbours of a point in the data space that are among its \eqn{K}
#'   nearest neighbours on the map: the sum of the first \eqn{K} rows and
#'   columns of \eqn{Q}{Q} divided by \eqn{KN};
#' - \eqn{LCMC(K) = Q_{NX}(K) - K / (N - 1)}{LCMC(K) = Q_NX(K) - K / (N -
#'   1)} subtracts the mean overlap of a random projection: it is the local
#'   continuity meta-criterion of Chen and Buja (2009);
#' - \eqn{R_{NX}(K) = ((N - 1) Q_{NX}(K) - K) / (N - 1 - K)}{R_NX(K) = ((N -
#'   1) Q_NX(K) - K) / (N - 1 - K)} rescales it, from 0 for a random
#'   projection to 1 for a perfect one (Lee, Peluffo-Ordóñez and Verleysen,
#'   2015), for \eqn{K < N - 1}{K < N - 1};
#' - \eqn{B_{NX}(K)}{B_NX(K)} is the number of extrusions minus the number
#'   of intrusions among the pairs of the first \eqn{K} rows and columns,
#'   divided by \eqn{KN}: positive when the map brings together points far
#'   apart in the data (it is folded or crushes the data), whose intrusions
#'   into the neighbourhoods push the close points down the ranks, negative
#'   when it takes apart close points (it tears the data).
#'
#' The ranks in the data space come from the distances between the
#' observations (the Euclidean distances for vector data, the
#' dissimilarities for a relational map, the distances in the feature space
#' for a kernel map) or from the distances between the prototypes
#' ([prototype_distances()]); their ties are broken by the order of the
#' points, as in Lee and Verleysen (2009). The ranks on the map come from
#' the distances between the units in the prior structure, which have many
#' ties: the observations of a unit are at the same place, and so are the
#' units at the same distance of a unit. The curves are their expected
#' values when these ties are broken at random, all the orders being
#' equally likely. They are computed exactly (the curves are linear in
#' \eqn{Q}{Q}); `keep_matrix = TRUE` keeps the expected co-ranking matrix.
#' The trustworthiness and the continuity of [trustworthiness()] are
#' weighted sums of the blocks of the same matrix outside the first \eqn{K}
#' rows and columns.
#'
#' With `level = "observations"`, the neighbours of an observation in its
#' own unit tie on the map: \eqn{R_{NX}(K)}{R_NX(K)} for small \eqn{K}
#' mostly measures whether the neighbours of an observation in the data
#' share its unit, that is the quantisation of the data, and for large
#' \eqn{K} the organisation of the map. With `level = "prototypes"`, the
#' curves assess the organisation of the prototypes alone, all the units
#' counting, those without observations included.
#'
#' With `new_data`, the points are new observations, placed at their best
#' matching units (see [predict()][predict.som_numeric()]), and their
#' neighbours are the training observations, which the map must have kept
#' (except a relational map, given the dissimilarities between the training
#' and the new observations): the curves measure how well the map places
#' new data among its training data, as the out-of-sample errors of
#' [quantisation_error()]. Each new observation ranks the \eqn{N}{N}
#' training observations, from 1 to \eqn{N}{N}: the formulas above hold with
#' \eqn{N}{N} candidate neighbours instead of \eqn{N - 1}{N - 1}, and the
#' number of new observations instead of \eqn{N}{N} in
#' \eqn{Q_{NX}(K)}{Q_NX(K)} and \eqn{B_{NX}(K)}{B_NX(K)}. The missing values
#' of new vectors are completed by the prototypes of their units, as those
#' of the training observations.
#'
#' Any projection of the observations is measured the same way, so that a
#' map and the projections it is compared with get the same measures. The
#' projection can be made by a principal component analysis,
#' multidimensional scaling, t-SNE, UMAP or another map. `object` gives the
#' coordinates of the observations in the projection, or their distances
#' there, and `data` the observations. The ranks in the data space come
#' from the distances between the observations of `data` (Euclidean
#' distances, dissimilarities or distances in the feature space of a
#' kernel), with their ties broken by the order of the observations, and
#' the ranks in the projection from the Euclidean distances between their
#' coordinates, with their ties, rare in a continuous projection, handled
#' as those of a map. To compare a projection with a map, give the data the
#' map was fitted to, as the map sees them (scaled, with
#' `som_model(scaling = )`). A projection has no level, and no new data:
#' most projections have no model that places new points.
#'
#' The curves are summarised (see [glance.som_co_ranking()]) by the area
#' under \eqn{R_{NX}(K)}{R_NX(K)} against \eqn{\log K}{log K}, the mean of
#' \eqn{R_{NX}(K)}{R_NX(K)} with weights \eqn{1/K}{1/K}, which favours the
#' small neighbourhoods (Lee, Peluffo-Ordóñez and Verleysen, 2015), by
#' \eqn{K_{max}}{K_max}, the size of the neighbourhoods where the
#' \eqn{LCMC}{LCMC} is the largest, where the map does best compared with a
#' random projection (Lee and Verleysen, 2010), and by the mean of
#' \eqn{B_{NX}(K)}{B_NX(K)}. The weights of the observations are not used.
#' The distances between all the pairs of points are computed: their
#' matrices take \eqn{8 N^2}{8 N^2} bytes each.
#'
#' @param object a fitted map, an object of class `"som_fit"` (see [fit()]),
#'   which must have kept its training data (`keep_data = TRUE`, the
#'   default) with `level = "observations"`; or a projection of the
#'   observations of `data`, in the same order: their coordinates, a numeric
#'   matrix or data frame with one row per observation (or a numeric
#'   vector), or a `"dist"` object of their distances in the projection.
#' @param data for a projection, the observations: a numeric matrix or data
#'   frame, a `"dist"` object of their dissimilarities or a kernel matrix
#'   (see [as_kernel_matrix()]), without missing values.
#' @param level for a fitted map, the points whose neighbourhoods are
#'   compared, `"observations"` (default), the training observations placed
#'   at their units, or `"prototypes"`, the prototypes placed at their
#'   units.
#' @param keep_matrix whether to keep the expected co-ranking matrix, of
#'   size \eqn{(N - 1)^2}{(N - 1)^2} (\eqn{N^2}{N^2} with `new_data`;
#'   `FALSE` by default: the curves are computed without it).
#' @param new_data for a fitted map, optional new observations, represented
#'   as for [predict()][predict.som_numeric()], whose neighbourhoods among
#'   the training observations are compared (see Details), with `level =
#'   "observations"`.
#' @param ... for a fitted map, `new_data_norms` for a kernel map with
#'   `new_data` (see [predict()][predict.som_numeric()]), nothing otherwise;
#'   nothing for a projection.
#' @returns An object of class `"som_co_ranking"`, a list with components:
#'   - `curves`: a data frame with columns `k`, from 1 to the number of
#'     candidate neighbours (\eqn{N - 1}, or \eqn{N} with `new_data`),
#'     `q_nx`, `lcmc`, `b_nx` and `r_nx` (`NA` for the largest `k`);
#'   - `level` (`"new observations"` with `new_data`, `"observations"` for
#'     a projection) and `size`, the number of points (of new observations
#'     with `new_data`);
#'   - `projection`: whether the points were placed by a projection rather
#'     than by a map;
#'   - `matrix`: the expected co-ranking matrix, its rows indexed by the ranks
#'     in the data space and its columns by the ranks on the map, or `NULL`.
#'
#'   [tidy()] gives the curves, [glance()] their summaries, `autoplot()`
#'   ([autoplot.som_co_ranking()]) displays them or the matrix.
#' @references Chen, L. and Buja, A. (2009) Local multidimensional scaling
#'   for nonlinear dimension reduction, graph drawing, and proximity
#'   analysis, *Journal of the American Statistical Association*,
#'   104(485), 209--219.
#'
#'   Lee, J. A. and Verleysen, M. (2009) Quality assessment of
#'   dimensionality reduction: rank-based criteria, *Neurocomputing*,
#'   72(7--9), 1431--1443.
#'
#'   Lee, J. A. and Verleysen, M. (2010) Scale-independent quality criteria
#'   for dimensionality reduction, *Pattern Recognition Letters*, 31,
#'   2248--2257.
#'
#'   Lee, J. A., Peluffo-Ordóñez, D. H. and Verleysen, M. (2015) Multi-scale
#'   similarities in stochastic neighbour embedding: reducing dimensionality
#'   while preserving both local and global structure, *Neurocomputing*,
#'   169, 246--261.
#' @family topology preservation measures
#' @examples
#' X <- scale(na.omit(countries[, 8:26]))
#' grid <- som_grid(8, 6, topology = "hexagonal")
#' map <- fit(som_model(grid, min_radius = 1), X)
#' ranks <- co_ranking(map)
#' ranks
#' head(tidy(ranks))
#'
#' # the organisation of the prototypes alone
#' glance(co_ranking(map, level = "prototypes"))
#'
#' # new observations, among the training ones
#' train <- seq(1, nrow(X), by = 2)
#' half <- fit(som_model(grid, min_radius = 1), X[train, ])
#' glance(co_ranking(half, new_data = X[-train, ]))
#'
#' # the prototypes of a map trained with a final radius of 0 are less
#' # organised
#' glance(co_ranking(fit(som_model(grid), X), level = "prototypes"))
#'
#' # the map against the first two principal components
#' components <- prcomp(X)$x[, 1:2]
#' rbind(map = glance(ranks), pca = glance(co_ranking(components, X)))
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' ggplot2::autoplot(ranks)
#'
#' # the curves of both
#' curves <- rbind(
#'   cbind(tidy(ranks), projection = "map"),
#'   cbind(tidy(co_ranking(components, X)), projection = "PCA")
#' )
#' ggplot2::ggplot(curves, ggplot2::aes(k, r_nx, colour = projection)) +
#'   ggplot2::geom_line(na.rm = TRUE) +
#'   ggplot2::scale_x_log10()
#' @export
co_ranking <- function(object, ...) {
  UseMethod("co_ranking")
}

#' @rdname co_ranking
#' @export
co_ranking.som_fit <- function(object,
                               level = c("observations", "prototypes"),
                               keep_matrix = FALSE, new_data = NULL, ...) {
  level <- match.arg(level)
  check_flag(keep_matrix)
  distances <- topology_distances(object, level, "co_ranking", 3,
    new_data = new_data, ...
  )
  if (!is.null(new_data)) {
    level <- "new observations"
  }
  new_co_ranking(distances, level, keep_matrix, projection = FALSE)
}

#' @rdname co_ranking
#' @export
co_ranking.default <- function(object, data, keep_matrix = FALSE, ...) {
  check_projected(object)
  rlang::check_required(data)
  rlang::check_dots_empty()
  check_flag(keep_matrix)
  distances <- projection_distances(object, data, "co_ranking", 3)
  new_co_ranking(distances, "observations", keep_matrix, projection = TRUE)
}

#' Co-ranking of the points of a topology measure
#'
#' @param distances the list returned by `topology_distances()` or
#'   `projection_distances()`.
#' @param level the points, `"observations"`, `"prototypes"` or `"new
#'   observations"`.
#' @param keep_matrix whether to keep the expected co-ranking matrix.
#' @param projection whether the points were placed by a projection.
#' @returns An object of class `"som_co_ranking"` (see `co_ranking()`).
#' @noRd
new_co_ranking <- function(distances, level, keep_matrix, projection) {
  n <- nrow(distances$input)
  sums <- co_ranking_sums(distances, keep_matrix)
  ## the number of candidate neighbours of each point
  candidates <- ncol(distances$input) - distances$self
  k <- seq_len(candidates)
  q_nx <- sums$inside / (k * n)
  r_nx <- (candidates * q_nx - k) / (candidates - k)
  r_nx[candidates] <- NA_real_
  structure(
    list(
      curves = data.frame(
        k = k, q_nx = q_nx, lcmc = q_nx - k / candidates,
        b_nx = (sums$extrusions - sums$intrusions) / (k * n), r_nx = r_nx
      ),
      level = level, size = n, projection = projection,
      matrix = sums$matrix
    ),
    class = "som_co_ranking"
  )
}

#' Expected sums of the blocks of the co-ranking matrix
#'
#' The ties of the distances on the map are broken at random, all the
#' orders being equally likely: the rank on the map of a point tied with
#' `m - 1` others behind `a` strictly closer points is uniform over `a + 1,
#' ..., a + m`. The sums over the first `K` rows and columns are
#' accumulated for all `K` at once, by their increments in `K`.
#'
#' @param distances the list returned by `topology_distances()`: the
#'   distances in the data space and on the map between the points and their
#'   candidate neighbours. The ties of the distances in the data space are
#'   broken by the order of the candidates.
#' @param keep_matrix whether to compute the expected co-ranking matrix.
#' @returns A list with the expected sums of the first `K` rows and columns
#'   (`inside`), of its mild intrusions, below the diagonal (`intrusions`),
#'   and of its mild extrusions, above it (`extrusions`), and the expected
#'   matrix (`matrix`, or `NULL`). The sums are given for `K` from 1 to the
#'   number of candidates of a point (`N - 1` for `N` points without new
#'   data).
#' @noRd
co_ranking_sums <- function(distances, keep_matrix = FALSE) {
  input <- distances$input
  output <- distances$output
  n <- nrow(input)
  m <- ncol(input) - distances$self
  ## the inside sums jump when K reaches the rank in the data, then grow
  ## by 1 / tied while K runs through the possible ranks on the map
  jumps <- double(m)
  slopes <- double(m + 1L)
  diagonal <- double(m)
  intrusions <- double(m)
  expected <- if (keep_matrix) matrix(0, m, m + 1L) else NULL
  for (i in seq_len(n)) {
    others <- topology_candidates(distances, i)
    rho <- rank(input[i, others], ties.method = "first")
    r <- plain_ranks(output[i, others])
    if (!is.null(r)) {
      ## no ties on the map, as in most projections: each pair adds 0 or 1
      ## to the same sums as below, without the expectations over the ties
      jumps <- jumps + tabulate(rho[rho >= r], m)
      rising <- rho < r
      slopes <- slopes + tabulate(r[rising], m + 1L) -
        tabulate(r[rising] + 1L, m + 1L)
      diagonal <- diagonal + tabulate(rho[rho == r], m)
      intrusions <- intrusions + tabulate(rho[rho > r], m)
      if (keep_matrix) {
        expected[cbind(rho, r)] <- expected[cbind(rho, r)] + 1
        expected[cbind(rho, r + 1L)] <- expected[cbind(rho, r + 1L)] - 1
      }
      next
    }
    ties <- map_ties(output[i, others])
    before <- ties$closer
    tied <- ties$tied
    jumps[rho] <- jumps[rho] + pmin(pmax((rho - before) / tied, 0), 1)
    from <- pmax(rho, before) + 1
    to <- before + tied
    rising <- from <= to
    slopes <- slopes + bin_sums(from[rising], 1 / tied[rising], m + 1L) -
      bin_sums(to[rising] + 1, 1 / tied[rising], m + 1L)
    on_diagonal <- rho > before & rho <= before + tied
    diagonal[rho] <- diagonal[rho] + on_diagonal / tied
    intrusions[rho] <- intrusions[rho] +
      pmin(pmax((rho - 1 - before) / tied, 0), 1)
    if (keep_matrix) {
      first <- cbind(rho, before + 1)
      last <- cbind(rho, before + tied + 1)
      expected[first] <- expected[first] + 1 / tied
      expected[last] <- expected[last] - 1 / tied
    }
  }
  inside <- cumsum(jumps + cumsum(slopes)[seq_len(m)])
  intrusions <- cumsum(intrusions)
  if (keep_matrix) {
    expected <- t(apply(expected, 1, cumsum))[, seq_len(m), drop = FALSE]
  }
  list(
    inside = inside, intrusions = intrusions,
    extrusions = inside - cumsum(diagonal) - intrusions, matrix = expected
  )
}

#' Ranks of the distances on the map, when they have no ties
#'
#' @param output the distances of the other points to a point on the map.
#' @returns The ranks of the distances, or `NULL` when two of them tie (or
#'   one is not a number).
#' @noRd
plain_ranks <- function(output) {
  o <- order(output)
  n <- length(output)
  sorted <- output[o]
  if (!isTRUE(all(sorted[-1L] > sorted[-n]))) {
    return(NULL)
  }
  ranks <- integer(n)
  ranks[o] <- seq_len(n)
  ranks
}

#' Ties of the distances on the map
#'
#' @param output the distances of the other points to a point on the map.
#' @returns A list with `closer`, the number of points strictly closer than
#'   each point, and `tied`, the number of points at its distance (itself
#'   included).
#' @noRd
map_ties <- function(output) {
  values <- unique(output)
  position <- match(output, values)
  list(
    closer = rank(output, ties.method = "min") - 1,
    tied = tabulate(position)[position]
  )
}

#' Sums of weights by bins
#'
#' @param index the bins, whole numbers between 1 and `size`.
#' @param weights the weights.
#' @param size the number of bins.
#' @returns The vector of the sums of the weights of each bin.
#' @noRd
bin_sums <- function(index, weights, size) {
  sums <- double(size)
  if (length(index) > 0) {
    ## rowsum() orders its groups as sort(unique(index)): reading them back
    ## from its row names was the slowest part of co_ranking() (#167)
    sums[sort(unique(index))] <- rowsum(weights, index, reorder = TRUE)
  }
  sums
}

#' @export
format.som_co_ranking <- function(x, ...) {
  rlang::check_dots_empty()
  summary <- glance(x)
  # nolint start: object_usage_linter. Used in cli messages.
  points <- level_points(x$level, x$size)
  ## the neighbours of new observations are training observations
  neighbours <- if (x$level == "prototypes") "prototypes" else "observations"
  best <- level_points(neighbours, summary$k_max)
  if (x$level == "new observations") {
    points <- paste(points, "among", nrow(x$curves), "training observations")
  }
  auc <- format(summary$auc, digits = 4)
  lcmc <- format(max(x$curves$lcmc), digits = 4)
  b_nx <- format(summary$mean_b_nx, digits = 4)
  behaviour <- if (summary$mean_b_nx >= 0) "intrusive" else "extrusive"
  title <- paste(
    "Co-ranking of the data and of",
    if (isTRUE(x$projection)) "a projection" else "a self-organising map"
  )
  # nolint end
  cli::cli_format_method({
    cli::cli_h2(title)
    cli::cli_bullets(c(
      "*" = "{points}.",
      "*" = "Area under R_NX(K) against log K: {auc}.",
      "*" = "Largest LCMC: {lcmc}, for neighbourhoods of {best}.",
      "*" = "Mean B_NX(K): {b_nx} ({behaviour})."
    ))
  })
}

#' @export
print.som_co_ranking <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Tidy and glance at the co-ranking of a self-organising map
#'
#' `tidy()` gives the curves computed by [co_ranking()], `glance()` their
#' summaries.
#'
#' @param x an object of class `"som_co_ranking"` returned by
#'   [co_ranking()].
#' @param ... not used.
#' @returns `tidy()` returns the data frame of the curves, with columns `k`,
#'   `q_nx`, `lcmc`, `b_nx` and `r_nx` (see [co_ranking()]). `glance()`
#'   returns a data frame with one row and columns `level`, `size` (the
#'   number of points), `auc` (the area under \eqn{R_{NX}(K)}{R_NX(K)}
#'   against \eqn{\log K}{log K}, its mean with weights \eqn{1/K}{1/K} for
#'   \eqn{K}{K} from 1 to \eqn{N - 2}{N - 2}, or \eqn{N - 1}{N - 1} with
#'   new data), `k_max` (the size of the neighbourhoods with the largest
#'   \eqn{LCMC}{LCMC}) and `mean_b_nx` (the mean of
#'   \eqn{B_{NX}(K)}{B_NX(K)} over all the sizes).
#' @examples
#' X <- scale(na.omit(countries[, 8:26]))
#' map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
#' ranks <- co_ranking(map)
#' glance(ranks)
#' tail(tidy(ranks))
#' @export
tidy.som_co_ranking <- function(x, ...) {
  rlang::check_dots_empty()
  x$curves
}

#' @rdname tidy.som_co_ranking
#' @export
glance.som_co_ranking <- function(x, ...) {
  rlang::check_dots_empty()
  curves <- x$curves
  k <- seq_len(nrow(curves) - 1)
  data.frame(
    level = x$level, size = x$size,
    auc = sum(curves$r_nx[k] / k) / sum(1 / k),
    k_max = curves$k[which.max(curves$lcmc)],
    mean_b_nx = mean(curves$b_nx)
  )
}

#' Display the co-ranking of a self-organising map
#'
#' `autoplot()` displays the co-ranking of the data and of a
#' self-organising map computed by [co_ranking()]: with `type = "curves"`
#' (default), \eqn{R_{NX}(K)}{R_NX(K)} and \eqn{B_{NX}(K)}{B_NX(K)} against
#' the size \eqn{K} of the neighbourhoods, on a logarithmic scale, with
#' their baselines (0 for a random projection, and for a projection with as
#' many intrusions as extrusions); with `type = "matrix"`, the expected
#' co-ranking matrix, kept by `co_ranking(keep_matrix = TRUE)`, as a heat
#' map of the numbers of pairs on a logarithmic scale, the ranks in the
#' data space downwards and the ranks on the map (or in the projection)
#' rightwards: the intrusions are below the diagonal, the extrusions above
#' it. `fortify()` gives the data drawn by `autoplot()`. To draw the curves
#' of several maps or projections together, bind their [tidy()] outputs
#' (see the examples of [co_ranking()]).
#'
#' @param object,model an object of class `"som_co_ranking"` returned by
#'   [co_ranking()].
#' @param data not used (an argument of the generic).
#' @param type the display, `"curves"` (default) or `"matrix"`.
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns a data
#'   frame: with `type = "curves"`, columns `k`, `measure` (a factor) and
#'   `value`; with `type = "matrix"`, columns `data_rank`, `map_rank` and
#'   `pairs`, the expected number of pairs.
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' X <- scale(na.omit(countries[, 8:26]))
#' map <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
#' ggplot2::autoplot(co_ranking(map))
#' prototypes <- co_ranking(map, level = "prototypes", keep_matrix = TRUE)
#' ggplot2::autoplot(prototypes, type = "matrix")
#' @exportS3Method ggplot2::autoplot
autoplot.som_co_ranking <- function(object, type = c("curves", "matrix"),
                                    ...) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  co_ranking_display(object, type)$draw()
}

#' @rdname autoplot.som_co_ranking
#' @exportS3Method ggplot2::fortify
fortify.som_co_ranking <- function(model, data,
                                   type = c("curves", "matrix"), ...) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  co_ranking_display(model, type)$data
}

#' Display of the co-ranking of a map
#'
#' @param x an object of class `"som_co_ranking"`.
#' @param type `"curves"` or `"matrix"`.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
co_ranking_display <- function(x, type, call = rlang::caller_env()) {
  if (type == "matrix") {
    co_ranking_matrix_display(x, call)
  } else {
    co_ranking_curves_display(x)
  }
}

#' Display of the curves of the co-ranking of a map
#'
#' @param x an object of class `"som_co_ranking"`.
#' @returns A list with `data` and `draw`.
#' @noRd
co_ranking_curves_display <- function(x) {
  measures <- c("R_NX", "B_NX")
  curves <- x$curves[!is.na(x$curves$r_nx), ]
  data <- data.frame(
    k = rep(curves$k, times = 2),
    measure = factor(rep(measures, each = nrow(curves)), levels = measures),
    value = c(curves$r_nx, curves$b_nx)
  )
  baselines <- data.frame(
    measure = factor(measures, levels = measures), value = 0
  )
  draw <- function() {
    ggplot2::ggplot(data, ggplot2::aes(.data$k, .data$value)) +
      ggplot2::geom_hline(
        data = baselines, ggplot2::aes(yintercept = .data$value),
        linetype = "dashed", colour = "grey50"
      ) +
      ggplot2::geom_line() +
      ggplot2::facet_wrap(ggplot2::vars(.data$measure),
        ncol = 1, scales = "free_y"
      ) +
      ggplot2::scale_x_log10() +
      ggplot2::labs(x = "size of the neighbourhoods", y = NULL)
  }
  list(data = data, draw = draw)
}

#' Display of the co-ranking matrix of a map
#'
#' @param x an object of class `"som_co_ranking"`.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw`.
#' @noRd
co_ranking_matrix_display <- function(x, call) {
  if (is.null(x$matrix)) {
    cli::cli_abort(
      c("The co-ranking matrix was not kept",
        "i" = "Compute it with {.code co_ranking(keep_matrix = TRUE)}."
      ),
      call = call
    )
  }
  m <- nrow(x$matrix)
  data <- data.frame(
    data_rank = rep(seq_len(m), times = m),
    map_rank = rep(seq_len(m), each = m),
    pairs = as.vector(x$matrix)
  )
  draw <- function() {
    ggplot2::ggplot(data, ggplot2::aes(.data$map_rank, .data$data_rank,
      fill = .data$pairs
    )) +
      ggplot2::geom_raster() +
      ggplot2::scale_x_continuous(expand = c(0, 0)) +
      ggplot2::scale_y_reverse(expand = c(0, 0)) +
      ggplot2::scale_fill_viridis_c(transform = "log1p") +
      ggplot2::coord_equal() +
      ggplot2::labs(
        x = if (isTRUE(x$projection)) {
          "rank in the projection"
        } else {
          "rank on the map"
        },
        y = "rank in the data space", fill = "pairs"
      )
  }
  list(data = data, draw = draw)
}
