#' Reliability of a self-organising map
#'
#' `som_reliability()` assesses how reproducible a self-organising map is,
#' by fitting it to bootstrap samples of the data (de Bodt, Cottrell and
#' Verleysen, 2002): a reliable map keeps the observations that are close
#' on its grid together, has a stable quantisation error, and, when the
#' units are grouped into super-clusters, stable super-clusters.
#'
#' Each bootstrap sample draws `n` observations with replacement among the
#' `n` observations of `data`; the map specified by `model` is fitted to it,
#' as the numbers of times the observations are drawn multiply their
#' weights (the observations left out of the sample have a null weight,
#' which is equivalent to removing them). All the observations are then
#' assigned to the units of the map, which gives:
#'
#' - the *neighbourhood frequencies*: for each pair of observations, the
#'   proportion of the maps on which their units are at most `radius` apart
#'   on the grid (0: the same unit; 1: the same or neighbouring units).
#'   Under a random assignment to the units, this frequency would follow a
#'   binomial distribution, with the probability that two observations are
#'   neighbours by chance given by the numbers of observations of the units;
#'   the proportion of the pairs whose frequency differs from chance (a
#'   two-sided binomial test at the 5% level) measures the stability of the
#'   map as a whole, following de Bodt et al. (2002);
#' - the *stability of each observation*: the mean frequency with which the
#'   observations that are its neighbours on the map fitted to the whole
#'   data (the reference map) remain its neighbours on the bootstrap maps,
#'   1 when they always stay together;
#' - the *errors* of the bootstrap maps (`measures`): the quantisation
#'   error, which measures how well the prototypes represent the
#'   observations, and the topographic error and the error of Kaski and
#'   Lagus, which measure how well the map preserves the topology of the
#'   data (see [quantisation_error()], [topographic_error()] and
#'   [kaski_lagus_error()]), on the observations of the sample and on those
#'   left out of it (out of the bag), to compare with the errors of the
#'   reference map: a map whose errors grow out of the bag fits the
#'   particular sample rather than the data;
#' - with `clusters`, the *stability of the super-clusters* of the reference
#'   map: for each one, the mean over the bootstrap maps of its largest
#'   Jaccard similarity with their super-clusters, computed on the
#'   observations of the sample (Hennig, 2007). A super-cluster whose mean
#'   similarity is below 0.5 is dissolved, one above 0.75 is stable, as a
#'   rule of thumb.
#'
#' `glance()` summarises the results in one row, to compare maps, for
#' instance of different sizes: larger maps have smaller quantisation
#' errors, but their neighbourhoods are less stable and the gap between the
#' errors in and out of the bag grows.
#'
#' The test of the neighbourhood frequencies needs enough bootstrap samples:
#' a pair of observations that are never neighbours differs from chance only
#' when \eqn{(1 - p)^B < 0.025}{(1 - p)^B < 0.025}, for a probability
#' \eqn{p} of being neighbours by chance and \eqn{B} samples (e.g. at least
#' 57 samples when \eqn{p = 0.0625}), so that the proportion of pairs that
#' differ from chance is only comparable between maps with the same number
#' of samples. The neighbourhood frequencies form a square matrix with one
#' row and one column per observation, which limits the method to data sets
#' of a few thousand observations. The error of Kaski and Lagus needs the
#' shortest paths between all the units, whose cost grows as the cube of
#' their number: on large maps, leave it out of `measures`.
#'
#' @section k-means:
#' With a specification created by [kmeans_model()], the bootstrap measures
#' the stability of the clusters of a k-means. Two observations are then
#' neighbours when they are in the same cluster:
#'
#' - `frequency` holds, for each pair of observations, the proportion of
#'   the bootstrap clusterings that put them in the same cluster;
#' - the stability of an observation is the mean of these frequencies over
#'   the other observations of its cluster in the clustering of the whole
#'   data;
#' - the stability of each cluster is its mean Jaccard similarity with the
#'   clusters of the bootstrap clusterings, as for the super-clusters of a
#'   map (Hennig, 2007). `clusters` is not needed: it can group the
#'   clusters, as the units of a map;
#' - only the quantisation error is measured. `radius`, `measures` and
#'   `diagonals` are not used.
#'
#' Each clustering is the best of the starts of the specification (see
#' [fit()][fit.kmeans_model()]). The result has class
#' `"kmeans_reliability"` before `"som_reliability"`. Its `reference` is the
#' k-means of the whole data, and the columns `unit` of `observations` and
#' `super_cluster` of `clusters` are named `cluster`. Compare numbers of
#' clusters by the stabilities of their clusters: a cluster of stability
#' below 0.5 is not found again in the samples.
#'
#' @section Generative topographic mapping:
#' With a specification created by [gtm_model()], the observations are
#' placed at their posterior means (see [posterior_means()]), which use all
#' their responsibilities, where a self-organising map places them on
#' their units:
#'
#' - two observations are neighbours when their posterior means are at
#'   most `radius` apart in the latent space, in spacings of the latent
#'   grid (between the nearest copies along a direction that wraps, along
#'   the great circle on a sphere). By default, `radius` is a tenth of the
#'   diameter of the grid: the grid of a GTM is much finer than that of a
#'   self-organising map, and a radius of 1 would leave almost no
#'   neighbours;
#' - the probability that two observations are neighbours by chance is the
#'   proportion of the pairs of observations that are neighbours on each
#'   map, as for a self-organising map;
#' - `measures` are `"log_likelihood"`, the mean log-likelihood of the
#'   observations (see [logLik()][logLik.gtm_fit()]), and
#'   `"quantisation_error"` by default; `"topographic_error"` and
#'   `"kaski_lagus_error"` on request. A GTM whose log-likelihood falls out
#'   of the bag fits the sample rather than the data;
#' - the super-cluster of an observation is its most probable one (see
#'   [predict()][predict.som_super_cluster()]).
#'
#' The reference map gives the warnings of [fit()][fit.gtm_model()]; those
#' of the bootstrap maps are not shown. The result has class
#' `"gtm_reliability"` before `"som_reliability"`, and `glance()` gives the
#' columns `log_likelihood`, `log_likelihood_in_bag` and
#' `log_likelihood_out_of_bag` before those of the errors.
#'
#' @param model the specification of the map, created by [som_model()] or
#'   [gtm_model()] (see the section "Generative topographic mapping"), or
#'   of a k-means, created by [kmeans_model()] (see the section
#'   "k-means").
#' @param data the data, as for [fit()]: a matrix or data frame of
#'   observations (whose factors are coded as by [fit()]), a `"dist"` object
#'   or a kernel matrix.
#' @param n_boot the number of bootstrap samples.
#' @param weights optional weights of the observations, as for [fit()].
#' @param radius the largest distance on the grid between the units of two
#'   observations that are neighbours; for a GTM, between their posterior
#'   means (by default a tenth of the diameter of the grid).
#' @param clusters `NULL` (default) or a function that groups the units of a
#'   fitted map into super-clusters: it takes a fitted map and returns an
#'   object of class `"som_super_cluster"` with a cut (see [super_cluster()])
#'   or a vector with the super-cluster of each unit.
#' @param measures the errors computed on the bootstrap maps: one or more
#'   of `"quantisation_error"`, `"topographic_error"` and
#'   `"kaski_lagus_error"` (default, all of them); for a GTM, see its
#'   section.
#' @param diagonals whether the diagonal units of a rectangular grid are
#'   neighbours, for the topographic error and the error of Kaski and Lagus
#'   (see [topographic_error()]). The neighbourhood frequencies depend on
#'   `radius` only.
#' @param verbose whether to show a progress bar.
#' @param x an object of class `"som_reliability"`.
#' @param ... not used.
#' @returns `som_reliability()` returns an object of class
#'   `"som_reliability"`, a list with components
#'
#'   - `reference`: the map fitted to the whole data;
#'   - `frequency`: the square matrix of the neighbourhood frequencies of the
#'     pairs of observations;
#'   - `chance`: the probability that two observations are neighbours by
#'     chance, averaged over the bootstrap maps;
#'   - `significant`: the proportion of the pairs of observations whose
#'     neighbourhood frequency differs significantly from chance;
#'   - `observations`: a data frame with one row per observation (named as
#'     the observations of `data`, when they have unique names), with its
#'     index (`observation`), its unit on the reference map (`unit`) and its
#'     `stability` (`NA` without neighbours on the reference map);
#'   - `errors`: a data frame with one row per measure and bootstrap map
#'     and columns `boot`, `measure` (one of `measures`), `in_bag` and
#'     `out_of_bag` (the errors on the observations of the sample and on
#'     the other ones, `NA` when the sample contains all the
#'     observations);
#'   - `clusters`: with `clusters`, a data frame with one row per
#'     super-cluster of the reference map and columns `super_cluster`,
#'     `jaccard` (the mean Jaccard similarity) and `dissolved` (the
#'     proportion of the bootstrap maps on which the similarity is below
#'     0.5); `NULL` otherwise;
#'   - `jaccard`: with `clusters`, the matrix of the Jaccard similarities,
#'     one row per bootstrap map and one column per super-cluster;
#'   - `n_boot`, `radius` and `diagonals`: the arguments.
#'
#'   `glance()` returns a data frame with one row and columns `n_boot`,
#'   `radius`, `chance`, `significant`, `stability` (the mean stability of
#'   the observations), then for each measure (`quantisation_error`,
#'   `topographic_error` and `kaski_lagus_error`) its value on the
#'   reference map and its means over the bootstrap maps in and out of the
#'   bag (e.g. `quantisation_error_in_bag` and
#'   `quantisation_error_out_of_bag`), `NA` when it is not in `measures`,
#'   and `jaccard` (the mean stability of the super-clusters, `NA` without
#'   `clusters`).
#'
#'   `print()` returns `x` invisibly and `format()` a character vector.
#' @references de Bodt, E., Cottrell, M. and Verleysen, M. (2002)
#'   Statistical tools to assess the reliability of self-organizing maps,
#'   *Neural Networks*, 15(8–9), 967–978.
#'
#'   Hennig, C. (2007) Cluster-wise assessment of cluster stability,
#'   *Computational Statistics & Data Analysis*, 52(1), 258–271.
#' @seealso [autoplot()][autoplot.som_reliability()] to display the results.
#' @family quality measures
#' @examples
#' X <- scale(iris[1:4])
#' model <- som_model(som_grid(6, 5, topology = "hexagonal"))
#' reliability <- som_reliability(model, X,
#'   n_boot = 20,
#'   clusters = function(map) super_cluster(map, k = 3)
#' )
#' reliability
#' reliability$clusters
#' glance(reliability)
#'
#' # the stability of the clusters of a k-means
#' som_reliability(kmeans_model(3), X, n_boot = 20)
#'
#' # a generative topographic mapping
#' som_reliability(gtm_model(som_grid(14, 10)), X, n_boot = 10)
#' @export
som_reliability <- function(model, data, n_boot = 100, weights = NULL,
                            radius = 1, clusters = NULL,
                            measures = c(
                              "quantisation_error", "topographic_error",
                              "kaski_lagus_error"
                            ),
                            diagonals = FALSE, verbose = FALSE) {
  call <- rlang::current_env()
  kmeans <- inherits(model, "kmeans_model")
  check_count(n_boot)
  check_flag(verbose)
  check_cluster_function(clusters, call)
  if (inherits(model, "gtm_model")) {
    check_flag(diagonals)
    if (!missing(radius)) {
      check_number(radius)
    }
    if (!is.null(weights)) {
      check_weights(weights, data_size(
        prepare_training_data(data, NULL, model, call = call)
      ))
    }
    return(gtm_reliability(
      model, data, n_boot, weights, if (!missing(radius)) radius, clusters,
      if (!missing(measures)) measures, diagonals, verbose, call
    ))
  }
  if (kmeans) {
    ## two observations are neighbours when they share their cluster
    unused <- c("radius", "measures", "diagonals")[c(
      !missing(radius), !missing(measures), !missing(diagonals)
    )]
    if (length(unused) > 0L) {
      cli::cli_warn(
        c("{cli::qty(length(unused))}The argument{?s} {.arg {unused}}
           {?is/are} ignored for a k-means",
          "i" = "Its clusters have no neighbours: the observations of a
            cluster are compared, and the quantisation error measured."
        ),
        class = "yasomi_warning_unused_argument"
      )
    }
    radius <- 0
    measures <- "quantisation_error"
    diagonals <- FALSE
  } else {
    validate_som_model(model)
    check_number(radius)
    measures <- unique(match.arg(measures, several.ok = TRUE))
    check_flag(diagonals)
  }
  if (kmeans) {
    check_not_table(data)
  }
  data <- prepare_training_data(data, NULL, model, call = call)
  check_scaling(model, data)
  check_median_update(model$algorithm, data)
  n <- data_size(data)
  if (!is.null(weights)) {
    check_weights(weights, n)
  }
  ## a k-means keeps the best of its starts, and is handled as its map
  clustering <- NULL
  fit_sample <- if (kmeans) {
    function(weights) {
      clustering <<- best_kmeans(model, data, weights, FALSE, call)
      kmeans_map(clustering)
    }
  } else {
    function(weights) {
      fit_som(data, model, weights, TRUE, FALSE, FALSE, call = call)
    }
  }
  reference <- fit_sample(weights)
  fitted <- if (kmeans) clustering else reference
  if (is.null(weights)) {
    weights <- rep(1, n)
  }
  grid <- reference$model$grid
  if (kmeans && is.null(clusters)) {
    ## the stability of each cluster
    clusters <- function(map) seq_len(map$model$grid$size)
  }
  near <- unname(grid_distances(grid) <= radius + 1e-8)
  reference_clusters <- NULL
  if (!is.null(clusters)) {
    reference_clusters <- bootstrap_clusters(clusters, reference, call)
  }
  counts <- matrix(0L, n, n)
  chance <- double(n_boot)
  in_bag <- matrix(NA_real_, n_boot, length(measures))
  out_of_bag <- in_bag
  jaccard <- NULL
  if (!is.null(clusters)) {
    k <- max(reference_clusters)
    jaccard <- matrix(0, n_boot, k)
  }
  if (verbose) {
    cli::cli_progress_bar("Fitting the maps", total = n_boot, .envir = call)
  }
  for (b in seq_len(n_boot)) {
    times <- tabulate(sample.int(n, n, replace = TRUE), n)
    map <- fit_sample(weights * times)
    neighbours <- near[map$unit, map$unit]
    counts <- counts + neighbours
    hits <- weighted_counts(map$unit, weights, nrow(near))
    hits <- hits / sum(hits)
    chance[b] <- sum(near * outer(hits, hits))
    out <- weights * (times == 0)
    for (m in seq_along(measures)) {
      error <- error_measure(measures[m], diagonals)
      in_bag[b, m] <- error(map)
      if (any(out > 0)) {
        out_of_bag[b, m] <- error(map, weights = out)
      }
    }
    if (!is.null(clusters)) {
      sample_clusters <- bootstrap_clusters(clusters, map, call)
      jaccard[b, ] <- best_jaccard(
        reference_clusters, sample_clusters, times > 0
      )
    }
    if (verbose) {
      cli::cli_progress_update(.envir = call)
    }
  }
  if (verbose) {
    cli::cli_progress_done(.envir = call)
  }
  reliability_result(
    fitted, reference$unit, counts, chance,
    near[reference$unit, reference$unit], measures, in_bag, out_of_bag,
    jaccard, radius, diagonals, observation_names(data),
    if (kmeans) "kmeans_reliability"
  )
}

#' Check the argument `clusters` of `som_reliability()`
#'
#' @param clusters `NULL` or a function.
#' @param call the environment of the call, for the error message.
#' @returns `NULL`, invisibly, or an error.
#' @noRd
check_cluster_function <- function(clusters, call) {
  if (!is.null(clusters) && !is.function(clusters)) {
    cli::cli_abort(
      c("{.arg clusters} must be a function",
        "x" = "{.arg clusters} is {.obj_type_friendly {clusters}}.",
        "i" = "For instance {.code function(map) super_cluster(map, k = 4)}."
      ),
      call = call
    )
  }
  invisible(NULL)
}

#' Results of a reliability study
#'
#' @param fitted the model fitted to the whole data.
#' @param unit the unit (the cluster of a k-means) of each observation in
#'   this model.
#' @param counts the number of bootstrap models on which each pair of
#'   observations are neighbours.
#' @param chance the probability that two observations are neighbours by
#'   chance, for each bootstrap model.
#' @param reference_near the pairs of observations that are neighbours in
#'   the model fitted to the whole data, a logical matrix.
#' @param measures the errors measured.
#' @param in_bag,out_of_bag their values on the observations of each
#'   sample and on the others (bootstrap models x measures).
#' @param jaccard `NULL`, or the Jaccard similarities of the clusters
#'   (bootstrap models x clusters).
#' @param radius,diagonals the arguments of `som_reliability()`.
#' @param names the names of the observations, or `NULL`.
#' @param class the class of the result, before `"som_reliability"`:
#'   `NULL`, `"kmeans_reliability"` or `"gtm_reliability"`.
#' @returns An object of class `"som_reliability"`.
#' @noRd
reliability_result <- function(fitted, unit, counts, chance, reference_near,
                               measures, in_bag, out_of_bag, jaccard, radius,
                               diagonals, names, class) {
  n_boot <- length(chance)
  frequency <- counts / n_boot
  p <- mean(chance)
  pairs <- counts[upper.tri(counts)]
  differs <- stats::pbinom(pairs, n_boot, p) <= 0.025 |
    stats::pbinom(pairs - 1L, n_boot, p, lower.tail = FALSE) <= 0.025
  diag(reference_near) <- FALSE
  stability <- rowSums(frequency * reference_near) / rowSums(reference_near)
  stability[rowSums(reference_near) == 0] <- NA_real_
  cluster_summary <- NULL
  if (!is.null(jaccard)) {
    cluster_summary <- data.frame(
      super_cluster = seq_len(ncol(jaccard)),
      jaccard = colMeans(jaccard),
      dissolved = colMeans(jaccard < 0.5)
    )
  }
  observations <- data.frame(
    observation = seq_along(unit), unit = unit, stability = stability,
    row.names = names
  )
  if (identical(class, "kmeans_reliability")) {
    ## the units of a k-means are its clusters
    names(observations)[2] <- "cluster"
    names(cluster_summary)[1] <- "cluster"
  }
  structure(
    list(
      reference = fitted, frequency = frequency, chance = p,
      significant = mean(differs),
      observations = observations,
      errors = data.frame(
        boot = rep(seq_len(n_boot), times = length(measures)),
        measure = rep(measures, each = n_boot),
        in_bag = as.vector(in_bag), out_of_bag = as.vector(out_of_bag)
      ),
      clusters = cluster_summary, jaccard = jaccard,
      n_boot = as.integer(n_boot), radius = radius, diagonals = diagonals
    ),
    class = c(class, "som_reliability")
  )
}

#' Error measures of the bootstrap maps
#'
#' @param measure the name of a measure, as in `som_reliability()`.
#' @param diagonals whether the diagonal units of a rectangular grid are
#'   neighbours (see `topographic_error()`).
#' @returns The function that computes it on a fitted map.
#' @noRd
error_measure <- function(measure, diagonals = FALSE) {
  switch(measure,
    log_likelihood = mean_log_likelihood,
    quantisation_error = quantisation_error,
    topographic_error = function(map, ...) {
      topographic_error(map, ..., diagonals = diagonals)
    },
    kaski_lagus_error = function(map, ...) {
      kaski_lagus_error(map, ..., diagonals = diagonals)
    }
  )
}

#' Errors of a reliability study
#'
#' @param x an object of class `"som_reliability"`.
#' @returns A data frame with one row per measure computed on the bootstrap
#'   maps, in the order of `som_reliability()`, and columns `measure`,
#'   `label` (its name in messages and displays), `whole` (its value on the
#'   reference map), `in_bag` and `out_of_bag` (its means over the bootstrap
#'   maps, without the samples that contain all the observations out of the
#'   bag).
#' @noRd
reliability_errors <- function(x) {
  labels <- c(
    log_likelihood = "log-likelihood",
    quantisation_error = "quantisation error",
    topographic_error = "topographic error",
    kaski_lagus_error = "Kaski-Lagus error"
  )
  measures <- intersect(names(labels), x$errors$measure)
  errors <- x$errors
  data.frame(
    measure = measures,
    label = unname(labels[measures]),
    whole = vapply(measures, function(measure) {
      error_measure(measure, isTRUE(x$diagonals))(x$reference)
    }, double(1), USE.NAMES = FALSE),
    in_bag = vapply(measures, function(measure) {
      mean(errors$in_bag[errors$measure == measure])
    }, double(1), USE.NAMES = FALSE),
    out_of_bag = vapply(measures, function(measure) {
      mean(errors$out_of_bag[errors$measure == measure], na.rm = TRUE)
    }, double(1), USE.NAMES = FALSE)
  )
}

#' Names of the observations
#'
#' @param data the data, prepared by `prepare_data()`.
#' @returns The names of the observations (the row names of a matrix, the
#'   labels of a `"dist"` object), `NULL` when they have none or when they
#'   are not unique.
#' @noRd
observation_names <- function(data) {
  names <- if (inherits(data, "dist")) {
    attr(data, "Labels")
  } else if (inherits(data, "dist_list")) {
    attr(data[[1]], "Labels")
  } else {
    rownames(data)
  }
  if (anyDuplicated(names) > 0L) NULL else names
}

#' Super-clusters of the observations of a map
#'
#' @param clusters the function given to `som_reliability()`.
#' @param map a fitted map.
#' @param call the environment of the call, for the error messages.
#' @returns The super-cluster of each observation, an integer vector.
#' @noRd
bootstrap_clusters <- function(clusters, map, call) {
  result <- clusters(map)
  if (inherits(result, "som_super_cluster")) {
    result <- result$cluster
  }
  size <- map$model$grid$size
  valid <- is.atomic(result) && length(result) == size && !anyNA(result)
  if (!valid) {
    cli::cli_abort(
      c("{.arg clusters} must return super-clusters of the units",
        "x" = "It returned {.obj_type_friendly {result}}.",
        "i" = "Return a cut of {.fn super_cluster}, or a vector with one
               value per unit."
      ),
      call = call
    )
  }
  groups <- match(result, unique(result))
  if (inherits(map, "gtm_fit")) {
    ## the most probable super-cluster of each observation
    probabilities <- group_probabilities(
      map, groups, seq_len(max(groups)),
      what = "The super-clusters of the observations of a GTM", call = call
    )
    return(max.col(probabilities, ties.method = "first"))
  }
  groups[map$unit]
}

#' Best Jaccard similarities between two partitions
#'
#' @param reference,other the clusters of the observations in the two
#'   partitions.
#' @param kept the observations on which the similarities are computed.
#' @returns For each cluster of `reference`, its largest Jaccard similarity
#'   with a cluster of `other`, on the observations `kept` (0 for a cluster
#'   without observation kept).
#' @noRd
best_jaccard <- function(reference, other, kept) {
  k <- max(reference)
  reference <- reference[kept]
  other <- other[kept]
  table <- table(factor(reference, seq_len(k)), other)
  sizes <- rowSums(table)
  other_sizes <- colSums(table)
  vapply(seq_len(k), function(i) {
    if (sizes[i] == 0) {
      return(0)
    }
    max(table[i, ] / (sizes[i] + other_sizes - table[i, ]))
  }, double(1))
}

#' @rdname som_reliability
#' @export
format.som_reliability <- function(x, ...) {
  # nolint next: object_usage_linter. Used in a cli message.
  stability <- format(mean(x$observations$stability, na.rm = TRUE), digits = 3)
  errors <- reliability_errors(x)
  four_digits <- function(x) vapply(x, format, "", digits = 4)
  error_lines <- sprintf(
    "%s: %s (whole data), %s in the bag and %s out of the bag (means).",
    paste0(toupper(substring(errors$label, 1, 1)), substring(errors$label, 2)),
    four_digits(errors$whole), four_digits(errors$in_bag),
    four_digits(errors$out_of_bag)
  )
  kmeans <- inherits(x, "kmeans_reliability")
  cli::cli_format_method({
    if (kmeans) {
      cli::cli_h2("Reliability of a k-means clustering")
      cli::cli_bullets(c(
        "*" = "{x$n_boot} bootstrap sample{?s}.",
        "*" = "Pairs of observations in the same cluster by chance:
               {format_percent(x$chance)}; pairs that differ from chance:
               {format_percent(x$significant)}.",
        "*" = "Mean stability of the observations, which stay with those of
               their cluster: {stability}."
      ))
    } else if (inherits(x, "gtm_reliability")) {
      # nolint next: object_usage_linter. Used in a cli message.
      radius <- format(x$radius, digits = 3)
      cli::cli_h2("Reliability of a generative topographic mapping")
      cli::cli_bullets(c(
        "*" = "{x$n_boot} bootstrap sample{?s}; neighbours: posterior means
               at most {radius} apart.",
        "*" = "Pairs of observations neighbours by chance:
               {format_percent(x$chance)}; pairs whose neighbourhood differs
               from chance: {format_percent(x$significant)}.",
        "*" = "Mean stability of the neighbourhoods of the observations:
               {stability}."
      ))
    } else {
      cli::cli_h2("Reliability of a self-organising map")
      cli::cli_bullets(c(
        "*" = "{x$n_boot} bootstrap sample{?s}; neighbours: units at most
               {x$radius} apart.",
        "*" = "Pairs of observations neighbours by chance:
               {format_percent(x$chance)}; pairs whose neighbourhood differs
               from chance: {format_percent(x$significant)}.",
        "*" = "Mean stability of the neighbourhoods of the observations:
               {stability}."
      ))
    }
    cli::cli_bullets(
      rlang::set_names(error_lines, rep("*", length(error_lines)))
    )
    if (!is.null(x$clusters)) {
      # nolint start: object_usage_linter. Used in a cli message.
      jaccard <- format(x$clusters$jaccard, digits = 2)
      groups <- if (kmeans) "clusters" else "super-clusters"
      # nolint end
      cli::cli_bullets(c(
        "*" = "Stability of the {groups} (mean Jaccard similarity):
               {jaccard}."
      ))
    }
  })
}

#' @rdname som_reliability
#' @export
glance.som_reliability <- function(x, ...) {
  rlang::check_dots_empty()
  errors <- reliability_errors(x)
  values <- list()
  for (measure in c(
    if (inherits(x, "gtm_reliability")) "log_likelihood",
    "quantisation_error", "topographic_error", "kaski_lagus_error"
  )) {
    row <- match(measure, errors$measure)
    values[[measure]] <- errors$whole[row]
    values[[paste0(measure, "_in_bag")]] <- errors$in_bag[row]
    values[[paste0(measure, "_out_of_bag")]] <- errors$out_of_bag[row]
  }
  data.frame(
    n_boot = x$n_boot, radius = x$radius, chance = x$chance,
    significant = x$significant,
    stability = mean(x$observations$stability, na.rm = TRUE),
    values,
    jaccard = if (is.null(x$clusters)) NA_real_ else mean(x$clusters$jaccard)
  )
}

#' @rdname som_reliability
#' @export
print.som_reliability <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Plot the reliability of a self-organising map
#'
#' `autoplot()` draws the results of [som_reliability()]. `fortify()` gives
#' the data drawn by `autoplot()`.
#'
#' The display is chosen by `type`:
#'
#' - `"stability"` (default): the hit map of the reference map (see
#'   [autoplot.som_fit()]), the cells coloured by the mean stability of the
#'   neighbourhoods of the observations of the units; for a k-means, the
#'   stabilities of the observations of each cluster, as box plots; for a
#'   GTM, the posterior means of the observations (see
#'   [autoplot.gtm_fit()]), coloured by their stability;
#' - `"errors"`: the errors of the bootstrap maps, on the observations of
#'   the samples (in the bag) and on the other ones (out of the bag), as box
#'   plots, one panel per measure, with the error of the reference map as a
#'   dashed line;
#' - `"clusters"`: the Jaccard similarities of the super-clusters of the
#'   reference map with those of the bootstrap maps, as box plots, with
#'   dashed lines at 0.5 and 0.75 (needs `clusters` in
#'   [som_reliability()]); for a k-means, those of its clusters.
#'
#' @param object,model an object of class `"som_reliability"` (see
#'   [som_reliability()]).
#' @param data not used (an argument of the generic).
#' @param type the display (see Details).
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns a data
#'   frame: for `"stability"`, that of the hit map (see
#'   [fortify.som_fit()]), with a `fill` column, the mean stability of the
#'   unit; for `"errors"`, one row per measure, bootstrap map and sample,
#'   with columns `measure` (`"quantisation error"`, `"topographic error"`
#'   or `"Kaski-Lagus error"`, and `"log-likelihood"` for a GTM), `boot`,
#'   `sample` (`"in the bag"` or `"out
#'   of the bag"`), `error` and `whole` (the error of the reference map);
#'   for `"clusters"`, one row per bootstrap map and super-cluster,
#'   with columns `boot`, `super_cluster` and `jaccard`. For a k-means,
#'   `"stability"` gives the observations (see [som_reliability()]), and
#'   the column `super_cluster` of `"clusters"` is named `cluster`. For a
#'   GTM, `"stability"` gives the data of its posterior means (see
#'   [fortify.gtm_fit()]), `colour` being the stability.
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' X <- scale(iris[1:4])
#' model <- som_model(som_grid(6, 5, topology = "hexagonal"))
#' reliability <- som_reliability(model, X,
#'   n_boot = 20,
#'   clusters = function(map) super_cluster(map, k = 3)
#' )
#' autoplot(reliability)
#' autoplot(reliability, type = "errors")
#' autoplot(reliability, type = "clusters")
#' @exportS3Method ggplot2::autoplot
autoplot.som_reliability <- function(object,
                                     type = c(
                                       "stability", "errors", "clusters"
                                     ),
                                     ...) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  reliability_display(object, type)$draw()
}

#' @rdname autoplot.som_reliability
#' @exportS3Method ggplot2::fortify
fortify.som_reliability <- function(model, data,
                                    type = c(
                                      "stability", "errors", "clusters"
                                    ),
                                    ...) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  reliability_display(model, type)$data
}

#' Display of the reliability of a map
#'
#' @param object an object of class `"som_reliability"`.
#' @param type the display.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
reliability_display <- function(object, type, call = rlang::caller_env()) {
  if (type == "stability" && inherits(object, "kmeans_reliability")) {
    return(cluster_stability_display(object))
  }
  if (type == "stability" && inherits(object, "gtm_reliability")) {
    return(gtm_stability_display(object, call))
  }
  switch(type,
    stability = {
      reference <- object$reference
      size <- reference$model$grid$size
      observations <- object$observations
      known <- !is.na(observations$stability)
      stability <- rep(NA_real_, size)
      means <- tapply(
        observations$stability[known], observations$unit[known], mean
      )
      stability[as.integer(names(means))] <- means
      hits_display(reference, stability, "stability", call, limits = c(0, 1))
    },
    errors = errors_display(object),
    clusters = jaccard_display(object, call)
  )
}

#' Display of the bootstrap quantisation errors
#'
#' @param object an object of class `"som_reliability"`.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
errors_display <- function(object) {
  errors <- object$errors
  summary <- reliability_errors(object)
  measure <- summary$label[match(errors$measure, summary$measure)]
  data <- data.frame(
    measure = factor(rep(measure, 2), summary$label),
    boot = rep(errors$boot, 2),
    sample = factor(
      rep(c("in the bag", "out of the bag"), each = nrow(errors)),
      c("in the bag", "out of the bag")
    ),
    error = c(errors$in_bag, errors$out_of_bag),
    whole = rep(summary$whole[match(errors$measure, summary$measure)], 2)
  )
  data <- data[!is.na(data$error), , drop = FALSE]
  rownames(data) <- NULL
  lines <- data.frame(
    measure = factor(summary$label, summary$label), whole = summary$whole
  )
  ## a log-likelihood is not an error
  label <- if ("log_likelihood" %in% errors$measure) "value" else "error"
  draw <- function() {
    ggplot2::ggplot(data, ggplot2::aes(.data$sample, .data$error)) +
      ggplot2::geom_hline(
        ggplot2::aes(yintercept = .data$whole),
        data = lines, linetype = "dashed"
      ) +
      ggplot2::geom_boxplot() +
      ggplot2::facet_wrap(ggplot2::vars(.data$measure),
        scales = "free_y", nrow = 1
      ) +
      ggplot2::labs(x = NULL, y = label)
  }
  list(data = data, draw = draw)
}

#' Display of the stability of the super-clusters
#'
#' @param object an object of class `"som_reliability"`.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
jaccard_display <- function(object, call) {
  if (is.null(object$jaccard)) {
    cli::cli_abort(
      c("The {.val clusters} display needs super-clusters",
        "i" = "Give {.arg clusters} to {.fn som_reliability}."
      ),
      call = call
    )
  }
  jaccard <- object$jaccard
  ## the clusters of a k-means, or the super-clusters of a map
  group <- names(object$clusters)[1]
  data <- data.frame(
    boot = rep(seq_len(nrow(jaccard)), ncol(jaccard)),
    group = factor(rep(seq_len(ncol(jaccard)), each = nrow(jaccard))),
    jaccard = as.vector(jaccard)
  )
  names(data)[2] <- group
  draw <- function() {
    ggplot2::ggplot(data, ggplot2::aes(.data[[group]], .data$jaccard)) +
      ggplot2::geom_hline(yintercept = c(0.5, 0.75), linetype = "dashed") +
      ggplot2::geom_boxplot() +
      ggplot2::scale_y_continuous(limits = c(0, 1)) +
      ggplot2::labs(
        x = sub("_", "-", group, fixed = TRUE), y = "Jaccard similarity"
      )
  }
  list(data = data, draw = draw)
}

#' Stability of the observations of the clusters of a k-means
#'
#' @param object an object of class `"kmeans_reliability"`.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`):
#'   box plots of the stability of the observations of each cluster.
#' @noRd
cluster_stability_display <- function(object) {
  data <- object$observations
  data$cluster <- factor(
    data$cluster,
    levels = seq_len(nrow(object$reference$prototypes))
  )
  rownames(data) <- NULL
  draw <- function() {
    ggplot2::ggplot(data, ggplot2::aes(.data$cluster, .data$stability)) +
      ggplot2::geom_boxplot(na.rm = TRUE) +
      ggplot2::scale_y_continuous(limits = c(0, 1)) +
      ggplot2::scale_x_discrete(drop = FALSE) +
      ggplot2::labs(x = "cluster", y = "stability of the observations")
  }
  list(data = data, draw = draw)
}
