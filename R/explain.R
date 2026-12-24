#' Describe the units or the super-clusters of a map
#'
#' `describe_units()` characterises each unit of a map, or each
#' super-cluster of its units, by the variables whose values in its
#' observations differ most from those of all the observations: the
#' training variables of a map of vector data, or any variables given in
#' `data`, numerical or categorical (not used to fit the map).
#'
#' Consider a numerical variable \eqn{x} and a group of observations (a
#' unit or a super-cluster) of total weight \eqn{n_g}, out of \eqn{n}. The
#' *test value* of \eqn{x} in the group (Lebart et al., 2006) is the
#' standardised difference between the mean of the group and the overall mean,
#' \deqn{t = \frac{\bar{x}_g - \bar{x}}{\sqrt{\frac{s^2}{n_g}
#' \frac{n - n_g}{n - 1}}},}{t = (mean_g - mean) / sqrt(s^2 / n_g * (n -
#' n_g) / (n - 1)),}
#' where \eqn{s^2} is the variance of \eqn{x} over all the observations: if
#' the observations of the group were drawn at random, without replacement,
#' it would be approximately standard normal. A categorical variable is a
#' factor, a character or a logical vector. Each of its levels is described
#' by the indicator of the level: the mean of the group and the overall
#' mean are then the proportions of the level, and the test value measures
#' the over- or the under-representation of the level in the group. A test
#' value above 2 in absolute value is usually considered as significant;
#' the p-values are those of the normal approximation. Both are descriptive
#' only: the groups are built from the data (at least from the training
#' variables) and the comparisons are many.
#'
#' The test value grows with the size of the group. The `deviation` is the
#' same difference between the mean of the group and the overall mean, in
#' overall standard deviations, \eqn{(\bar{x}_g - \bar{x}) / s}{(mean_g -
#' mean) / s}: it compares groups of different sizes.
#'
#' For numerical variables, `dispersion` is the ratio of the standard
#' deviation of the variable in the group to its overall standard
#' deviation. The variables of small dispersion are shared by the
#' observations of the group, as the labels of LabelSOM (Rauber and Merkl,
#' 1999), the variables of small quantisation error in a unit.
#'
#' The weights of the observations act as replication counts. Missing
#' values are ignored, variable by variable.
#'
#' @section Generative topographic mapping:
#' An observation of a GTM belongs to every unit, with its
#' [responsibilities()], and to a super-cluster with the sum of the
#' responsibilities of its units. The groups of a GTM are described with
#' these probabilities, not with the most probable unit of each
#' observation: the size of a group is the sum of the probabilities of its
#' observations (times their weights), and its mean and its dispersion
#' are weighted by them. The test value keeps its formula, with these
#' sizes. The grid of a GTM is fine and its units hold few observations
#' each: describe its super-clusters rather than its units. The training
#' data must have been kept (`keep_data = TRUE`, the default).
#'
#' @param object a fitted map, or a k-means clustering (see
#'   [fit()][fit.kmeans_model()]), whose clusters are described as the units
#'   of a map.
#' @param data `NULL` (default) to describe the groups by the training
#'   variables of a map of vector data (in their original units, the scaling
#'   of the map being undone, its factors described by their levels), or a
#'   data frame, a matrix or a vector with one row (one element) per
#'   training observation.
#' @param clusters `NULL` (default) to describe the units, or the
#'   super-clusters to describe: a `"som_super_cluster"` object (see
#'   [super_cluster()]), or a vector with the cluster of each unit.
#' @param weights `NULL` (default) for the weights of the training
#'   observations, or new weights (see [quantisation_error()]).
#' @returns An object of class `"som_description"`, a data frame with one
#'   row per non-empty group (for a GTM, per group of positive
#'   probability) and per variable (per level for categorical
#'   variables), sorted by group and by decreasing test value, with
#'   columns `group` (the unit, the super-cluster or the cluster of a
#'   k-means), `size` (the total
#'   weight of its observations), `variable`, `level` (`NA` for numerical
#'   variables), `mean` (the mean or the proportion in the group),
#'   `overall` (over all the observations), `deviation` (their difference
#'   in overall standard deviations), `test_value`, `p_value` and
#'   `dispersion` (`NA` for the levels). Its
#'   [autoplot()][autoplot.som_description()] method writes the
#'   characteristic variables on the map, or draws them as bars.
#' @references Lebart, L., Piron, M. and Morineau, A. (2006) *Statistique
#'   exploratoire multidimensionnelle*, 4th edition, Dunod.
#'
#'   Rauber, A. and Merkl, D. (1999) Automatic labeling of self-organizing
#'   maps: making a treasure-map reveal its secrets, in: N. Zhong and L.
#'   Zhou (eds.), *Methodologies for Knowledge Discovery and Data Mining
#'   (PAKDD 1999)*, vol. 1574 of Lecture Notes in Computer Science,
#'   Springer, pp. 228--237.
#' @seealso [variable_importance()] for the importance of the variables in
#'   the assignment of the observations, [som_association()] to test the
#'   association of external variables with the map, and the `"selection"`
#'   display of [som_plotly()] for the test values of the observations
#'   selected in an interactive page.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), X)
#' description <- describe_units(map, clusters = super_cluster(map, k = 3))
#' head(description)
#' # the species of the irises
#' species <- describe_units(map, iris["Species"], super_cluster(map, k = 3))
#' species[species$test_value > 2, c("group", "level", "mean", "test_value")]
#' @export
describe_units <- function(object, data = NULL, clusters = NULL,
                           weights = NULL) {
  object <- as_fitted_map(object)
  call <- rlang::current_env()
  groups <- observation_groups(object, clusters,
    call = call,
    probabilities = "The description of the units of a GTM"
  )
  group_name <- if (inherits(clusters, "som_super_cluster")) {
    "super-cluster"
  } else if (!is.null(clusters)) {
    "group"
  } else if (isTRUE(object$model$kmeans)) {
    "cluster"
  } else {
    "unit"
  }
  data <- description_data(object, data, call = call)
  weights <- measure_weights(object, weights, NULL)
  if (is.null(weights)) {
    weights <- rep(1, length(object$unit))
  }
  columns <- description_columns(data)
  memberships <- groups$memberships
  rows <- lapply(columns, function(column) {
    described <- if (is.null(memberships)) {
      describe_variable(column$values, groups$group, weights)
    } else {
      describe_memberships(
        column$values, memberships, groups$levels, weights
      )
    }
    described$variable <- rep(column$variable, nrow(described))
    described$level <- rep(column$level, nrow(described))
    if (!is.na(column$level)) {
      described$dispersion <- NA_real_
    }
    described
  })
  description <- do.call(rbind, rows)
  sizes <- if (is.null(memberships)) {
    tapply(weights, groups$group, sum)
  } else {
    stats::setNames(colSums(weights * memberships), groups$levels)
  }
  description$size <- as.vector(sizes[as.character(description$group)])
  description <- description[
    order(match(description$group, groups$levels), -description$test_value),
    c(
      "group", "size", "variable", "level", "mean", "overall", "deviation",
      "test_value", "p_value", "dispersion"
    )
  ]
  rownames(description) <- NULL
  structure(description,
    class = c("som_description", "data.frame"),
    grid = object$model$grid, unit_groups = groups$unit_groups,
    group_name = group_name,
    labels = unique(description_labels(do.call(rbind, rows)))
  )
}

#' Labels of the variables and levels of a description
#'
#' @param description a description, with columns `variable` and `level`.
#' @returns The variables, or `variable=level` for the levels.
#' @noRd
description_labels <- function(description) {
  ifelse(is.na(description$level), description$variable,
    paste0(description$variable, "=", description$level)
  )
}

#' Groups of the training observations of a map
#'
#' @param object a fitted map.
#' @param clusters `NULL`, a `"som_super_cluster"` object or a vector with
#'   the cluster of each unit.
#' @param call the environment of the call, for the error messages.
#' @param probabilities `NULL`, or the start of the error message when the
#'   training data of a GTM were not kept: the probabilities of the groups
#'   are then always computed for a GTM.
#' @returns A list with components `group` (the group of each training
#'   observation), `levels` (the groups, in their order), `unit_groups`
#'   (the group of each unit) and, for a GTM with `probabilities` or
#'   `clusters`, `memberships`: the probabilities of the groups for the
#'   observations (observations x groups, in the order of `levels`),
#'   `group` being then the most probable one.
#' @noRd
observation_groups <- function(object, clusters, call,
                               probabilities = NULL) {
  size <- object$model$grid$size
  if (is.null(clusters)) {
    unit_groups <- seq_len(size)
  } else {
    unit_groups <- if (inherits(clusters, "som_super_cluster")) {
      clusters$cluster
    } else {
      clusters
    }
    if (!is.atomic(unit_groups) || length(unit_groups) != size) {
      cli::cli_abort(
        c("{.arg clusters} must give the cluster of each unit of the map",
          "x" = "It gives {length(unit_groups)} cluster{?s}, expected
                 {size}."
        ),
        class = "yasomi_error_dimension",
        call = call
      )
    }
  }
  soft <- inherits(object, "gtm_fit") &&
    !(is.null(probabilities) && is.null(clusters))
  if (soft) {
    return(probable_groups(
      object, unit_groups,
      probabilities %||% "The groups of the observations of a GTM", call
    ))
  }
  group <- unit_groups[object$unit]
  levels <- if (is.factor(group)) levels(group) else sort(unique(group))
  list(
    group = group, levels = levels[levels %in% group],
    unit_groups = unit_groups
  )
}

#' Groups of the training observations of a GTM
#'
#' @param object a fitted GTM.
#' @param unit_groups the group of each unit.
#' @param what the start of the error message when the training data were
#'   not kept.
#' @param call the environment of the call, for the error messages.
#' @returns The list of `observation_groups()`, with `memberships`: the
#'   groups are those of positive probability, and the group of an
#'   observation its most probable one.
#' @noRd
probable_groups <- function(object, unit_groups, what, call) {
  levels <- if (is.factor(unit_groups)) {
    levels(unit_groups)
  } else {
    sort(unique(unit_groups))
  }
  memberships <- group_probabilities(
    object, unit_groups, levels,
    what = what, call = call
  )
  kept <- colSums(memberships) > 0
  memberships <- memberships[, kept, drop = FALSE]
  levels <- levels[kept]
  group <- levels[max.col(memberships, ties.method = "first")]
  if (is.factor(unit_groups)) {
    group <- factor(group, levels(unit_groups))
  }
  list(
    group = group, levels = levels, unit_groups = unit_groups,
    memberships = memberships
  )
}

#' Variables describing the observations of a map
#'
#' @param object a fitted map.
#' @param data `NULL` for the training variables of a map of vector data,
#'   or the variables.
#' @param call the environment of the call, for the error messages.
#' @param arg the name of the argument of the variables, for the error
#'   messages.
#' @returns A data frame with one row per training observation: the
#'   training variables in their original units (`training_frame()`), or
#'   the variables given.
#' @noRd
description_data <- function(object, data, call, arg = "data") {
  n <- length(object$unit)
  if (is.null(data)) {
    if (!inherits(object, "som_numeric") || inherits(object, "som_korresp")) {
      cli::cli_abort(
        c("{.arg {arg}} must be given for this map",
          "x" = "The training variables describe maps of vector data only.",
          "i" = "Give variables with one row per training observation."
        ),
        class = "yasomi_error_unsupported",
        call = call
      )
    }
    if (is.null(object$data)) {
      abort_missing_data("The description of the training variables",
        hint = paste0(
          "Give the variables in {.arg ", arg, "}, or fit the map with
           {.code keep_data = TRUE}."
        ),
        call = call
      )
    }
    return(training_frame(object))
  }
  if (is.null(dim(data))) {
    data <- stats::setNames(data.frame(data), "variable")
  }
  data <- as.data.frame(data)
  if (nrow(data) != n) {
    cli::cli_abort(
      c("{.arg {arg}} must have one row per training observation",
        "x" = "It has {nrow(data)} row{?s}, expected {n}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  data
}

#' Columns of numerical values describing the observations
#'
#' Numerical variables are kept as they are, categorical ones turned into
#' the indicators of their levels.
#'
#' @param data a data frame.
#' @returns A list with one element per numerical variable or per level of
#'   a categorical variable, a list with components `variable`, `level`
#'   (`NA` for a numerical variable) and `values`.
#' @noRd
description_columns <- function(data) {
  columns <- lapply(names(data), function(name) {
    values <- data[[name]]
    if (is.numeric(values)) {
      numerical <- list(variable = name, level = NA_character_, values = values)
      return(list(numerical))
    }
    values <- as.factor(values)
    lapply(levels(values), function(level) {
      list(
        variable = name, level = level,
        values = as.numeric(values == level)
      )
    })
  })
  unlist(columns, recursive = FALSE)
}

#' Test values of a numerical variable in groups of observations
#'
#' @param x the values of the variable (possibly missing).
#' @param group the group of each observation.
#' @param weights the weights of the observations.
#' @returns A data frame with one row per group with observed values, and
#'   columns `group`, `mean`, `overall`, `deviation`, `test_value`,
#'   `p_value` and `dispersion`.
#' @noRd
describe_variable <- function(x, group, weights) {
  observed <- !is.na(x)
  x <- x[observed]
  w <- weights[observed]
  group <- group[observed]
  n <- sum(w)
  overall <- sum(w * x) / n
  variance <- sum(w * (x - overall)^2) / n
  sizes <- tapply(w, group, sum)
  sizes <- sizes[!is.na(sizes)]
  means <- tapply(w * x, group, sum)[names(sizes)] / sizes
  within <- tapply(w * (x - means[as.character(group)])^2, group, sum)
  within <- within[names(sizes)] / sizes
  deviation <- sqrt(variance / sizes * (n - sizes) / max(n - 1, 1))
  test_value <- ifelse(deviation > 0, (means - overall) / deviation, 0)
  groups <- names(sizes)
  data.frame(
    group = if (is.numeric(group)) as.numeric(groups) else groups,
    mean = unname(c(means)), overall = overall,
    deviation = if (variance > 0) {
      unname(c(means) - overall) / sqrt(variance)
    } else {
      0
    },
    test_value = unname(c(test_value)),
    p_value = unname(2 * stats::pnorm(-abs(c(test_value)))),
    dispersion = if (variance > 0) unname(sqrt(c(within) / variance)) else NA
  )
}

#' Importance of the variables in the assignments of a map
#'
#' `variable_importance()` measures how much each variable of a map fitted
#' to vector data matters for the assignment of the observations to the
#' units, by permutation: the values of the variable are permuted at
#' random between the observations, which are then assigned to the units
#' of the map ([predict()]). The importance of the variable is the
#' proportion of the observations assigned to another unit than with the
#' original values, the global permutation percent change of Scholbeck et
#' al. (2023), and the relative increase of the quantisation error
#' ([quantisation_error()]).
#'
#' The two measures answer different questions. A variable that the map
#' represents well has a large error increase: its values vary much between
#' the units and little within them. But when it is correlated with
#' other variables, these still locate the observations once it is
#' permuted, and few of them change their units: the proportion of changed
#' assignments measures the information that the variable alone brings to
#' the assignment, often a distinction between neighbouring units. Use
#' [describe_units()] and the component planes ([autoplot.som_fit()]) to
#' see how the variables are organised on the map.
#'
#' The variables are those of the user: a factor or a term of the formula
#' of the map, such as `poly(x, 2)`, is permuted as a whole, all its
#' columns together, so that each observation keeps a single level (see the
#' section "Factors" of [som_model()]).
#'
#' The permutations use the random number generator of R: set its seed with
#' [set.seed()] to reproduce the results.
#'
#' @param object a map, or a k-means clustering, fitted to vector data.
#' @param new_data `NULL` (default) for the training data, or new data,
#'   in the units of the training data (with the variables of the data
#'   frame or of the formula used to fit the map).
#' @param n_perm the number of permutations of each variable.
#' @param weights `NULL` (default) for the weights of the training
#'   observations (or no weights with `new_data`), or the weights of the
#'   observations.
#' @returns An object of class `"som_importance"`, a data frame with one
#'   row per variable and columns `variable`, `changed` (the mean
#'   proportion of observations assigned to another unit, weighted by the
#'   weights of the observations), `changed_sd` (its standard deviation
#'   over the permutations), `error_increase` (the mean relative increase
#'   of the quantisation error) and `error_increase_sd`, sorted by
#'   decreasing `changed`. Its [autoplot()][autoplot.som_importance()]
#'   method draws them.
#' @references Scholbeck, C. A., Funk, H. and Casalicchio, G. (2023)
#'   Algorithm-agnostic feature attributions for clustering, in: L.
#'   Longo (ed.), *Explainable Artificial Intelligence (xAI 2023)*, vol.
#'   1901 of Communications in Computer and Information Science, Springer,
#'   pp. 217--240.
#' @seealso [describe_units()] to describe the units by the variables.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), X)
#' set.seed(1)
#' variable_importance(map)
#' @export
variable_importance <- function(object, new_data = NULL, n_perm = 10,
                                weights = NULL) {
  object <- as_fitted_map(object)
  call <- rlang::current_env()
  if (!inherits(object, "som_numeric") || inherits(object, "som_korresp")) {
    abort_not_numerical(object, call = call)
  }
  check_count(n_perm)
  if (is.null(new_data)) {
    if (is.null(object$data)) {
      abort_missing_data("The importance of the variables", call = call)
    }
    data <- undo_scaling(as.matrix(object$data), object$scaling)
    colnames(data) <- colnames(object$prototypes)
  } else {
    data <- prepare_new_vectors(object, new_data, scale = FALSE, call = call)
  }
  weights <- measure_weights(object, weights, new_data, nrow(data))
  w <- if (is.null(weights)) rep(1, nrow(data)) else weights
  # the columns of a variable (the indicators of a factor) are permuted
  # together, the coded data assigned as they are
  variables <- variable_columns(object)
  object <- without_coding(object)
  reference <- predict(object, data)$.unit
  error <- quantisation_error(object, new_data = data, weights = weights)
  importance <- lapply(variables, function(j) {
    scores <- vapply(seq_len(n_perm), function(r) {
      permuted <- data
      permuted[, j] <- data[sample.int(nrow(data)), j, drop = FALSE]
      unit <- predict(object, permuted)$.unit
      permuted_error <- quantisation_error(object,
        new_data = permuted, weights = weights
      )
      c(sum(w * (unit != reference)) / sum(w), permuted_error / error - 1)
    }, numeric(2))
    data.frame(
      changed = mean(scores[1, ]), changed_sd = stats::sd(scores[1, ]),
      error_increase = mean(scores[2, ]),
      error_increase_sd = stats::sd(scores[2, ])
    )
  })
  importance <- cbind(
    variable = names(variables), do.call(rbind, importance)
  )
  importance <- importance[order(-importance$changed), ]
  rownames(importance) <- NULL
  structure(importance, class = c("som_importance", "data.frame"))
}

#' Names of the variables of a map of vector data
#'
#' @param object a map fitted to vector data.
#' @returns The names of the columns of its prototypes, or `V1`, `V2`, ...
#' @noRd
variable_names <- function(object) {
  names <- colnames(object$prototypes)
  if (is.null(names)) {
    names <- paste0("V", seq_len(ncol(object$prototypes)))
  }
  names
}

#' Association of variables with the units of a map
#'
#' `som_association()` measures and tests the association of variables
#' with the units (or the super-clusters) of a map, typically variables not
#' used to fit the map: is a variable organised by the map? The association
#' of a numerical variable is its correlation ratio \eqn{\eta^2}, the
#' proportion of its variance between the groups of observations (units or
#' super-clusters); that of a categorical variable is Cramér's V of its
#' table with the groups. Both are between 0 (no association) and 1.
#'
#' The p-values are those of permutation tests: the groups of the
#' observations are permuted at random, which breaks their association
#' with the variables, and the p-value is the proportion of the
#' permutations, the observed groups included, whose association is at
#' least the observed one. The permutations use the random number
#' generator of R: set its seed with [set.seed()] to reproduce the
#' results. The weights of the observations act as replication counts, and
#' missing values are ignored, variable by variable.
#'
#' An association is never 0 on a sample: with many groups of few
#' observations each, the association of a variable unrelated to the map
#' is large. `chance` gives the mean association under the permutations,
#' the value to compare `association` with.
#'
#' @section Generative topographic mapping:
#' The observations of a GTM belong to its units, and to their
#' super-clusters, with probabilities (see the section of
#' [describe_units()]). The correlation ratio is then the sum of the
#' squared deviations of the means of the groups, weighted by their
#' sizes, over the total sum of squares, and Cramér's V that of the table
#' of the sums of the probabilities. The permutations move the
#' probabilities of the observations together. These probabilities keep
#' the associations with the units of a GTM, whose most probable units
#' hold one or two observations each, far lower by chance: see `chance`.
#'
#' @inheritParams describe_units
#' @param data a data frame, a matrix or a vector with one row (one
#'   element) per training observation: the variables, numerical or
#'   categorical (factors, character or logical vectors); `NULL` for the
#'   training variables of a map of vector data, as in [describe_units()].
#' @param n_perm the number of permutations.
#' @returns A data frame with one row per variable and columns `variable`,
#'   `type` (`"numerical"` or `"categorical"`), `association` (the
#'   correlation ratio or Cramér's V), `chance` (its mean under the
#'   permutations) and `p_value`.
#' @seealso [describe_units()] to describe the units by the variables.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), X)
#' set.seed(1)
#' noise <- data.frame(
#'   noise = rnorm(150), letter = sample(letters[1:3], 150, replace = TRUE)
#' )
#' som_association(map, cbind(iris["Species"], noise), n_perm = 199)
#' @export
som_association <- function(object, data, clusters = NULL, n_perm = 999,
                            weights = NULL) {
  object <- as_fitted_map(object)
  call <- rlang::current_env()
  check_count(n_perm)
  groups <- observation_groups(object, clusters,
    call = call,
    probabilities = "The association of variables with the units of a GTM"
  )
  data <- description_data(object, data, call = call)
  weights <- measure_weights(object, weights, NULL)
  if (is.null(weights)) {
    weights <- rep(1, length(object$unit))
  }
  n <- length(object$unit)
  memberships <- groups$memberships
  if (is.null(memberships)) {
    group <- match(groups$group, groups$levels)
    permutations <- lapply(seq_len(n_perm), function(r) {
      group[sample.int(n)]
    })
  } else {
    ## the first column keeps the observations in their places
    orders <- cbind(seq_len(n), vapply(
      seq_len(n_perm), function(r) sample.int(n), integer(n)
    ))
  }
  results <- lapply(names(data), function(name) {
    values <- data[[name]]
    numerical <- is.numeric(values)
    if (!numerical) {
      values <- as.factor(values)
    }
    if (is.null(memberships)) {
      observed <- !is.na(values)
      statistic <- if (numerical) {
        function(g) correlation_ratio(values[observed], g, weights[observed])
      } else {
        function(g) cramer_v(values[observed], g, weights[observed])
      }
      reference <- statistic(group[observed])
      permuted <- vapply(permutations, function(g) statistic(g[observed]), 1)
    } else {
      associations <- membership_association(
        values, memberships, weights, orders
      )
      reference <- associations[1]
      permuted <- associations[-1]
    }
    data.frame(
      variable = name,
      type = if (numerical) "numerical" else "categorical",
      association = reference,
      chance = mean(permuted),
      p_value = (1 + sum(permuted >= reference - 1e-12)) / (n_perm + 1)
    )
  })
  do.call(rbind, results)
}

#' Correlation ratio of a numerical variable with groups
#'
#' @param x the values.
#' @param group the group of each value.
#' @param w the weights of the values.
#' @returns The proportion of the (weighted) variance of `x` between the
#'   groups, 0 for a constant variable.
#' @noRd
correlation_ratio <- function(x, group, w) {
  mean <- sum(w * x) / sum(w)
  total <- sum(w * (x - mean)^2)
  if (total <= 0) {
    return(0)
  }
  sums <- rowsum(cbind(w, w * x), group)
  between <- sum(sums[, 1] * (sums[, 2] / sums[, 1] - mean)^2)
  between / total
}

#' Cramér's V of a categorical variable with groups
#'
#' @param x the values, a factor.
#' @param group the group of each value.
#' @param w the weights of the values.
#' @returns Cramér's V of the weighted table of `x` and `group`, 0 when
#'   either has a single value.
#' @noRd
cramer_v <- function(x, group, w) {
  indicators <- outer(as.integer(x), seq_along(levels(x)), "==")
  table <- rowsum(w * indicators, group)
  table <- table[, colSums(table) > 0, drop = FALSE]
  if (min(dim(table)) < 2) {
    return(0)
  }
  n <- sum(table)
  expected <- outer(rowSums(table), colSums(table)) / n
  chi2 <- sum((table - expected)^2 / expected)
  sqrt(chi2 / (n * (min(dim(table)) - 1)))
}

#' Display the description of the units of a map
#'
#' `autoplot()` draws the description of the units or of the
#' super-clusters of a map given by [describe_units()]; `fortify()` gives
#' the data drawn by `autoplot()`.
#'
#' The display is chosen by `type`:
#'
#' - `"labels"` (default): the cells of the map, with the `n` variables (or
#'   levels, written `variable=level`) of largest test values in absolute
#'   value, if above `threshold`, preceded by `+` when the mean of the
#'   group is above the overall mean and by `-` otherwise, in two colours,
#'   as the labels of LabelSOM (Rauber and Merkl, 1999). The labels of a
#'   unit are written in its cell. The labels of a super-cluster are
#'   written where its region is widest, the borders between the
#'   super-clusters being drawn: they are stacked in a block centred on
#'   the unit of the super-cluster where the block can be largest without
#'   covering the cells of other super-clusters, and sized to fill it (at
#'   most 3.5 mm), so that large regions have larger labels.
#' - `"heatmap"`: the test values of all the variables or levels (rows, in
#'   the order of the data) and groups (columns), as tiles coloured from
#'   blue (negative) to red (positive).
#' - `"bars"`: one panel per group, with one horizontal bar per variable or
#'   level, in the order of the data: the difference between the mean of
#'   the group and the overall mean, in standard deviations (the
#'   `deviation` of the description), red above the mean and blue below.
#'   The bars whose test value is below `threshold` in absolute value are
#'   pale. It suits a few groups, such as super-clusters or the clusters of
#'   a k-means: select the rows of some groups of a description of the
#'   units.
#'
#' The description is a data frame: its `variable` column can be changed,
#' e.g. to abbreviate long names that would overflow the cells of the map
#' (see the examples).
#'
#' @param object,model an object of class `"som_description"` (see
#'   [describe_units()]), or a subset of its rows.
#' @param data not used (an argument of the generic).
#' @param type the display (see Details).
#' @param n for `"labels"`, the maximal number of labels of each group.
#' @param threshold the minimal absolute test value of the labels of
#'   `"labels"` and of the bars of `"bars"` that are not pale.
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns a data
#'   frame: for `"labels"`, one row per label, with columns `group`,
#'   `label`, `sign` (`"+"` or `"-"`), `test_value`, `unit` (where the
#'   label is written), `x` and `y` (its position) and `size` (its font
#'   size, in millimetres); for `"heatmap"`, the
#'   description with a `label` column (the variable or the level); for
#'   `"bars"`, the description with the columns `label`, `panel` (the
#'   title of the panel of the group, with its size), `sign` (`"above"` or
#'   `"below"` the overall mean) and `marked` (whether the test value
#'   reaches `threshold`).
#' @references Rauber, A. and Merkl, D. (1999) Automatic labeling of
#'   self-organizing maps: making a treasure-map reveal its secrets, in: N.
#'   Zhong and L. Zhou (eds.), *Methodologies for Knowledge Discovery and
#'   Data Mining (PAKDD 1999)*, vol. 1574 of Lecture Notes in Computer
#'   Science, Springer, pp. 228--237.
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), X)
#' autoplot(describe_units(map))
#' clusters <- super_cluster(map, k = 3)
#' autoplot(describe_units(map, clusters = clusters), n = 4)
#' autoplot(describe_units(map, clusters = clusters), type = "heatmap")
#' autoplot(describe_units(map, clusters = clusters), type = "bars")
#' # shorter names
#' description <- describe_units(map)
#' description$variable <- sub("Sepal.", "S.", description$variable)
#' description$variable <- sub("Petal.", "P.", description$variable)
#' autoplot(description, n = 1)
#' @exportS3Method ggplot2::autoplot
autoplot.som_description <- function(object,
                                     type = c("labels", "heatmap", "bars"),
                                     n = 2, threshold = 2, ...) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  description_display(object, type, n, threshold)$draw()
}

#' @rdname autoplot.som_description
#' @exportS3Method ggplot2::fortify
fortify.som_description <- function(model, data,
                                    type = c("labels", "heatmap", "bars"),
                                    n = 2, threshold = 2, ...) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  description_display(model, type, n, threshold)$data
}

#' Display of the description of the units of a map
#'
#' @param object an object of class `"som_description"`.
#' @param type the display.
#' @param n the maximal number of labels of each group.
#' @param threshold the minimal absolute test value of the labels.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
description_display <- function(object, type, n, threshold,
                                call = rlang::caller_env()) {
  grid <- attr(object, "grid")
  unit_groups <- attr(object, "unit_groups")
  if (is.null(grid) || is.null(unit_groups)) {
    cli::cli_abort(
      c("{.arg object} must be a description given by {.fn describe_units}",
        "x" = "It has lost the attributes of the description."
      ),
      call = call
    )
  }
  check_count(n, call = call)
  check_number(threshold, call = call)
  object$label <- description_labels(object)
  if (type == "heatmap") {
    return(description_heatmap(
      as.data.frame(object), description_order(object)
    ))
  }
  if (type == "bars") {
    return(description_bars(
      as.data.frame(object), description_order(object), threshold,
      attr(object, "group_name") %||% "group"
    ))
  }
  selected <- object[abs(object$test_value) >= threshold, ]
  selected <- selected[order(
    match(selected$group, unique(object$group)), -abs(selected$test_value)
  ), ]
  rank <- stats::ave(seq_len(nrow(selected)), selected$group, FUN = seq_along)
  selected <- selected[rank <= n, ]
  sign <- ifelse(selected$test_value > 0, "+", "-")
  text <- paste0(sign, selected$label)
  clustered <- !identical(as.vector(unit_groups), seq_len(grid$size))
  if (clustered) {
    ## the labels of a super-cluster fill the widest part of its region
    stacked <- region_labels(selected$group, text, grid, unit_groups)
    unit <- stacked$unit
  } else {
    anchors <- group_anchors(grid, unit_groups)
    unit <- unname(anchors[as.character(selected$group)])
    stacked <- stacked_labels(unit, text, grid)
    stacked$size <- rep(stacked$size, length(text))
  }
  labels <- data.frame(
    group = selected$group, label = text,
    sign = factor(sign, levels = c("+", "-")),
    test_value = selected$test_value, unit = unit,
    x = stacked$x, y = stacked$y, size = stacked$size
  )
  draw <- function() {
    plot <- ggplot2::ggplot(labels, ggplot2::aes(.data$x, .data$y)) +
      ggplot2::geom_polygon(
        ggplot2::aes(.data$x, .data$y, group = .data$unit),
        data = grid_cells(grid), fill = NA, colour = "grey82",
        linewidth = 0.3, inherit.aes = FALSE
      )
    if (clustered) {
      plot <- plot + ggplot2::geom_segment(
        ggplot2::aes(.data$x, .data$y, xend = .data$xend, yend = .data$yend),
        data = grid_borders(grid, unit_groups), linewidth = 0.8,
        colour = "grey62", inherit.aes = FALSE
      )
    }
    ## no label when no test value reaches the threshold
    if (nrow(labels) > 0L) {
      plot <- plot +
        ggplot2::geom_text(ggplot2::aes(
          label = .data$label, colour = .data$sign, size = .data$size
        )) +
        ggplot2::scale_size_identity() +
        ggplot2::scale_colour_manual(
          values = c("+" = "#B2182B", "-" = "#2166AC"), drop = FALSE,
          labels = c("+" = "above the mean", "-" = "below the mean")
        ) +
        ggplot2::labs(colour = NULL)
    }
    plot + map_layers()
  }
  list(data = labels, draw = draw)
}

#' Order of the labels of a description
#'
#' @param object a description, with a `label` column.
#' @returns The labels of the variables and levels: in the order of the
#'   data, the labels changed by the user last.
#' @noRd
description_order <- function(object) {
  labels <- attr(object, "labels")
  unique(c(labels[labels %in% object$label], object$label))
}

#' Positions and sizes of the labels of the regions of a map
#'
#' The labels of each region are stacked in a block as wide as its longest
#' label, centred on the unit of the region where the block can be largest
#' (see `block_scales()`; ties go to the unit closest to the centre of the
#' region), and written at the largest size that fits in the block, at most
#' 3.5 mm. The labels of small regions may overflow onto their neighbours:
#' their size is at least that of labels spanning two cells (as
#' `stacked_labels()`, with the largest number of labels of a region), and
#' 1.5 mm. As in `stacked_labels()`, the display is taken to be about 130
#' mm wide, a character 0.6 times as wide as the font size and a line 1.2
#' times as high.
#'
#' @param group the group of each label, the labels of a group in their
#'   order from the top.
#' @param labels the labels.
#' @param grid the prior structure.
#' @param unit_groups the group of each unit.
#' @returns A list with components `unit` (the unit on which the labels of
#'   the group are centred), `x`, `y` (the position of the label) and `size`
#'   (its font size, in millimetres), with one value per label.
#' @noRd
region_labels <- function(group, labels, grid, unit_groups) {
  pts <- unname(grid$pts)
  width <- diff(range(pts[, 1])) + 1
  ## millimetres per unit spacing
  scale <- 130 / width
  smallest <- min(
    3.5, 14 / max(table(group), 1), 440 / (width * max(nchar(labels), 1))
  )
  corners <- rbind(apply(pts, 2, min) - 0.5, apply(pts, 2, max) + 0.5)
  unit_groups <- as.character(as.vector(unit_groups))
  group <- as.character(group)
  result <- list(
    unit = integer(length(labels)), x = numeric(length(labels)),
    y = numeric(length(labels)), size = numeric(length(labels))
  )
  for (name in unique(group)) {
    rows <- which(group == name)
    count <- length(rows)
    ## the half-sides of the block per millimetre of font size
    half <- c(0.6 * max(nchar(labels[rows]), 1), 1.2 * count) / (2 * scale)
    members <- which(unit_groups == name)
    sizes <- block_scales(pts, members, unit_groups != name, half, corners)
    centre <- colMeans(pts[members, , drop = FALSE])
    distances <- rowSums(sweep(pts[members, , drop = FALSE], 2, centre)^2)
    best <- members[order(-round(sizes, 8), distances)[1]]
    size <- min(max(0.9 * max(sizes), smallest, 1.5), 3.5)
    line <- 1.2 * size / scale
    result$unit[rows] <- best
    result$x[rows] <- pts[best, 1]
    offsets <- (count - 1) / 2 - seq_len(count) + 1
    result$y[rows] <- pts[best, 2] + line * offsets
    result$size[rows] <- size
  }
  result
}

#' Largest blocks of labels centred on the units of a region
#'
#' The cells of the units are counted as squares of side 1 centred on them.
#' A block centred on a unit of the region grows with the font size until it
#' covers the cell of a unit of another region or leaves the map. Only the
#' units of other regions within 1.5 of the bounding box of the region can
#' stop it: beyond, the block would first cover a cell between them.
#'
#' @param pts the positions of the units.
#' @param members the units of the region.
#' @param others whether each unit belongs to another region.
#' @param half the half-width and half-height of the block per millimetre of
#'   font size, in unit spacings.
#' @param corners a two-row matrix, the lower left and upper right corners
#'   of the map.
#' @returns For each unit of `members`, the largest font size (in
#'   millimetres) of the block centred on it.
#' @noRd
block_scales <- function(pts, members, others, half, corners) {
  centres <- pts[members, , drop = FALSE]
  sizes <- pmin(
    (centres[, 1] - corners[1, 1]) / half[1],
    (corners[2, 1] - centres[, 1]) / half[1],
    (centres[, 2] - corners[1, 2]) / half[2],
    (corners[2, 2] - centres[, 2]) / half[2]
  )
  low <- apply(centres, 2, min) - 1.5
  high <- apply(centres, 2, max) + 1.5
  inside <- pts[, 1] >= low[1] & pts[, 1] <= high[1] &
    pts[, 2] >= low[2] & pts[, 2] <= high[2]
  near <- which(others & inside)
  if (length(near) == 0L) {
    return(pmax(sizes, 0))
  }
  ## by blocks of members, to bound the memory on emergent maps
  for (block in split(seq_along(members), (seq_along(members) - 1L) %/% 256L)) {
    dx <- abs(outer(centres[block, 1], pts[near, 1], "-")) - 0.5
    dy <- abs(outer(centres[block, 2], pts[near, 2], "-")) - 0.5
    free <- pmax(dx / half[1], dy / half[2])
    sizes[block] <- pmin(sizes[block], apply(free, 1, min))
  }
  pmax(sizes, 0)
}

#' Units where the labels of groups of units are written
#'
#' @param grid the prior structure.
#' @param unit_groups the group of each unit.
#' @returns A vector named by the groups: for each group, its unit closest
#'   to the centre of its units.
#' @noRd
group_anchors <- function(grid, unit_groups) {
  groups <- unique(unit_groups)
  anchors <- vapply(groups, function(group) {
    units <- which(unit_groups == group)
    centre <- colMeans(grid$pts[units, , drop = FALSE])
    distances <- rowSums(sweep(grid$pts[units, , drop = FALSE], 2, centre)^2)
    units[which.min(distances)]
  }, integer(1))
  stats::setNames(anchors, as.character(groups))
}

#' Heat map of the test values of a description
#'
#' @param description the description, with a `label` column.
#' @param labels the labels of the variables and levels, in their order.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
description_heatmap <- function(description, labels) {
  description$group <- factor(description$group,
    levels = unique(description$group)
  )
  description$label <- factor(description$label, levels = rev(labels))
  limit <- max(abs(description$test_value), 1)
  draw <- function() {
    ggplot2::ggplot(
      description,
      ggplot2::aes(.data$group, .data$label, fill = .data$test_value)
    ) +
      ggplot2::geom_tile() +
      ggplot2::scale_fill_gradient2(
        low = "#2166AC", high = "#B2182B", limits = c(-limit, limit)
      ) +
      ggplot2::labs(x = "group", y = NULL, fill = "test value")
  }
  list(data = description, draw = draw)
}

#' Bars of the deviations of a description
#'
#' @param description the description, with a `label` column.
#' @param labels the labels of the variables and levels, in their order.
#' @param threshold the absolute test value below which a bar is pale.
#' @param group_name what the groups are (`"unit"`, `"super-cluster"`,
#'   `"cluster"` or `"group"`), for the titles of the panels.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`).
#' @noRd
description_bars <- function(description, labels, threshold, group_name) {
  groups <- unique(description$group)
  sizes <- description$size[match(groups, description$group)]
  panels <- sprintf(
    "%s %s (%s)", group_name, groups,
    vapply(sizes, format, character(1), digits = 3)
  )
  description$label <- factor(description$label, levels = rev(labels))
  description$panel <- factor(
    panels[match(description$group, groups)],
    levels = panels
  )
  description$sign <- factor(
    ifelse(description$deviation > 0, "above", "below"),
    levels = c("above", "below")
  )
  description$marked <- abs(description$test_value) >= threshold
  draw <- function(tips = NULL) {
    chart_plot(description, ggplot2::aes(
      .data$deviation, .data$label,
      fill = .data$sign, alpha = .data$marked
    ), tips) +
      ggplot2::geom_col(show.legend = TRUE) +
      ggplot2::geom_vline(xintercept = 0, linewidth = 0.3) +
      ggplot2::facet_wrap(
        ggplot2::vars(.data$panel),
        nrow = if (length(groups) <= 6L) 1L
      ) +
      ggplot2::scale_fill_manual(
        values = c(above = "#B2182B", below = "#2166AC"),
        labels = c(above = "above the mean", below = "below the mean"),
        name = "mean of the group", drop = FALSE,
        guide = ggplot2::guide_legend(order = 1)
      ) +
      ggplot2::scale_alpha_manual(
        values = c(`TRUE` = 1, `FALSE` = 0.35),
        labels = c(
          `TRUE` = paste("at least", format(threshold)),
          `FALSE` = paste("below", format(threshold))
        ),
        name = "absolute test value", limits = c("TRUE", "FALSE"),
        guide = ggplot2::guide_legend(order = 2)
      ) +
      ggplot2::labs(
        x = "difference to the overall mean (standard deviations)", y = NULL
      ) +
      ggplot2::theme(legend.position = "bottom", legend.box = "vertical")
  }
  list(data = description, draw = draw)
}

#' Display the importance of the variables of a map
#'
#' `autoplot()` draws the importance of the variables in the assignment of
#' the observations to the units of a map, as given by
#' [variable_importance()]: one bar per variable, with the mean over the
#' permutations and error bars of one standard deviation. `fortify()`
#' gives the data drawn by `autoplot()`.
#'
#' @param object,model an object of class `"som_importance"` (see
#'   [variable_importance()]).
#' @param data not used (an argument of the generic).
#' @param measure the measure of importance drawn: `"changed"` (default),
#'   the proportion of the observations assigned to another unit, or
#'   `"error_increase"`, the relative increase of the quantisation error.
#' @param ... not used.
#' @returns `autoplot()` returns a ggplot object. `fortify()` returns a data
#'   frame with one row per variable and columns `variable`, `importance`
#'   and `sd`.
#' @family graphical tools
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#' X <- scale(iris[1:4])
#' map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), X)
#' set.seed(1)
#' importance <- variable_importance(map)
#' autoplot(importance)
#' autoplot(importance, measure = "error_increase")
#' @exportS3Method ggplot2::autoplot
autoplot.som_importance <- function(object,
                                    measure = c("changed", "error_increase"),
                                    ...) {
  rlang::check_dots_empty()
  measure <- match.arg(measure)
  importance_display(object, measure)$draw()
}

#' @rdname autoplot.som_importance
#' @exportS3Method ggplot2::fortify
fortify.som_importance <- function(model, data,
                                   measure = c("changed", "error_increase"),
                                   ...) {
  rlang::check_dots_empty()
  measure <- match.arg(measure)
  importance_display(model, measure)$data
}

#' Display of the importance of the variables of a map
#'
#' @param object an object of class `"som_importance"`.
#' @param measure the measure of importance.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`),
#'   and the `title` of the measure.
#' @noRd
importance_display <- function(object, measure) {
  importance <- data.frame(
    variable = object$variable, importance = object[[measure]],
    sd = object[[paste0(measure, "_sd")]]
  )
  title <- if (measure == "changed") {
    "observations assigned to another unit"
  } else {
    "relative increase of the quantisation error"
  }
  draw <- function() {
    ggplot2::ggplot(importance, ggplot2::aes(
      .data$importance,
      stats::reorder(.data$variable, .data$importance)
    )) +
      ggplot2::geom_col() +
      ggplot2::geom_errorbar(
        ggplot2::aes(
          xmin = .data$importance - .data$sd,
          xmax = .data$importance + .data$sd
        ),
        width = 0.3
      ) +
      ggplot2::labs(x = title, y = NULL)
  }
  list(data = importance, draw = draw, title = title)
}
