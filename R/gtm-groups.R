## The observations of a generative topographic mapping belong to its
## units, and to groups of them, with their responsibilities: the
## descriptions of the groups, the association of variables with them and
## the super-clusters of the observations use these probabilities, where a
## self-organising map assigns each observation to one unit.

#' Probabilities of groups of units for the observations of a GTM
#'
#' @param object a fitted GTM.
#' @param unit_groups the group of each unit, `NA` for a unit of no group.
#' @param levels the groups, in the order of the columns of the result.
#' @param new_data `NULL` for the training observations, or new ones.
#' @param ... `new_data_norms` for a GTM of a kernel.
#' @param what the start of the error message when the training data were
#'   not kept.
#' @param call the environment of the call, for the error messages.
#' @returns A matrix with one row per observation and one column per group:
#'   the sum of the responsibilities of the units of the group.
#' @noRd
group_probabilities <- function(object, unit_groups, levels, new_data = NULL,
                                ..., what, call) {
  responsibilities <- rlang::try_fetch(
    gtm_responsibilities(object, new_data, ..., call = call)$responsibilities,
    yasomi_error_missing_data = function(cnd) {
      abort_missing_data(what,
        hint = "Fit the map with {.code keep_data = TRUE}.", call = call
      )
    }
  )
  membership <- match(unit_groups, levels)
  if (identical(membership, seq_along(levels))) {
    ## each unit is a group
    probabilities <- responsibilities
  } else {
    inside <- which(!is.na(membership))
    sums <- rowsum(
      t(responsibilities[, inside, drop = FALSE]), membership[inside]
    )
    probabilities <- matrix(0, nrow(responsibilities), length(levels))
    probabilities[, as.integer(rownames(sums))] <- t(sums)
  }
  dimnames(probabilities) <- list(
    rownames(responsibilities), as.character(levels)
  )
  probabilities
}

#' Probabilities of the super-clusters for the observations of a GTM
#'
#' @param object an object of class `"som_super_cluster"` with a cut, whose
#'   map is a GTM.
#' @param new_data `NULL` for the training observations, or new ones.
#' @param ... `new_data_norms` for a GTM of a kernel.
#' @param call the environment of the call, for the error messages.
#' @returns A matrix with one row per observation and one column per
#'   super-cluster.
#' @noRd
super_cluster_probabilities <- function(object, new_data = NULL, ...,
                                        call = rlang::caller_env()) {
  group_probabilities(
    object$map, object$cluster, seq_len(object$k), new_data, ...,
    what = "The super-clusters of the observations of a GTM", call = call
  )
}

#' Super-clusters of the observations of a map
#'
#' @param object an object of class `"som_super_cluster"` with a cut.
#' @param new_data `NULL` for the training observations, or new ones.
#' @param call the environment of the call, for the error messages.
#' @returns The super-cluster of each observation, an integer vector: that
#'   of its unit, or for a GTM its most probable super-cluster.
#' @noRd
super_cluster_labels <- function(object, new_data = NULL,
                                 call = rlang::caller_env()) {
  if (!inherits(object$map, "gtm_fit")) {
    return(object$cluster[object$map$unit])
  }
  max.col(
    super_cluster_probabilities(object, new_data, call = call),
    ties.method = "first"
  )
}

#' Test values of a numerical variable in groups with probabilities
#'
#' The counterpart of `describe_variable()` when each observation belongs
#' to the groups with probabilities: the sizes of the groups are the sums
#' of the probabilities, and their means and variances are weighted by
#' them.
#'
#' @param x the values of the variable (possibly missing).
#' @param memberships the probabilities of the groups for the observations
#'   (observations x groups).
#' @param levels the groups, in the order of the columns of `memberships`.
#' @param weights the weights of the observations.
#' @returns A data frame with one row per group of positive size among the
#'   observed values, and the columns of `describe_variable()`.
#' @noRd
describe_memberships <- function(x, memberships, levels, weights) {
  observed <- !is.na(x)
  x <- x[observed]
  w <- weights[observed]
  memberships <- memberships[observed, , drop = FALSE]
  n <- sum(w)
  overall <- sum(w * x) / n
  centred <- x - overall
  variance <- sum(w * centred^2) / n
  sizes <- colSums(w * memberships)
  kept <- sizes > 0
  sizes <- sizes[kept]
  memberships <- memberships[, kept, drop = FALSE]
  shifts <- colSums(w * centred * memberships) / sizes
  within <- pmax(colSums(w * centred^2 * memberships) / sizes - shifts^2, 0)
  deviation <- sqrt(variance / sizes * (n - sizes) / max(n - 1, 1))
  test_value <- ifelse(deviation > 0, shifts / deviation, 0)
  data.frame(
    group = if (is.numeric(levels)) as.numeric(levels[kept]) else levels[kept],
    mean = unname(overall + shifts), overall = overall,
    deviation = if (variance > 0) unname(shifts) / sqrt(variance) else 0,
    test_value = unname(test_value),
    p_value = unname(2 * stats::pnorm(-abs(test_value))),
    dispersion = if (variance > 0) unname(sqrt(within / variance)) else NA
  )
}

#' Blocks of permutations
#'
#' @param n the number of observations.
#' @param permutations the number of permutations.
#' @returns A list of the indices of the permutations handled together, so
#'   that a block holds about two million values.
#' @noRd
permutation_blocks <- function(n, permutations) {
  size <- max(1L, as.integer(2e6 / max(n, 1L)))
  indices <- seq_len(permutations)
  split(indices, ceiling(indices / size))
}

#' Association of a variable with groups with probabilities
#'
#' The correlation ratio of a numerical variable, or Cramér's V of a
#' categorical one, with groups to which the observations belong with
#' probabilities, for several permutations of the observations at once.
#'
#' @param values the values of the variable (possibly missing): numbers,
#'   or a factor.
#' @param memberships the probabilities of the groups for the observations
#'   (observations x groups).
#' @param weights the weights of the observations.
#' @param orders a matrix of integers with one row per observation and one
#'   column per permutation: the observations whose values and weights
#'   each row of `memberships` gets.
#' @returns The association of each permutation.
#' @noRd
membership_association <- function(values, memberships, weights, orders) {
  statistic <- if (is.numeric(values)) membership_ratio else membership_cramer
  blocks <- permutation_blocks(nrow(orders), ncol(orders))
  unlist(lapply(blocks, function(block) {
    statistic(values, memberships, weights, orders[, block, drop = FALSE])
  }), use.names = FALSE)
}

#' Correlation ratio of a variable with groups with probabilities
#'
#' The sum of the squared deviations of the means of the groups, weighted
#' by their sizes, over the total sum of squares: the sums of squares
#' within the groups, each observation counting for its probability, add
#' up with it to the total.
#'
#' @inheritParams membership_association
#' @returns The correlation ratio of each permutation, 0 for a constant
#'   variable.
#' @noRd
membership_ratio <- function(values, memberships, weights, orders) {
  observed <- !is.na(values)
  w <- weights * observed
  mean <- sum(w[observed] * values[observed]) / sum(w)
  centred <- ifelse(observed, values - mean, 0)
  total <- sum(w * centred^2)
  if (total <= 0) {
    return(rep(0, ncol(orders)))
  }
  n <- nrow(orders)
  sizes <- crossprod(memberships, matrix(w[orders], n))
  sums <- crossprod(memberships, matrix((w * centred)[orders], n))
  between <- colSums(ifelse(sizes > 0, sums^2 / sizes, 0))
  between / total
}

#' Cramér's V of a variable with groups with probabilities
#'
#' The chi-squared statistic of the table of the groups and the levels,
#' whose cells are sums of probabilities.
#'
#' @inheritParams membership_association
#' @returns Cramér's V of each permutation, 0 when the groups or the levels
#'   are fewer than two.
#' @noRd
membership_cramer <- function(values, memberships, weights, orders) {
  observed <- !is.na(values)
  w <- weights * observed
  n <- nrow(orders)
  rows <- crossprod(memberships, matrix(w[orders], n))
  ratios <- matrix(0, nrow(rows), ncol(rows))
  levels <- 0L
  for (level in levels(values)) {
    inside <- observed & values == level
    if (sum(w[inside]) <= 0) {
      next
    }
    levels <- levels + 1L
    cells <- crossprod(memberships, matrix((w * inside)[orders], n))
    columns <- colSums(cells)
    ratios <- ratios + sweep(cells^2, 2, ifelse(columns > 0, columns, 1), "/")
  }
  totals <- colSums(rows)
  chi2 <- totals * (colSums(ifelse(rows > 0, ratios / rows, 0)) - 1)
  freedom <- pmin(colSums(rows > 0), levels) - 1
  ifelse(freedom >= 1, sqrt(pmax(chi2, 0) / (totals * freedom)), 0)
}
