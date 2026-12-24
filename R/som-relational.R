#' Replace negative values by zero
#'
#' The relational formula can give negative squared dissimilarities when the
#' dissimilarities are not Euclidean.
#'
#' @param val a numerical vector or matrix.
#' @param with.warning whether to warn when the smallest value is a non
#'   negligible negative value. The warning, of class
#'   `"yasomi_warning_negative"`, has the smallest value in its `value` field.
#' @returns `val` with its negative values replaced by zero.
#' @noRd
relational_keep_positive <- function(val, with.warning = TRUE) {
  ## no pair of prototypes in a map with a single unit
  if (length(val) == 0L) {
    return(val)
  }
  valmin <- min(val)
  if (with.warning && valmin < -sqrt(.Machine$double.eps)) {
    cli::cli_warn(
      c("Negative squared dissimilarities replaced by zero",
        "i" = "The smallest value is {.val {signif(valmin, 3)}}: the
                     dissimilarities may not be Euclidean."
      ),
      class = "yasomi_warning_negative", value = valmin
    )
  }
  val[val < 0] <- 0
  val
}

#' Warn once about the negative squared dissimilarities of a training
#'
#' Evaluates the training of a relational map, during which the relational
#' formula can give negative squared dissimilarities at each epoch: the
#' warnings of `relational_keep_positive()` are muffled, and a single warning
#' with the smallest value met is given at the end.
#'
#' @param expr the training, evaluated lazily.
#' @param call the environment of the call, for the warning.
#' @returns The value of `expr`.
#' @noRd
with_negative_summary <- function(expr, call) {
  smallest <- NULL
  result <- withCallingHandlers(expr,
    yasomi_warning_negative = function(cnd) {
      smallest <<- min(smallest, cnd$value)
      tryInvokeRestart("muffleWarning")
    }
  )
  if (!is.null(smallest)) {
    cli::cli_warn(
      c("Negative squared dissimilarities replaced by zero during the
         training",
        "i" = "The smallest value is {.val {signif(smallest, 3)}}: the
               dissimilarities may not be Euclidean."
      ),
      class = "yasomi_warning_negative", value = smallest, call = call
    )
  }
  result
}

#' Square root of values made non negative
#'
#' @inheritParams relational_keep_positive
#' @returns The square root of `relational_keep_positive(val)`.
#' @noRd
relational_sqrt <- function(val, with.warning = TRUE) {
  sqrt(relational_keep_positive(val, with.warning))
}

#' Double centring of a matrix
#'
#' `weighted_double_centering()` uses weighted means.
#'
#' @param D a square matrix, typically of squared dissimilarities.
#' @param weights the weights of the rows (and columns).
#' @returns `D` minus its row and column means, plus its global mean: for
#'   squared Euclidean distances, `-0.5` times the result is the Gram matrix
#'   of the centred observations.
#' @noRd
double_centering <- function(D) {
  d_rowmean <- rowMeans(D)
  d_mean <- mean(d_rowmean)
  sweep(sweep(D, 1, d_rowmean, "-"), 2, d_rowmean, "-") + d_mean
}

#' @rdname double_centering
#' @noRd
weighted_double_centering <- function(D, weights) {
  d_rowmean <- colSums(sweep(D, 1, weights, "*")) / sum(weights)
  d_mean <- sum(weights * d_rowmean) / sum(weights)
  sweep(sweep(D, 1, d_rowmean, "-"), 2, d_rowmean, "-") + d_mean
}

#' Complete initial coefficients that do not sum to one
#'
#' Given initial coefficients that do not sum to one are taken as
#' coefficients over the observations centred on their centre of mass (see
#' `complete_coefficients()`).
#'
#' @param prototypes the initial coefficients, one row per unit.
#' @param verbose whether to say that the coefficients are completed.
#' @returns The coefficients, which sum to one.
#' @noRd
complete_initial_coefficients <- function(prototypes, verbose) {
  if (isTRUE(all.equal(rowSums(prototypes), rep(1, nrow(prototypes))))) {
    return(prototypes)
  }
  if (verbose) {
    cli::cli_inform("The initial prototypes do not sum to one: they are
                     completed by the centre of mass of the observations.")
  }
  complete_coefficients(prototypes, rep(1, ncol(prototypes)))
}

#' Complete coefficients over centred observations
#'
#' Coefficients \eqn{a} over the observations centred on their (weighted)
#' centre of mass \eqn{g} define the point \eqn{g + \sum_k a_k (x_k - g)}.
#' Its coefficients over the observations sum to one, as the relational
#' formula needs: they are \eqn{a + (1 - \sum_k a_k) c}, with \eqn{c} the
#' weights of the centre of mass.
#'
#' @param coefficients the coefficients, one row per point.
#' @param weights the weights of the observations in their centre of mass.
#' @returns The completed coefficients, one row per point.
#' @noRd
complete_coefficients <- function(coefficients, weights) {
  coefficients + outer(1 - rowSums(coefficients), weights / sum(weights))
}

#' Best matching units of the next relational prototypes
#'
#' Computes the best matching units of the observations for the prototypes
#' defined by the batch update of a relational SOM from a cluster
#' assignment, without computing these prototypes, from partial sums of the
#' dissimilarities over the clusters (see `partial_sums()`).
#' `weighted_fast_relational_bmu()` weights the observations.
#'
#' @param cluster the current cluster of each observation.
#' @param nclust the number of units.
#' @param diss the square matrix of the squared dissimilarities.
#' @param nv the square matrix of the neighbourhood influences (see
#'   `neighborhood()`).
#' @param weights the weights of the observations.
#' @param previous the state of the previous assignment (see
#'   `prototype_state()`), whose prototypes are kept by the units whose
#'   neighbourhood holds no observation.
#' @param update_weights the weights of the observations in the update,
#'   those of the robust updates (see `robust_update()`).
#' @returns A list with components `clusters`, the new best matching units,
#'   `error`, the (weighted) mean of the squared dissimilarities between the
#'   observations and the prototypes of their best matching units,
#'   `squared`, these squared dissimilarities (negative values replaced by
#'   zero), and `state`, the state of this assignment (see
#'   `prototype_state()`): the coefficients of the prototypes, the products
#'   of the coefficients with the dissimilarities (one row per unit) and
#'   half the squared norms of the prototypes.
#' @noRd
fast_relational_bmu <- function(cluster, nclust, diss, nv, previous) {
  ps <- partial_sums(cluster, nclust, diss)
  csize <- table(factor(cluster, levels = 1:nclust))
  normed <- nv %*% csize
  empty <- c(normed) == 0
  nvnormed <- sweep(nv, 1, normed, "/")
  nvnormed[empty, ] <- 0
  d_alpha <- nvnormed %*% ps$ps
  interm <- tcrossprod(ps$bips, nvnormed)
  nf <- double(nclust)
  for (i in 1:nclust) {
    nf[i] <- 0.5 * c(nvnormed[i, ] %*% interm[, i])
  }
  kept <- keep_empty_prototypes(d_alpha, nf, empty, previous)
  d_alpha <- kept$inner
  nf <- kept$norms
  distances <- sweep(d_alpha, 1, nf, "-")
  bmu <- apply(distances, 2, which.min)
  squared <- relational_keep_positive(distances[cbind(bmu, seq_along(bmu))])
  error <- mean(squared)
  list(
    clusters = bmu, error = error, squared = squared,
    state = prototype_state(
      assignment_prototypes(nv, cluster, NULL, previous$prototypes),
      d_alpha, nf
    )
  )
}

#' @rdname fast_relational_bmu
#' @noRd
weighted_fast_relational_bmu <- function(cluster, nclust, diss, nv, weights,
                                         previous, update_weights = weights) {
  ps <- weighted_partial_sums(cluster, nclust, diss, update_weights)
  csize <- tapply(update_weights, factor(cluster, levels = 1:nclust), sum)
  csize[is.na(csize)] <- 0
  normed <- nv %*% csize
  empty <- c(normed) == 0
  nvnormed <- sweep(nv, 1, normed, "/")
  nvnormed[empty, ] <- 0
  d_alpha <- nvnormed %*% ps$ps
  interm <- tcrossprod(ps$bips, nvnormed)
  nf <- double(nclust)
  for (i in 1:nclust) {
    nf[i] <- 0.5 * c(nvnormed[i, ] %*% interm[, i])
  }
  kept <- keep_empty_prototypes(d_alpha, nf, empty, previous)
  d_alpha <- kept$inner
  nf <- kept$norms
  distances <- sweep(d_alpha, 1, nf, "-")
  bmu <- apply(distances, 2, which.min)
  bmu_distances <- relational_keep_positive(
    distances[cbind(bmu, seq_along(bmu))]
  )
  error <- sum(weights * bmu_distances) / sum(weights)
  list(
    clusters = bmu, error = error, squared = bmu_distances,
    state = prototype_state(
      assignment_prototypes(nv, cluster, update_weights, previous$prototypes),
      d_alpha, nf
    )
  )
}

#' One assignment of a relational SOM after a batch update
#'
#' Chooses between `fast_relational_bmu()` and
#' `weighted_fast_relational_bmu()`: the robust updates weight the update
#' by `update_weights`, and the error by `weights`.
#'
#' @inheritParams weighted_fast_relational_bmu
#' @param weights the weights of the observations, or `NULL`.
#' @param update_weights the weights of the update, `NULL` without robust
#'   updates.
#' @returns As `fast_relational_bmu()`.
#' @noRd
relational_step <- function(cluster, nclust, diss, nv, weights, previous,
                            update_weights) {
  if (!is.null(update_weights)) {
    weighted_fast_relational_bmu(
      cluster, nclust, diss, nv, weights %||% rep(1, length(cluster)),
      previous, update_weights
    )
  } else if (is.null(weights)) {
    fast_relational_bmu(cluster, nclust, diss, nv, previous)
  } else {
    weighted_fast_relational_bmu(cluster, nclust, diss, nv, weights, previous)
  }
}

#' Partial sums of a dissimilarity matrix over clusters
#'
#' Calls the compiled `cpp_partial_sums()` (`src/relational.cpp`);
#' `partial_sums_r()` and `weighted_partial_sums_r()` are the R reference
#' versions, which describe the results.
#'
#' @inheritParams partial_sums_r
#' @returns As `partial_sums_r()`.
#' @noRd
partial_sums <- function(cluster, nclust, diss) {
  cpp_partial_sums(
    as.integer(cluster), as.integer(nclust), as.matrix(diss),
    double(0)
  )
}

#' @rdname partial_sums
#' @noRd
weighted_partial_sums <- function(cluster, nclust, diss, weights) {
  cpp_partial_sums(
    as.integer(cluster), as.integer(nclust), as.matrix(diss),
    as.double(weights)
  )
}

#' Best matching units of dissimilarity data
#'
#' Uses the relational formula: the squared dissimilarity between
#' observation \eqn{i} and the prototype of coefficients \eqn{\alpha} is
#' \eqn{(D\alpha)_i - \frac{1}{2}\alpha^T D \alpha}{(D alpha)[i] - alpha' D
#' alpha / 2}, for prototypes whose coefficients sum to one.
#'
#' @param prototypes the matrix of the coefficients of the prototypes, one
#'   prototype per row.
#' @param diss the square matrix of the squared dissimilarities.
#' @param weights optional weights of the observations.
#' @returns A list with components `clusters`, the best matching unit of each
#'   observation, `error`, the (weighted) mean of the squared dissimilarities
#'   between the observations and the prototypes of their best matching
#'   units, `squared`, these squared dissimilarities (negative values
#'   replaced by zero), `Dalpha`, `diss %*% t(prototypes)`, and `nf`, half
#'   the squared norms of the prototypes.
#' @noRd
relational_bmu <- function(prototypes, diss, weights) {
  ## first compute the base distances
  d_alpha <- tcrossprod(diss, prototypes)
  ## then the normalisation factor
  ## can we do this faster?
  nf <- double(nrow(prototypes))
  for (i in seq_along(nf)) {
    nf[i] <- 0.5 * c(prototypes[i, ] %*% d_alpha[, i])
  }
  distances <- sweep(d_alpha, 2, nf, "-")
  ## without the names of the observations, which the following assignments
  ## do not have: they are compared with this one
  clusters <- unname(apply(distances, 1, which.min))
  squared <- relational_keep_positive(
    distances[cbind(seq_along(clusters), clusters)]
  )
  if (missing(weights) || is.null(weights)) {
    error <- mean(squared)
  } else {
    error <- sum(weights * squared) / sum(weights)
  }
  list(
    clusters = clusters, error = error, squared = squared, Dalpha = d_alpha,
    nf = nf
  )
}


#' Best and second best matching units of dissimilarity data
#'
#' @param d_alpha,nf the quantities computed by `relational_bmu()`.
#' @returns A list with components `winners`, a two-column matrix with the
#'   best and second best matching units of each observation, and `error`,
#'   the squared dissimilarity between each observation and the prototype of
#'   its best matching unit.
#' @noRd
relational_second_bmu <- function(d_alpha, nf) {
  distances <- sweep(d_alpha, 2, nf, "-")
  winners <- ordered_winners(distances)
  error <- relational_keep_positive(
    distances[cbind(seq_len(nrow(winners)), winners[, 1])]
  )
  list(winners = winners, error = error)
}

#' @rdname relational_som_stepwise
#' @noRd
relational_som_continuous <- function(somgrid, diss, prototypes,
                                      weights, control) {
  tr <- trace_recorder(control$keep_history)
  ## a round of initialisation is needed
  bmus <- relational_bmu(prototypes, diss, weights)
  robust <- robust_update(bmus$squared, weights, control)
  state <- prototype_state(prototypes, t(bmus$Dalpha), bmus$nf)
  classif <- bmus$clusters
  tr$add(1, control$radii[1], 1, bmus$error, FALSE,
    prototypes = state$prototypes
  )
  nv <- neighborhood(somgrid, control$radii[1], control$kernel.fun,
    normalised = control$normalised
  )
  for (i in seq_along(control$radii)[-1]) {
    ## assignment
    bmus <- relational_step(
      classif, somgrid$size, diss, nv, weights, state, robust$update
    )
    robust <- robust_update(bmus$squared, weights, control)
    state <- bmus$state
    nclassif <- bmus$clusters
    no_change <- identical(classif, nclassif)
    classif <- nclassif
    tr$add(i, control$radii[i], 1, bmus$error, no_change,
      prototypes = state$prototypes
    )
    nv <- neighborhood(somgrid, control$radii[i],
      control$kernel.fun,
      normalised = control$normalised
    )
  }
  ## final assignment to the updated prototypes (#55)
  bmus <- relational_step(
    classif, somgrid$size, diss, nv, weights, state, robust$update
  )
  robust <- robust_update(bmus$squared, weights, control)
  tr$add(
    length(control$radii), control$radii[length(control$radii)], NA,
    bmus$error, identical(classif, bmus$clusters),
    prototypes = bmus$state$prototypes
  )
  classif <- bmus$clusters
  prototypes <- bmus$state$prototypes
  d_alpha <- tcrossprod(diss, prototypes)
  ## this is slow
  nf <- 0.5 * diag(prototypes %*% d_alpha)
  list(
    prototypes = prototypes, unit = classif, trace = tr$get(),
    history = tr$history(),
    cache = list(Dalpha = d_alpha, nf = nf), robust_weights = robust$rho
  )
}

#' Relational SOM training loops
#'
#' `relational_som_stepwise()` runs the `"stepwise"` annealing mode and
#' `relational_som_continuous()` the `"continuous"` mode, with
#' the partial sums of `fast_relational_bmu()`, as the compiled loop of the
#' numerical SOM: the fitted map holds the prototypes to which the
#' observations were last assigned. Only the single assignment rule is
#' implemented (`fit_som()` checks it). `relational_som_r()` is the direct
#' R reference version.
#'
#' @param somgrid the prior structure, with its `dist` component.
#' @param diss the square matrix of the squared dissimilarities.
#' @param prototypes the matrix of the coefficients of the initial
#'   prototypes, which sum to one.
#' @param weights optional weights of the observations.
#' @param control the training parameters given by `model_control()`.
#' With the robust updates of `som_batch()`, each update weights the
#' observations by their robust weights, computed from the previous
#' assignment by `robust_update()`, as the compiled loop.
#'
#' @returns A list with components `prototypes`, `unit`, `trace` (see
#'   `fit.som_model()`), `cache`, a list with `Dalpha`, the matrix `diss
#'   %*% t(prototypes)`, and `nf`, half the squared norms of the prototypes,
#'   both reused by the relational formula, and `robust_weights`, the
#'   robust weights computed from the last assignment (`NULL` without
#'   robust updates).
#' @noRd
relational_som_stepwise <- function(somgrid, diss, prototypes, weights,
                                    control) {
  tr <- trace_recorder(control$keep_history)
  nradii <- length(control$radii)
  classif <- rep(NA, nrow(diss))
  old_classif <- classif
  nv <- neighborhood(somgrid, control$radii[1], control$kernel.fun,
    normalised = control$normalised
  )
  for (i in seq_len(nradii)) {
    for (j in seq_len(control$max.iter)) {
      ## assignment: to the initial prototypes in the first epoch, then to the
      ## prototypes defined by the current assignment (there is no
      ## representation phase)
      if (i == 1 && j == 1) {
        bmus <- relational_bmu(prototypes, diss, weights)
        state <- prototype_state(prototypes, t(bmus$Dalpha), bmus$nf)
      } else {
        bmus <- relational_step(
          classif, somgrid$size, diss, nv, weights, state, robust$update
        )
        state <- bmus$state
      }
      previous_robust <- if (j > 1) robust
      robust <- robust_update(bmus$squared, weights, control)
      nclassif <- bmus$clusters
      no_change <- identical(classif, nclassif) &&
        robust_settled(previous_robust, robust, control)
      ## a k-means goes on, as the compiled code: its error decreases
      has_loop <- !control$kmeans && identical(old_classif, nclassif)
      old_classif <- classif
      classif <- nclassif
      tr$add(i, control$radii[i], j, bmus$error, no_change, has_loop,
        prototypes = state$prototypes
      )
      ## next radius when the partition is stable or oscillates, or after
      ## max.iter epochs
      if (no_change || has_loop || j == control$max.iter) {
        if (i < nradii) {
          nv <- neighborhood(somgrid, control$radii[i + 1],
            control$kernel.fun,
            normalised = control$normalised
          )
        }
        break
      }
    }
  }
  if (!no_change && control$kmeans) {
    ## the last epoch of a k-means is complete, the update included
    bmus <- relational_step(
      classif, somgrid$size, diss, nv, weights, state, robust$update
    )
    state <- bmus$state
    previous_robust <- robust
    robust <- robust_update(bmus$squared, weights, control)
    no_change <- identical(classif, bmus$clusters) &&
      robust_settled(previous_robust, robust, control)
    classif <- bmus$clusters
    tr$add(nradii, control$radii[nradii], NA, bmus$error, no_change,
      prototypes = state$prototypes
    )
  } else if (!no_change) {
    ## the compiled code assigns the observations once more when the last
    ## epoch changed the partition: the prototypes have not changed since,
    ## so this final assignment is stable
    tr$add(nradii, control$radii[nradii], NA, bmus$error, TRUE,
      prototypes = state$prototypes
    )
  }
  ## the prototypes of the last assignment, defined by the previous one (or
  ## the initial ones after a single epoch)
  prototypes <- state$prototypes
  d_alpha <- tcrossprod(diss, prototypes)
  ## this is slow
  nf <- 0.5 * diag(prototypes %*% d_alpha)
  list(
    prototypes = prototypes, unit = classif, trace = tr$get(),
    history = tr$history(),
    cache = list(Dalpha = d_alpha, nf = nf), robust_weights = robust$rho
  )
}


#' @rdname fit_som
#' @noRd
#' @export
fit_som.dist <- function(data, model, weights, keep_data, keep_history,
                         verbose, call) {
  if (model$assignment != "single") {
    abort_assignment(model$assignment, "dissimilarity data", call = call)
  }
  check_not_adaptive(model$algorithm, "dissimilarity data", call = call)
  control <- model_control(model, keep_history)
  init <- compute_init(model$init, data, model$grid, weights, call = call)
  prototypes <- init$prototypes
  if (inherits(model$algorithm, "som_median")) {
    result <- median_som(model$grid, data, prototypes, weights, control)
    if (verbose) {
      report_training(result$trace, model)
    }
    map <- new_som_fit(model, result$prototypes, result$unit, result$trace,
      data = if (keep_data) data, weights = weights,
      cache = result$cache, history = result$history,
      class = "som_relational"
    )
    map$medians <- result$medians
    return(map)
  }
  if (is.null(init$D)) {
    diss <- as.matrix(data^2, diag = 0)
  } else {
    diss <- init$D
  }
  prototypes <- complete_initial_coefficients(prototypes, verbose)
  result <- with_negative_summary(
    if (inherits(model$algorithm, "som_online")) {
      online_som_coefficients(
        model$grid, diss, prototypes, weights, model, keep_history,
        type = "relational"
      )
    } else {
      switch(control$mode,
        "stepwise" = relational_som_stepwise(
          model$grid, diss, prototypes, weights, control
        ),
        "continuous" = relational_som_continuous(
          model$grid, diss, prototypes, weights, control
        )
      )
    },
    call = call
  )
  if (verbose) {
    report_training(result$trace, model)
  }
  map <- new_som_fit(model, result$prototypes, result$unit, result$trace,
    data = if (keep_data) data, weights = weights,
    cache = result$cache, history = result$history, class = "som_relational"
  )
  map$robust_weights <- result$robust_weights
  map
}
