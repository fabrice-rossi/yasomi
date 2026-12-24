#' Best and second best matching units of kernel data
#'
#' @param prototypes the matrix of the coefficients of the prototypes, one
#'   prototype per row.
#' @param K the kernel matrix.
#' @returns A list with components `clusters`, the best matching unit of each
#'   observation, `error`, the squared distance in the feature space between
#'   each observation and the prototype of its best matching unit, `pnorms`,
#'   the squared norms of the prototypes, and `winners`, a two-column matrix
#'   with the best and second best matching units of each observation.
#' @noRd
kernelsomsecondbmu <- function(prototypes, K) {
  kp <- tcrossprod(K, prototypes)
  pnorms <- double(nrow(prototypes))
  for (i in seq_along(pnorms)) {
    pnorms[i] <- c(prototypes[i, ] %*% kp[, i])
  }
  predistances <- sweep(-2 * kp, 2, pnorms, "+")
  winners <- ordered_winners(predistances)
  bmu <- winners[, 1]
  error <- predistances[cbind(seq_along(bmu), bmu)] + diag(K)
  list(clusters = bmu, error = error, pnorms = pnorms, winners = winners)
}

#' Best matching units of the next kernel prototypes
#'
#' The kernel version of `fast_relational_bmu()`: computes the best matching
#' units of the observations for the prototypes defined by the batch update
#' of a kernel SOM from a cluster assignment, from partial sums of the kernel
#' matrix over the clusters. `weighted_fast_kernel_bmu()` weights the
#' observations.
#'
#' @param cluster the current cluster of each observation.
#' @param nclust the number of units.
#' @param K the kernel matrix.
#' @param nv the square matrix of the neighbourhood influences (see
#'   `neighborhood()`).
#' @param weights the weights of the observations.
#' @param previous the state of the previous assignment (see
#'   `prototype_state()`), whose prototypes are kept by the units whose
#'   neighbourhood holds no observation.
#' @param update_weights the weights of the observations in the update,
#'   those of the robust updates (see `robust_update()`).
#' @returns A list with components `clusters`, the new best matching units,
#'   `error`, the (weighted) mean of the squared distances in the feature
#'   space between the observations and the prototypes of their best matching
#'   units, `squared`, these squared distances, and `state`, the state of
#'   this assignment (see `prototype_state()`): the coefficients of the
#'   prototypes, their inner products with the observations (one row per
#'   unit) and their squared norms.
#' @noRd
fast_kernel_bmu <- function(cluster, nclust, K, nv, previous) {
  ps <- partial_sums(cluster, nclust, K)
  csize <- table(factor(cluster, levels = 1:nclust))
  normed <- nv %*% csize
  empty <- c(normed) == 0
  nvnormed <- sweep(nv, 1, normed, "/")
  nvnormed[empty, ] <- 0
  inner_products <- nvnormed %*% ps$ps
  interm <- tcrossprod(ps$bips, nvnormed)
  pnorms <- double(nclust)
  for (i in 1:nclust) {
    pnorms[i] <- c(nvnormed[i, ] %*% interm[, i])
  }
  kept <- keep_empty_prototypes(inner_products, pnorms, empty, previous)
  inner_products <- kept$inner
  pnorms <- kept$norms
  predistances <- sweep(-2 * inner_products, 1, pnorms, "+")
  bmu <- apply(predistances, 2, which.min)
  squared <- predistances[cbind(bmu, seq_along(bmu))] + diag(K)
  error <- mean(squared)
  list(
    clusters = bmu, error = error, squared = squared,
    state = prototype_state(
      assignment_prototypes(nv, cluster, NULL, previous$prototypes),
      inner_products, pnorms
    )
  )
}

#' @rdname fast_kernel_bmu
#' @noRd
weighted_fast_kernel_bmu <- function(cluster, nclust, K, nv, weights,
                                     previous, update_weights = weights) {
  ps <- weighted_partial_sums(cluster, nclust, K, update_weights)
  csize <- tapply(update_weights, factor(cluster, levels = 1:nclust), sum)
  csize[is.na(csize)] <- 0
  normed <- nv %*% csize
  empty <- c(normed) == 0
  nvnormed <- sweep(nv, 1, normed, "/")
  nvnormed[empty, ] <- 0
  inner_products <- nvnormed %*% ps$ps
  interm <- tcrossprod(ps$bips, nvnormed)
  pnorms <- double(nclust)
  for (i in 1:nclust) {
    pnorms[i] <- c(nvnormed[i, ] %*% interm[, i])
  }
  kept <- keep_empty_prototypes(inner_products, pnorms, empty, previous)
  inner_products <- kept$inner
  pnorms <- kept$norms
  predistances <- sweep(-2 * inner_products, 1, pnorms, "+")
  bmu <- apply(predistances, 2, which.min)
  squared <- predistances[cbind(bmu, seq_along(bmu))] + diag(K)
  error <- sum(weights * squared) / sum(weights)
  list(
    clusters = bmu, error = error, squared = squared,
    state = prototype_state(
      assignment_prototypes(nv, cluster, update_weights, previous$prototypes),
      inner_products, pnorms
    )
  )
}

#' One assignment of a kernel SOM after a batch update
#'
#' Chooses between `fast_kernel_bmu()` and `weighted_fast_kernel_bmu()`:
#' the robust updates weight the update by `update_weights`, and the error
#' by `weights`.
#'
#' @inheritParams weighted_fast_kernel_bmu
#' @param weights the weights of the observations, or `NULL`.
#' @param update_weights the weights of the update, `NULL` without robust
#'   updates.
#' @returns As `fast_kernel_bmu()`.
#' @noRd
kernel_step <- function(cluster, nclust, K, nv, weights, previous,
                        update_weights) {
  if (!is.null(update_weights)) {
    weighted_fast_kernel_bmu(
      cluster, nclust, K, nv, weights %||% rep(1, length(cluster)),
      previous, update_weights
    )
  } else if (is.null(weights)) {
    fast_kernel_bmu(cluster, nclust, K, nv, previous)
  } else {
    weighted_fast_kernel_bmu(cluster, nclust, K, nv, weights, previous)
  }
}


#' Kernel SOM training loops
#'
#' `kernel_som_stepwise()` runs the `"stepwise"` annealing mode and
#' `kernel_som_continuous()` the `"continuous"` mode, with the
#' partial sums of `fast_kernel_bmu()`, as the compiled loop of the
#' numerical SOM: the fitted map holds the prototypes to which the
#' observations were last assigned. Only the single assignment rule is
#' implemented (`fit_som()` checks it).
#'
#' @param somgrid the prior structure, with its `dist` component.
#' @param K the kernel matrix.
#' @param prototypes the matrix of the coefficients of the initial
#'   prototypes.
#' @param weights optional weights of the observations.
#' @param control the training parameters given by `model_control()`.
#' With the robust updates of `som_batch()`, each update weights the
#' observations by their robust weights, computed from the previous
#' assignment by `robust_update()`, as the compiled loop.
#'
#' @returns A list with components `prototypes`, `unit`, `trace` (see
#'   `fit.som_model()`), `cache`, a list with `Kp`, the inner products
#'   between the observations and the prototypes, and `pnorms`, the squared
#'   norms of the prototypes, and `robust_weights`, the robust weights
#'   computed from the last assignment (`NULL` without robust updates).
#' @noRd
kernel_som_stepwise <- function(somgrid, K, prototypes, weights, control) {
  tr <- trace_recorder(control$keep_history)
  nradii <- length(control$radii)
  classif <- rep(NA, nrow(K))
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
        bmus <- kernel_bmu(prototypes, K, weights)
        state <- prototype_state(prototypes, t(bmus$Kp), bmus$pnorms)
      } else {
        bmus <- kernel_step(
          classif, somgrid$size, K, nv, weights, state, robust$update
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
    bmus <- kernel_step(
      classif, somgrid$size, K, nv, weights, state, robust$update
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
  kp <- tcrossprod(K, prototypes)
  pnorms <- double(nrow(prototypes))
  for (i in seq_along(pnorms)) {
    pnorms[i] <- c(prototypes[i, ] %*% kp[, i])
  }
  list(
    prototypes = prototypes, unit = classif, trace = tr$get(),
    history = tr$history(),
    cache = list(Kp = kp, pnorms = pnorms), robust_weights = robust$rho
  )
}

#' @rdname kernel_som_stepwise
#' @noRd
kernel_som_continuous <-
  function(somgrid, K, prototypes, weights, control) {
    tr <- trace_recorder(control$keep_history)
    ## a round of initialisation is needed
    bmus <- kernel_bmu(prototypes, K, weights)
    robust <- robust_update(bmus$squared, weights, control)
    state <- prototype_state(prototypes, t(bmus$Kp), bmus$pnorms)
    classif <- bmus$clusters
    tr$add(1, control$radii[1], 1, bmus$error, FALSE,
      prototypes = state$prototypes
    )
    ## no representation phase is needed
    nv <- neighborhood(somgrid, control$radii[1], control$kernel.fun,
      normalised = control$normalised
    )
    for (i in seq_along(control$radii)[-1]) {
      ## assignment
      bmus <- kernel_step(
        classif, somgrid$size, K, nv, weights, state, robust$update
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
    bmus <- kernel_step(
      classif, somgrid$size, K, nv, weights, state, robust$update
    )
    robust <- robust_update(bmus$squared, weights, control)
    tr$add(
      length(control$radii), control$radii[length(control$radii)], NA,
      bmus$error, identical(classif, bmus$clusters),
      prototypes = bmus$state$prototypes
    )
    classif <- bmus$clusters
    prototypes <- bmus$state$prototypes
    kp <- tcrossprod(K, prototypes)
    pnorms <- double(nrow(prototypes))
    for (i in seq_along(pnorms)) {
      pnorms[i] <- c(prototypes[i, ] %*% kp[, i])
    }
    list(
      prototypes = prototypes, unit = classif, trace = tr$get(),
      history = tr$history(),
      cache = list(Kp = kp, pnorms = pnorms), robust_weights = robust$rho
    )
  }

#' Best matching units of kernel data
#'
#' @param prototypes the matrix of the coefficients of the prototypes, one
#'   prototype per row.
#' @param K the kernel matrix.
#' @param weights optional weights of the observations.
#' @returns A list with components `clusters`, the best matching unit of each
#'   observation, `error`, the (weighted) mean of the squared distances in
#'   the feature space between the observations and the prototypes of their
#'   best matching units, `squared`, these squared distances, `Kp`, `K %*%
#'   t(prototypes)`, and `pnorms`, the squared norms of the prototypes.
#' @noRd
kernel_bmu <- function(prototypes, K, weights) {
  ### FIXME: rename and share with kmeans
  kp <- tcrossprod(K, prototypes)
  pnorms <- double(nrow(prototypes))
  for (i in seq_along(pnorms)) {
    pnorms[i] <- c(prototypes[i, ] %*% kp[, i])
  }
  predistances <- sweep(-2 * kp, 2, pnorms, "+")
  ## without the names of the observations, as in relational_bmu()
  bmu <- unname(apply(predistances, 1, which.min))
  squared <- predistances[cbind(seq_along(bmu), bmu)] + diag(K)
  if (missing(weights) || is.null(weights)) {
    error <- mean(squared)
  } else {
    error <- sum(weights * squared) / sum(weights)
  }
  list(
    clusters = bmu, error = error, squared = squared, Kp = kp,
    pnorms = pnorms
  )
}

#' @rdname fit_som
#' @noRd
#' @export
fit_som.kernel_matrix <- function(data, model, weights, keep_data,
                                  keep_history, verbose, call) {
  if (inherits(model$algorithm, "som_median")) {
    abort_median(data, call)
  }
  if (model$assignment != "single") {
    abort_assignment(model$assignment, "kernel data", call = call)
  }
  check_not_adaptive(model$algorithm, "kernel data", call = call)
  control <- model_control(model, keep_history)
  prototypes <- compute_init(model$init, data, model$grid, weights,
    call = call
  )$prototypes
  result <- if (inherits(model$algorithm, "som_online")) {
    online_som_coefficients(
      model$grid, unclass(data), prototypes, weights, model, keep_history,
      type = "kernel"
    )
  } else {
    switch(control$mode,
      "stepwise" = kernel_som_stepwise(
        model$grid, data,
        prototypes, weights, control
      ),
      "continuous" = kernel_som_continuous(
        model$grid, data, prototypes, weights, control
      )
    )
  }
  if (verbose) {
    report_training(result$trace, model)
  }
  map <- new_som_fit(model, result$prototypes, result$unit, result$trace,
    data = if (keep_data) data, weights = weights,
    cache = result$cache, history = result$history, class = "som_kernel"
  )
  map$robust_weights <- result$robust_weights
  map
}
