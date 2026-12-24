## Reference cases: the data, the settings and the calls used to record the
## outputs of the original implementation in fixtures/reference.rds (see
## fixtures/make-reference.R). When the API changes, update the calls here,
## never the recorded outputs.

#' Data of the reference cases
#'
#' A training set and a test set extracted from the iris data, scaled with
#' the centre and scale of the training set, and integer weights.
#'
#' @returns A list with `train`, `test` (matrices without attributes) and
#'   `weights`.
#' @noRd
reference_data <- function() {
  iris_num <- as.matrix(datasets::iris[, 1:4])
  train <- iris_num[seq(1, 150, by = 3), ]
  test <- iris_num[seq(2, 150, by = 6), ]
  center <- colMeans(train)
  scale <- apply(train, 2, stats::sd)
  train <- unname(sweep(sweep(train, 2, center), 2, scale, "/"))
  test <- unname(sweep(sweep(test, 2, center), 2, scale, "/"))
  list(train = train, test = test, weights = rep(1:3, length.out = nrow(train)))
}

#' Prior structures of the reference cases
#'
#' @returns A named list of grids.
#' @noRd
reference_grids <- function() {
  list(
    hex = som_grid(4, 3, topology = "hexagonal"),
    rect = som_grid(3, 3, topology = "rectangular")
  )
}

#' Settings of the reference cases
#'
#' Full factorial design of data type, annealing mode, neighbourhood kernel,
#' assignment rule and weights, on each grid (the hexagonal one with a power
#' decrease of the radius, the rectangular one with a linear decrease), plus
#' cases where the normalisation of the kernel is not the default one, and
#' cases initialised by `fit()` itself (PCA, or random with a fixed seed)
#' rather than from given prototypes.
#'
#' @returns A data frame with one case per row and a unique `id`.
#' @noRd
reference_cases <- function() {
  design <- expand.grid(
    type = c("numeric", "relational", "kernel"),
    mode = c("continuous", "stepwise"),
    kernel = c("gaussian", "linear", "zeroone"),
    assignment = c("single", "heskes"),
    weighted = c(FALSE, TRUE),
    grid = c("hex", "rect"),
    stringsAsFactors = FALSE
  )
  design$normalised <- design$assignment == "heskes"
  extra <- expand.grid(
    type = c("numeric", "relational", "kernel"),
    mode = c("continuous", "stepwise"),
    kernel = "gaussian",
    assignment = c("single", "heskes"),
    weighted = FALSE,
    grid = "hex",
    stringsAsFactors = FALSE
  )
  extra$normalised <- extra$assignment != "heskes"
  cases <- rbind(design, extra)
  cases$init <- "given"
  inits <- expand.grid(
    type = c("numeric", "relational", "kernel"),
    mode = c("continuous", "stepwise"),
    kernel = "gaussian",
    assignment = "single",
    weighted = c(FALSE, TRUE),
    grid = "hex",
    normalised = FALSE,
    init = c("pca", "random"),
    stringsAsFactors = FALSE
  )
  cases <- rbind(cases, inits)
  cases$decrease <- ifelse(cases$grid == "hex", "power", "linear")
  cases$id <- with(cases, paste(type, mode, kernel, assignment,
    ifelse(weighted, "weighted", "unweighted"), grid,
    ifelse(normalised, "normalised", "raw"), init,
    sep = "-"
  ))
  stopifnot(!anyDuplicated(cases$id))
  cases
}

#' Data of a reference case in the representation of its type
#'
#' @param type `"numeric"`, `"relational"` or `"kernel"`.
#' @param data the result of `reference_data()`.
#' @returns The training data as a matrix, a `dist` object or a kernel
#'   matrix.
#' @noRd
reference_typed_data <- function(type, data = reference_data()) {
  switch(type,
    numeric = data$train,
    relational = stats::dist(data$train),
    kernel = as_kernel_matrix(tcrossprod(data$train))
  )
}

#' Initial prototypes of a reference case
#'
#' Evenly spaced training points, as vectors (numeric data) or as
#' coefficient matrices (relational and kernel data).
#'
#' @param type `"numeric"`, `"relational"` or `"kernel"`.
#' @param grid a grid.
#' @param data the result of `reference_data()`.
#' @returns A matrix with one prototype per row.
#' @noRd
reference_prototypes <- function(type, grid, data = reference_data()) {
  n <- nrow(data$train)
  rows <- round(seq(1, n, length.out = grid$size))
  if (type == "numeric") {
    data$train[rows, ]
  } else {
    coefs <- matrix(0, nrow = grid$size, ncol = n)
    coefs[cbind(seq_len(grid$size), rows)] <- 1
    coefs
  }
}

#' Fit the map of a reference case
#'
#' The cases are described with the vocabulary of yasomi 0.3, in which they
#' were recorded (annealing `mode`, `kernel` with `"zeroone"`, `init` with
#' `"random"` for random observations).
#'
#' @param case a row of `reference_cases()`.
#' @returns The fitted map.
#' @noRd
reference_fit <- function(case) {
  data <- reference_data()
  grid <- reference_grids()[[case$grid]]
  init <- switch(case$init,
    given = som_init_given(reference_prototypes(case$type, grid, data)),
    pca = reference_pca_init(case),
    random = som_init_random("observations")
  )
  model <- som_model(grid,
    neighbourhood = reference_neighbourhood(case$kernel),
    assignment = case$assignment,
    normalised = case$normalised,
    decrease = case$decrease,
    algorithm = som_batch(case$mode),
    init = init
  )
  if (case$init == "random") {
    set.seed(42)
  }
  fit(model, reference_typed_data(case$type, data),
    weights = if (case$weighted) data$weights
  )
}

#' Neighbourhood of a reference case
#'
#' @param kernel the neighbourhood kernel, with the names of yasomi 0.3.
#' @returns The name of the neighbourhood in `som_model()`.
#' @noRd
reference_neighbourhood <- function(kernel) {
  if (kernel == "zeroone") "zero_one" else kernel
}

#' New data of a reference case in the representation of its type
#'
#' @param type `"numeric"`, `"relational"` or `"kernel"`.
#' @param data the result of `reference_data()`.
#' @returns A list with the arguments `new_data` (and `new_data_norms` for
#'   kernel data) of `predict()` and of the quality measures.
#' @noRd
reference_newdata <- function(type, data = reference_data()) {
  switch(type,
    numeric = list(new_data = data$test),
    relational = list(new_data = cross_distances(data$train, data$test)),
    kernel = list(
      new_data = tcrossprod(data$train, data$test),
      new_data_norms = rowSums(data$test^2)
    )
  )
}

#' Outputs of a fitted map recorded for a reference case
#'
#' The paths of Kaski and Lagus' error measure of yasomi 0.3 joined the
#' diagonal units of a rectangular grid: they are now computed with
#' `diagonals = TRUE` (#114), the default being the direct neighbours.
#'
#' @param fit a fitted map.
#' @param case a row of `reference_cases()`.
#' @returns A named list of outputs.
#' @noRd
reference_outputs <- function(fit, case) {
  newdata <- reference_newdata(case$type)
  list(
    prototypes = fit$prototypes,
    # yasomi 0.3 gave doubles for the numerical maps (compiled code) and
    # integers for the others (R loops)
    classif = if (case$type == "numeric") as.double(fit$unit) else fit$unit,
    errors = fit$trace$error,
    radii = fit$model$radii,
    quantisation = reference_try(quantisation_error(fit)),
    kaski_lagus = reference_try(kaski_lagus_error(fit, diagonals = TRUE)),
    prediction = reference_try(legacy_prediction(fit, newdata, case$type)),
    quantisation_new = reference_try(
      do.call(quantisation_error, c(list(fit), newdata))
    ),
    kaski_lagus_new = reference_try(
      do.call(kaski_lagus_error, c(list(fit), newdata, diagonals = TRUE))
    ),
    prototype_distances = reference_try(
      legacy_prototype_distances(prototype_distances(fit))
    )
  )
}

#' Convert a prediction to the format of the reference
#'
#' yasomi 0.3 returned from `predict()` a list with the best matching unit
#' of each new observation (`classif`), the quantisation error of the new
#' data (`error`) and, for relational and kernel maps, the squared distances
#' between the prototypes and the new observations (`distances`, one row per
#' unit for relational maps, one row per observation for kernel maps).
#'
#' @param fit a fitted map.
#' @param newdata the result of `reference_newdata()`.
#' @param type the type of the data.
#' @returns The prediction in the format of yasomi 0.3.
#' @noRd
legacy_prediction <- function(fit, newdata, type) {
  pred <- do.call(predict, c(list(fit), newdata))
  result <- list(
    classif = if (type == "numeric") as.double(pred$.unit) else pred$.unit,
    error = mean(pred$.distance^2)
  )
  if (type == "relational") {
    result$distances <- t(relational_cross_distances(fit, newdata$new_data))
  } else if (type == "kernel") {
    result$distances <- kernel_cross_distances(
      fit, newdata$new_data, newdata$new_data_norms
    )
  }
  result
}

#' Distances between the prototypes of neighbouring units
#'
#' @param x an object of class `"som_prototype_dist"`.
#' @returns A matrix with one row per unit and one column per possible
#'   neighbour (8 for a rectangular grid, 6 for a hexagonal one), holding the
#'   distances between the prototype of the unit and the prototypes of its
#'   neighbours (`NA` for the missing neighbours of units on the border of
#'   the grid): the representation of yasomi 0.3, used by its u-matrix and
#'   recorded by the reference outputs.
#' @noRd
neighbour_distances <- function(x) {
  sg <- attr(x, "grid")
  full <- matrix(0, sg$size, sg$size)
  full[lower.tri(full)] <- unclass(x)
  full <- full + t(full)
  pd <- function(i, j, k, l) {
    full[i + (j - 1) * sg$xdim, k + (l - 1) * sg$xdim]
  }
  if (sg$topology == "rectangular") {
    ## column major
    distances <- matrix(NA, nrow = sg$size, ncol = 8)
    pos <- 1
    for (j in 1:sg$ydim) {
      for (i in 1:sg$xdim) {
        ## right
        if (i < sg$xdim) {
          distances[pos, 1] <- pd(i, j, i + 1, j)
        }
        ## lower right
        if (j < sg$ydim && i < sg$xdim) {
          distances[pos, 2] <- pd(i, j, i + 1, j + 1)
        }
        ## below neighbor
        if (j < sg$ydim) {
          distances[pos, 3] <- pd(i, j, i, j + 1)
        }
        ## lower left
        if (j < sg$ydim && i > 1) {
          distances[pos, 4] <- pd(i, j, i - 1, j + 1)
        }
        ## left
        if (i > 1) {
          distances[pos, 5] <- distances[pos - 1, 1]
        }
        ## upper left
        if (i > 1 && j > 1) {
          distances[pos, 6] <- distances[pos - 1 - sg$xdim, 2]
        }
        ## above
        if (j > 1) {
          distances[pos, 7] <- distances[pos - sg$xdim, 3]
        }
        ## upper right
        if (j > 1 && i < sg$xdim) {
          distances[pos, 8] <- distances[pos + 1 - sg$xdim, 4]
        }
        pos <- pos + 1
      }
    }
  } else {
    ## column major
    distances <- matrix(NA, nrow = sg$size, ncol = 6)
    pos <- 1
    for (j in 1:sg$ydim) {
      for (i in 1:sg$xdim) {
        ## right
        if (i < sg$xdim) {
          distances[pos, 1] <- pd(i, j, i + 1, j)
        }
        if (j %% 2 == 1) {
          if (j < sg$ydim) {
            ## below right
            distances[pos, 2] <- pd(i, j, i, j + 1)
            ## below left
            if (i > 1) {
              distances[pos, 3] <- pd(i, j, i - 1, j + 1)
            }
          }
          if (j > 1) {
            ## upper right
            distances[pos, 6] <- distances[pos - sg$xdim, 3]
            ## upper left
            if (i > 1) {
              distances[pos, 5] <- distances[pos - sg$xdim - 1, 2]
            }
          }
        } else {
          if (j < sg$ydim) {
            ## below left
            distances[pos, 3] <- pd(i, j, i, j + 1)
            ## below right
            if (i < sg$xdim) {
              distances[pos, 2] <- pd(i, j, i + 1, j + 1)
            }
          }
          if (j > 1) {
            ## upper left
            distances[pos, 5] <- distances[pos - sg$xdim, 2]
            ## upper right
            if (i < sg$xdim) {
              distances[pos, 6] <- distances[pos - sg$xdim + 1, 3]
            }
          }
        }
        ## left
        if (i > 1) {
          distances[pos, 4] <- distances[pos - 1, 1]
        }
        pos <- pos + 1
      }
    }
  }
  distances
}

#' Convert prototype distances to the format of the reference
#'
#' yasomi 0.3 recorded the distances between the prototypes of neighbouring
#' units only, in a list with the matrix of these distances (`pdist`) and
#' the prior structure, whose topology was in a `topo` component (its
#' distances were always Euclidean, without a `distance` component, and it
#' never wrapped, without a `wrap` component).
#'
#' @param pd the result of `prototype_distances()`.
#' @returns `pd` in the format of yasomi 0.3.
#' @noRd
legacy_prototype_distances <- function(pd) {
  grid <- attr(pd, "grid")
  grid$distance <- NULL
  grid$wrap <- NULL
  names(grid)[names(grid) == "topology"] <- "topo"
  list(pdist = neighbour_distances(pd), somgrid = grid)
}

#' Correct the reference outputs of the bugs fixed since yasomi 0.3
#'
#' The outputs recorded by yasomi 0.3 are never changed: a deliberate change
#' of behaviour is applied here to the expected outputs of the affected
#' cases, from the other recorded outputs where possible.
#'
#' - #28: Kaski and Lagus' error measure on new data used, for relational and
#'   kernel maps, the quantisation error of all the new data instead of the
#'   distance of each new observation to its prototype. The corrected value
#'   is computed from the recorded distances between the prototypes and the
#'   new observations, and from the shortest path lengths between the units
#'   of the current map (whose prototype distances are checked separately).
#' - #55: the continuous annealing ended without a final assignment when the
#'   last epoch did not change the partition, although the prototypes were
#'   updated after it, so that some observations were not assigned to their
#'   best matching unit. The training now always ends with an assignment:
#'   for these cases (the recorded errors have one value per radius), the
#'   units, the error of the final assignment (appended to the errors) and
#'   the quantisation error are computed from the recorded prototypes, which
#'   do not change (ties between units, broken by rounding, as the current
#'   code breaks them).
#'
#' @param expected the recorded outputs of a reference case.
#' @param fit the map fitted by the current code.
#' @param case a row of `reference_cases()`.
#' @returns `expected`, corrected.
#' @noRd
reference_corrections <- function(expected, fit, case) {
  no_final <- length(expected$errors) == length(expected$radii)
  if (case$mode == "continuous" && no_final) {
    final <- reference_final_assignment(expected$prototypes, case, fit$unit)
    expected$classif <- if (case$type == "numeric") {
      as.double(final$unit)
    } else {
      final$unit
    }
    expected$errors <- c(expected$errors, final$error)
    expected$quantisation <- final$error
  }
  if (case$type != "numeric" &&
    !inherits(expected$kaski_lagus_new, "reference_error")) {
    distances <- expected$prediction$distances
    if (case$type == "relational") {
      distances <- t(distances)
    }
    winners <- t(apply(distances, 1, order)[1:2, , drop = FALSE])
    quant <- sqrt(pmax(distances[cbind(seq_len(nrow(winners)), winners[, 1])], 0))
    path <- as.matrix(prototype_distances(fit), path = TRUE, diagonals = TRUE)
    expected$kaski_lagus_new <- mean(quant + path[winners])
  }
  expected
}

#' Reference cases with emptied units (#26)
#'
#' yasomi 0.3 gave NaN coefficients to the prototype of a relational or
#' kernel unit whose neighbourhood held no observation (with a compactly
#' supported neighbourhood kernel), and this unit never won an observation
#' again. Such a unit now keeps its prototype, as in the numerical SOM. The
#' recorded outputs of the affected cases, those whose recorded prototypes
#' contain NaN, are invalid from the update that emptied a unit, which the
#' record does not tell: these cases are checked instead against the
#' numerical SOM fitted from the same initial prototypes, whose compiled
#' loop keeps such prototypes and reproduces its own record (see
#' `expect_reference_equivalent()`).
#'
#' When this exception was made, there were 24 such cases (given initial
#' prototypes, linear or zero-one neighbourhood). The fixed code reproduced
#' all the recorded errors of 20 of them, and the first 81 of the 4 others
#' (stepwise annealing, zero-one neighbourhood, hexagonal grid), where an
#' emptied unit wins observations back at epoch 82.
#'
#' @param reference the recorded reference (`fixtures/reference.rds`).
#' @returns The identifiers of the affected cases.
#' @noRd
reference_empty_units <- function(reference) {
  affected <- vapply(reference$results, function(result) {
    !inherits(result, "reference_error") && anyNA(result$prototypes)
  }, logical(1))
  names(reference$results)[affected]
}

#' Numerical map equivalent to a relational or kernel reference case
#'
#' The numerical SOM fitted with the settings of a reference case with given
#' initial prototypes, from the same initial prototypes in input space, and
#' with `cut = 0`, as the relational and kernel SOMs do not cut small
#' updates.
#'
#' @param case a row of `reference_cases()`, with `init == "given"`.
#' @returns The fitted numerical map.
#' @noRd
reference_numeric_equivalent <- function(case) {
  stopifnot(case$init == "given")
  data <- reference_data()
  grid <- reference_grids()[[case$grid]]
  model <- som_model(grid,
    neighbourhood = reference_neighbourhood(case$kernel),
    assignment = case$assignment,
    normalised = case$normalised,
    decrease = case$decrease,
    algorithm = som_batch(case$mode, cut = 0),
    init = reference_prototypes("numeric", grid, data)
  )
  fit(model, data$train, weights = if (case$weighted) data$weights)
}

#' Final assignment of the training data of a reference case
#'
#' Computes, independently of the training code, the best matching unit of
#' each training observation for given prototypes, from the squared
#' Euclidean distances (computed directly for vector data, by the relational
#' formula for dissimilarities and from the Gram matrix for kernels).
#'
#' @param prototypes the prototypes, or their coefficients over the
#'   observations for relational and kernel maps.
#' @param case a row of `reference_cases()`.
#' @param units the units given by the current code: those tied with the
#'   best matching unit (squared distances within 1e-10) are kept, as such
#'   ties (units with equal prototypes) are broken by rounding.
#' @returns A list with components `unit`, the best matching units (an
#'   integer vector), and `error`, the (weighted) mean of the squared
#'   distances between the observations and the prototypes of their units.
#' @noRd
reference_final_assignment <- function(prototypes, case, units) {
  data <- reference_data()
  X <- data$train
  distances <- switch(case$type,
    numeric = vapply(seq_len(nrow(prototypes)), function(k) {
      colSums((t(X) - prototypes[k, ])^2)
    }, numeric(nrow(X))),
    relational = {
      D <- as.matrix(stats::dist(X))^2
      half_norms <- 0.5 * rowSums((prototypes %*% D) * prototypes)
      pmax(sweep(D %*% t(prototypes), 2, half_norms), 0)
    },
    kernel = {
      K <- tcrossprod(X)
      norms <- rowSums((prototypes %*% K) * prototypes)
      sweep(diag(K) - 2 * K %*% t(prototypes), 2, norms, "+")
    }
  )
  unit <- unname(apply(distances, 1, which.min))
  squared <- distances[cbind(seq_along(unit), unit)]
  tied <- distances[cbind(seq_along(units), units)] - squared < 1e-10
  unit[tied] <- units[tied]
  weights <- if (case$weighted) data$weights else rep(1, nrow(X))
  list(unit = unit, error = sum(weights * squared) / sum(weights))
}

#' Evaluate an output of a reference case, recording errors
#'
#' @param expr the expression computing the output.
#' @returns The value of `expr`, or a `reference_error` object holding the
#'   error message when the evaluation fails.
#' @noRd
reference_try <- function(expr) {
  tryCatch(expr, error = function(e) {
    structure(list(message = conditionMessage(e)), class = "reference_error")
  })
}

#' Outputs of the initialisation methods recorded for the reference
#'
#' PCA initialisations (deterministic) and random initialisations (with a
#' fixed seed) for each data type and grid, with and without weights.
#'
#' @returns A named list of initial prototypes.
#' @noRd
reference_inits <- function() {
  data <- reference_data()
  grids <- reference_grids()
  res <- list()
  for (type in c("numeric", "relational", "kernel")) {
    typed <- reference_typed_data(type, data)
    for (grid in names(grids)) {
      for (weighted in c(FALSE, TRUE)) {
        weights <- if (weighted) data$weights else NULL
        key <- paste(type, grid, ifelse(weighted, "weighted", "unweighted"),
          sep = "-"
        )
        res[[paste("pca", key, sep = "-")]] <- reference_try(
          initial_prototypes(som_init_pca(), typed, grids[[grid]], weights)
        )
        # the random methods of yasomi 0.3 and their new names
        methods <- c(
          prototypes = "observations", random = "uniform",
          cluster = "partition"
        )
        for (method in names(methods)) {
          set.seed(42)
          res[[paste("random", method, key, sep = "-")]] <- reference_try(
            initial_prototypes(
              som_init_random(methods[[method]]), typed, grids[[grid]],
              weights
            )
          )
        }
      }
    }
  }
  res
}

#' Outputs of the batch k-means recorded for the reference
#'
#' Numeric and kernel k-means from fixed initial centres, with and without
#' weights, and from random initialisations with a fixed seed.
#'
#' @returns A named list of fitted k-means outputs.
#' @noRd
reference_kmeans <- function() {
  data <- reference_data()
  ncenters <- 5
  rows <- round(seq(1, nrow(data$train), length.out = ncenters))
  coefs <- matrix(0, nrow = ncenters, ncol = nrow(data$train))
  coefs[cbind(seq_len(ncenters), rows)] <- 1
  # yasomi 0.3 gave the clusters in `classif` (doubles for vector data) and
  # the error of each iteration in `errors`, and named no prototypes
  outputs <- function(km) {
    list(
      prototypes = unname(km$prototypes),
      classif = if (inherits(km, "kmeans_numeric")) {
        as.double(km$cluster)
      } else {
        km$cluster
      },
      errors = km$trace$error, quantisation = quantisation_error(km)
    )
  }
  kernel <- reference_typed_data("kernel", data)
  res <- list()
  for (weighted in c(FALSE, TRUE)) {
    suffix <- ifelse(weighted, "weighted", "unweighted")
    weights <- if (weighted) data$weights
    res[[paste("numeric", suffix, sep = "-")]] <- reference_try(outputs(
      fit(kmeans_model(ncenters, init = data$train[rows, ]), data$train,
        weights = weights
      )
    ))
    res[[paste("kernel", suffix, sep = "-")]] <- reference_try(outputs(
      fit(kmeans_model(ncenters, init = coefs), kernel, weights = weights)
    ))
  }
  methods <- c(
    prototypes = "observations", random = "uniform", cluster = "partition"
  )
  for (init in names(methods)) {
    model <- kmeans_model(ncenters,
      init = som_init_random(methods[[init]]), n_init = 1
    )
    set.seed(42)
    res[[paste("numeric", init, sep = "-")]] <- reference_try(outputs(
      fit(model, data$train)
    ))
    set.seed(42)
    res[[paste("kernel", init, sep = "-")]] <- reference_try(outputs(
      fit(model, kernel)
    ))
  }
  res
}

#' Correct the recorded initial prototypes of the changes since yasomi 0.3
#'
#' The outputs recorded by yasomi 0.3 are never changed: a deliberate change
#' of behaviour is applied here to the expected outputs of the affected
#' cases, from the recorded outputs.
#'
#' - #26: the PCA initialisation of dissimilarities gave coefficients over
#'   the observations centred on their (weighted) centre of mass, which do
#'   not sum to one, for the extended relational formula. They are now
#'   completed by `complete_coefficients()` so that they sum to one, and the
#'   extended formula is gone.
#'
#' @param expected the recorded initial prototypes (`reference$init`).
#' @returns `expected`, corrected.
#' @noRd
reference_init_corrections <- function(expected) {
  data <- reference_data()
  for (key in grep("^pca-relational-", names(expected), value = TRUE)) {
    weights <- if (grepl("-weighted$", key)) {
      data$weights
    } else {
      rep(1, nrow(data$train))
    }
    expected[[key]] <- complete_coefficients(expected[[key]], weights)
  }
  expected
}

#' PCA initialisations changed by the weighted PCA (#13)
#'
#' yasomi 0.3 computed the PCA initialisation of vector data with
#' `prcomp()` (variances divided by n - 1) without weights and with
#' `princomp()` on the unbiased covariance of `cov.wt()` with weights; that
#' of dissimilarities with an unweighted eigendecomposition of the weighted
#' doubly centred matrix, and that of kernels ignored the weights. The three
#' now compute the same weighted PCA, with the total weight as denominator.
#' The expected points are derived from the recorded numerical ones, scaled
#' about the (weighted) mean of the data by `sqrt((n - 1) / n)` without
#' weights and by `sqrt(1 - sum(p^2))` with weights (`p` the weights divided
#' by their total); the relational and kernel prototypes, with weights, must
#' give the same points (as coefficients over the observations). They are
#' compared up to the direction of the principal axes (see
#' `expect_same_grid()`). The unweighted relational and kernel
#' initialisations do not change.
#'
#' @param recorded the recorded initial prototypes (`reference$init`).
#' @returns A list with an element for each changed initialisation, named
#'   by its key: a list with components `points`, the expected prototypes in
#'   input space, `center`, the (weighted) mean of the data, and `axes`, the
#'   principal axes of the data.
#' @noRd
reference_pca_changes <- function(recorded) {
  data <- reference_data()
  X <- data$train
  n <- nrow(X)
  changes <- list()
  for (grid in names(reference_grids())) {
    for (weighted in c(FALSE, TRUE)) {
      suffix <- paste(grid, ifelse(weighted, "weighted", "unweighted"),
        sep = "-"
      )
      if (weighted) {
        p <- data$weights / sum(data$weights)
        factor <- sqrt(1 - sum(p^2))
      } else {
        p <- rep(1 / n, n)
        factor <- sqrt((n - 1) / n)
      }
      center <- colSums(X * p)
      axes <- eigen(crossprod(sweep(X, 2, center) * sqrt(p)),
        symmetric = TRUE
      )$vectors
      old <- recorded[[paste("pca-numeric", suffix, sep = "-")]]
      change <- list(
        points = sweep(sweep(old, 2, center) * factor, 2, center, "+"),
        center = center, axes = axes
      )
      types <- if (weighted) c("numeric", "relational", "kernel") else "numeric"
      for (type in types) {
        changes[[paste("pca", type, suffix, sep = "-")]] <- change
      }
    }
  }
  changes
}

#' Recorded PCA initialisation of a reference fit
#'
#' The fits of the reference cases whose PCA initialisation changed (#13,
#' see `reference_pca_changes()`) start from their recorded initial
#' prototypes, given explicitly, so that the recorded training still
#' applies.
#'
#' @param case a row of `reference_cases()`.
#' @returns `som_init_pca()` when the initialisation did not change, the
#'   recorded initial prototypes (with the corrections of
#'   `reference_init_corrections()`) otherwise.
#' @noRd
reference_pca_init <- function(case) {
  if (case$type != "numeric" && !case$weighted) {
    return(som_init_pca())
  }
  key <- paste("pca", case$type, case$grid,
    ifelse(case$weighted, "weighted", "unweighted"),
    sep = "-"
  )
  recorded <- readRDS(test_path("fixtures", "reference.rds"))$init[key]
  som_init_given(reference_init_corrections(recorded)[[key]])
}

#' Correct the recorded k-means outputs of the bugs fixed since yasomi 0.3
#'
#' The outputs recorded by yasomi 0.3 are never changed: a deliberate change
#' of behaviour is applied here to the expected outputs of the affected
#' cases.
#'
#' - #27: the numerical k-means failed on clusters with a single point (the
#'   `numeric-random` case recorded a failure), and the kernel k-means gave
#'   `NaN` prototypes to the empty clusters and never used them again (the
#'   `kernel-random` case has an empty cluster). An empty cluster now keeps
#'   its prototype, which can attract observations again later, so that the
#'   recorded outputs do not give the expected ones: they are computed by
#'   `reference_lloyd()` from the same initial prototypes (the kernel matrix
#'   of the reference is the linear kernel of the data, so that the kernel
#'   k-means is the k-means of the data).
#'
#' @param expected the recorded k-means outputs (`reference$kmeans`).
#' @returns `expected`, corrected.
#' @noRd
reference_kmeans_corrections <- function(expected) {
  data <- reference_data()
  model <- kmeans_model(5, init = som_init_random("uniform"))
  outputs <- function(lloyd, prototypes, classif) {
    list(
      prototypes = prototypes, classif = classif, errors = lloyd$errors,
      quantisation = lloyd$errors[length(lloyd$errors)]
    )
  }
  set.seed(42)
  grid <- som_grid(5, 1)
  centres <- initial_prototypes(model$init, data$train, grid)
  lloyd <- reference_lloyd(data$train, centres)
  expected[["numeric-random"]] <- outputs(
    lloyd, lloyd$centres, as.double(lloyd$cluster)
  )
  set.seed(42)
  kernel <- reference_typed_data("kernel", data)
  coefs <- initial_prototypes(model$init, kernel, grid)
  lloyd <- reference_lloyd(data$train, coefs %*% data$train, coefs)
  expected[["kernel-random"]] <- outputs(lloyd, lloyd$coefs, lloyd$cluster)
  expected
}

#' Batch k-means written for the reference corrections
#'
#' Lloyd's algorithm in its plainest form, independent of the package code:
#' each observation is assigned to its nearest centre (the first one in
#' case of tie), then each centre becomes the mean of its cluster, until the
#' assignment no longer changes, or for `max_iter` assignments followed by
#' a final one. An empty cluster keeps its centre (#27). The centres can
#' also be followed as coefficients over the observations, for the kernel
#' k-means.
#'
#' @param X a matrix of observations.
#' @param centres the initial centres, one per row.
#' @param coefs optional coefficients of the initial centres over the
#'   observations.
#' @param max_iter the maximum number of assignments.
#' @returns A list with components `centres`, `coefs` (or `NULL`),
#'   `cluster` and `errors`, the mean squared distance of the observations
#'   to their centres after each assignment.
#' @noRd
reference_lloyd <- function(X, centres, coefs = NULL, max_iter = 75) {
  assign <- function(centres) {
    distances <- vapply(seq_len(nrow(centres)), function(k) {
      colSums((t(X) - centres[k, ])^2)
    }, numeric(nrow(X)))
    unit <- unname(apply(distances, 1, which.min))
    list(unit = unit, error = mean(distances[cbind(seq_along(unit), unit)]))
  }
  cluster <- rep(NA_integer_, nrow(X))
  errors <- numeric(0)
  stable <- FALSE
  for (i in seq_len(max_iter)) {
    assigned <- assign(centres)
    errors <- c(errors, assigned$error)
    stable <- identical(assigned$unit, cluster)
    cluster <- assigned$unit
    if (stable) {
      break
    }
    for (k in seq_len(nrow(centres))) {
      members <- cluster == k
      if (any(members)) {
        centres[k, ] <- colMeans(X[members, , drop = FALSE])
        if (!is.null(coefs)) {
          coefs[k, ] <- members / sum(members)
        }
      }
    }
  }
  if (!stable) {
    assigned <- assign(centres)
    errors <- c(errors, assigned$error)
    cluster <- assigned$unit
  }
  list(centres = centres, coefs = coefs, cluster = cluster, errors = errors)
}

#' Select a reference case
#'
#' @param type,mode,kernel,assignment,weighted,grid,init the settings of the
#'   case; the normalisation is the default one of the assignment rule.
#' @returns A row of `reference_cases()`.
#' @noRd
reference_case <- function(type, mode = "stepwise", kernel = "gaussian",
                           assignment = "single", weighted = FALSE,
                           grid = "hex", init = "given") {
  cases <- reference_cases()
  case <- cases[cases$type == type & cases$mode == mode &
    cases$kernel == kernel & cases$assignment == assignment &
    cases$weighted == weighted & cases$grid == grid & cases$init == init &
    cases$normalised == (assignment == "heskes"), ]
  stopifnot(nrow(case) == 1)
  case
}

#' Fit the map of a reference case selected by its settings
#'
#' @inheritParams reference_case
#' @returns The fitted map.
#' @noRd
fit_reference_map <- function(type, ...) {
  reference_fit(reference_case(type, ...))
}
