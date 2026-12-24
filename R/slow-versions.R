#' Neighbourhood influences between the units of a prior structure
#'
#' R reference version of `neighborhood()` in `src/neighborhood.cpp`.
#'
#' @param somgrid the prior structure, with its `dist` component.
#' @param R the radius.
#' @param kernel the neighbourhood kernel, one of `kernel_gaussian()`,
#'   `kernel_linear()` and `kernel_zero_one()`.
#' @param normalised whether each row is divided by its sum.
#' @returns The square matrix of the influences between the units (see the
#'   section "Neighbourhood kernels" of `som_model()`).
#' @noRd
neighborhood <- function(somgrid, R, kernel, normalised = TRUE) {
  raw <- kernel(R, somgrid$dist)
  if (normalised) {
    sweep(raw, 1, rowSums(raw), "/")
  } else {
    raw
  }
}

#' Neighbourhood kernels
#'
#' R reference versions of the neighbourhood kernels of `src/neighborhood.cpp`
#' (see the section "Neighbourhood kernels" of `som_model()`).
#'
#' @param R the radius.
#' @param x distances in the prior structure.
#' @returns The influences, with the shape of `x`.
#' @noRd
kernel_gaussian <- function(R, x) {
  exp(-4.605170185988090914009 * (x / (R + 1))^2)
}

#' @rdname kernel_gaussian
#' @noRd
kernel_linear <- function(R, x) {
  pre <- ifelse(x < R + 1, 1 - x / (R + 1), 0)
  if (is.matrix(x)) {
    matrix(pre, ncol = ncol(x), nrow = nrow(x))
  } else {
    pre
  }
}

#' @rdname kernel_gaussian
#' @noRd
kernel_zero_one <- function(R, x) {
  1 * (x <= R)
}

#' Euclidean distances between two sets of points (R version)
#'
#' R reference version of `cross_distances()`: the squared differences are
#' summed column by column, the missing ones skipped.
#'
#' @inheritParams cross_distances
#' @returns As `cross_distances()`.
#' @noRd
cross_distances_r <- function(x, y) {
  x <- as.matrix(x)
  y <- as.matrix(y)
  squared <- matrix(0, nrow(x), nrow(y))
  for (k in seq_len(ncol(x))) {
    term <- outer(x[, k], y[, k], "-")^2
    # missing values are skipped (Cottrell and Letremy, 2005)
    term[is.na(term)] <- 0
    squared <- squared + term
  }
  sqrt(squared)
}

#' Best matching units of vector data (R version)
#'
#' R reference version of `bmu()`.
#'
#' @inheritParams bmu
#' @returns As `bmu()`.
#' @noRd
bmu_r <- function(prototypes, data, weights) {
  distances <- cross_distances_r(prototypes, data)
  clusters <- apply(distances, 2, which.min)
  if (missing(weights) || is.null(weights)) {
    error <- mean(distances[cbind(clusters, seq_along(clusters))]^2)
  } else {
    error <- sum(weights * distances[cbind(clusters, seq_along(clusters))]^2) /
      sum(weights)
  }
  list(clusters = clusters, error = error)
}

#' Best matching units with Heskes' rule (R version)
#'
#' R reference version of `bmu_heskes()`.
#'
#' @inheritParams bmu_heskes
#' @returns As `bmu_heskes()`.
#' @noRd
bmu_heskes_r <- function(prototypes, data, nv, weights) {
  distances <- cross_distances_r(prototypes, data)
  dnv <- nv %*% (distances^2)
  clusters <- apply(dnv, 2, which.min)
  if (missing(weights) || is.null(weights)) {
    error <- mean(distances[cbind(clusters, seq_along(clusters))]^2)
  } else {
    error <- sum(weights * distances[cbind(clusters, seq_along(clusters))]^2) /
      sum(weights)
  }
  list(clusters = clusters, error = error)
}

#' Batch SOM for vector data (R version)
#'
#' R reference version of `fit()` for vector data, in the `"stepwise"`
#' annealing mode only.
#'
#' @inheritParams fit.som_model
#' @returns As `fit()`.
#' @noRd
fit_som_r <- function(object, data, weights = NULL, keep_data = TRUE,
                      verbose = FALSE) {
  validate_som_model(object)
  check_flag(keep_data)
  check_flag(verbose)
  if (object$algorithm$annealing == "continuous") {
    cli::cli_abort("The {.val continuous} annealing mode is not implemented
                        in {.fn fit_som_r}",
      class = "yasomi_error_unsupported"
    )
  }
  data <- prepare_data(data)
  if (!is.null(weights)) {
    check_weights(weights, nrow(data))
  }
  prototypes <- compute_init(object$init, data, object$grid, weights)$prototypes
  result <- batch_som_r(
    object$grid, data, prototypes, weights,
    model_control(object)
  )
  if (verbose) {
    report_training(result$trace, object)
  }
  new_som_fit(object, result$prototypes, result$unit, result$trace,
    data = if (keep_data) data, weights = weights,
    class = "som_numeric"
  )
}

#' Batch SOM training loop for vector data (R version)
#'
#' R reference version of `batchsom_lowlevel()`. As the compiled code, it
#' moves to the next radius when the assignments no longer change or after
#' `control$max.iter` epochs.
#'
#' @inheritParams batchsom_lowlevel
#' @param control the training parameters given by `model_control()`.
#' @returns As `batchsom_lowlevel()`.
#' @noRd
batch_som_r <- function(somgrid, data, prototypes, weights, control) {
  data <- as.matrix(data)
  classif <- rep(NA, nrow(data))
  tr <- trace_recorder()
  nv <- neighborhood(somgrid, control$radii[1], control$kernel.fun,
    normalised = control$normalised
  )
  for (i in seq_along(control$radii)) {
    for (j in 1:control$max.iter) {
      if (control$assignment == "single") {
        bmus <- bmu_r(prototypes, data, weights)
      } else {
        bmus <- bmu_heskes_r(prototypes, data, nv, weights)
      }
      nclassif <- bmus$clusters
      no_change <- identical(classif, nclassif)
      classif <- nclassif
      error <- bmus$error
      tr$add(i, control$radii[i], j, error, no_change)
      ## prepare next iteration when the partition is stable or when
      ## the last iteration is reached (as in the compiled code)
      if (no_change || j == control$max.iter) {
        ## update the weights
        if (i < length(control$radii)) {
          nv <- neighborhood(somgrid, control$radii[i + 1], control$kernel.fun,
            normalised = control$normalised
          )
        } else {
          break
        }
      }
      if (is.null(weights)) {
        nvcl <- nv[, classif]
      } else {
        nvcl <- sweep(nv[, classif], 2, weights, "*")
      }
      normed <- rowSums(nvcl)
      mask <- (seq_along(normed))[normed > control$cut]
      prototypes[mask, ] <- sweep(nvcl %*% data, 1, normed, "/")[mask, ]
      if (no_change) {
        break
      }
    }
  }
  if (!no_change) {
    ## final assignment (always in standard mode)
    bmus <- bmu_r(prototypes, data, weights)
    tr$add(
      length(control$radii), control$radii[length(control$radii)], NA,
      bmus$error, identical(classif, bmus$clusters)
    )
    classif <- bmus$clusters
  }
  list(prototypes = prototypes, unit = classif, trace = tr$get())
}

#' Responsibilities and log-likelihood from squared distances
#'
#' R reference version of `distance_posterior()`, whose compiled code
#' (`cpp_gtm_posterior()`, `src/gtm.cpp`) does the same operations in the
#' same order.
#'
#' @inheritParams distance_posterior
#' @returns The list of `distance_posterior()`.
#' @noRd
distance_posterior_r <- function(distances, beta, dimension, units,
                                 nu = NULL, offsets = NULL, norms = NULL,
                                 weights = NULL) {
  if (!is.null(norms)) {
    distances <- if (is.matrix(norms$columns)) {
      (norms$rows + norms$columns) - 2 * distances
    } else {
      outer(norms$rows, norms$columns, "+") - 2 * distances
    }
  }
  if (is.null(nu)) {
    exponents <- -beta / 2 * pmax(distances, 0)
  } else {
    distances <- pmax(distances, 0)
    exponents <- -(nu + dimension) / 2 * log1p(beta / nu * distances)
    if (!is.null(offsets)) {
      exponents <- exponents + offsets
    }
  }
  modes <- max.col(exponents, ties.method = "first")
  largest <- exponents[cbind(seq_len(nrow(exponents)), modes)]
  responsibilities <- exp(exponents - largest)
  sums <- rowSums(responsibilities)
  responsibilities <- responsibilities / sums
  if (!is.null(weights)) {
    responsibilities <- responsibilities * weights
  }
  list(
    responsibilities = responsibilities,
    log_likelihood = largest + log(sums) - log(units) +
      posterior_constant(beta, dimension, nu),
    robust = if (!is.null(nu)) (nu + dimension) / (nu + beta * distances),
    modes = modes
  )
}
