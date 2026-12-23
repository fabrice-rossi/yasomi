#' Specify a batch k-means clustering
#'
#' `kmeans_model()` specifies a batch k-means clustering, which [fit()] then
#' applies to data. The batch k-means (Lloyd's algorithm) alternates the
#' assignment of the observations to their closest prototype and the
#' replacement of each prototype by the centre of mass of its cluster, until
#' the partition is stable.
#'
#' [fit()] implements the batch k-means for two data representations:
#'
#' - a matrix or a data frame of observations, for the standard k-means;
#' - a kernel matrix (a `"kernel_matrix"` object, see [as_kernel_matrix()]), for
#'   the kernel k-means, which (implicitly) clusters the data in the feature
#'   space induced by the kernel. The prototypes are then represented by
#'   their coefficients over the observations.
#'
#' The initial prototypes are drawn at random by default, by the seeding
#' of k-means++ (`som_init_random("kmeans++")`, see [som_init_random()]):
#' observations spread over the data, each drawn with a probability
#' proportional to its squared distance to the closest one already drawn.
#' They can also be given as a matrix (one row per cluster) or with
#' [som_init_given()]. The other random methods of [som_init_random()] are
#' available; the PCA initialisation, which needs a prior structure, is
#' not.
#'
#' Vector data are scaled and their factors coded as by a map: `scaling`,
#' `factors` and `ordered` are those of [som_model()] (see its sections
#' "Scaling" and "Factors"), and [fit()][fit.kmeans_model()] takes a
#' formula. The prototype of a factor coded by indicators holds the
#' (weighted, coded) frequencies of its levels in the cluster, which
#' [tidy()][kmeans_tidiers] gives as proportions.
#'
#' @param k the number of clusters.
#' @param init the initialisation of the prototypes: an object created by
#'   [som_init_random()] or [som_init_given()], or a matrix of initial
#'   prototypes (see Details), in the space of the scaled data.
#' @param max_iter the maximum number of iterations.
#' @param scaling the scaling of vector data before the clustering:
#'   `"none"` (default), `"centre"` or `"unit_variance"` (see the section
#'   "Scaling" of [som_model()]).
#' @param factors the coding of the factors of the data: their indicators
#'   `"balanced"` (default), `"raw"`, `"standardised"` or `"famd"` (see the
#'   section "Factors" of [som_model()]).
#' @param ordered the coding of the ordered factors: the indicators of
#'   their levels (`"indicators"`, default) or their integer codes
#'   (`"integer"`).
#' @returns An object of class `"kmeans_model"`, a list with components `k`,
#'   `init`, `max_iter`, `scaling`, `factors` and `ordered`. `update()`
#'   returns the specification with some of its arguments changed.
#' @seealso [som_model()] for self-organising maps, which provide both a
#'   clustering and a visualisation; [stats::kmeans()] for the
#'   implementations of the stats package.
#' @references Arthur, D. and Vassilvitskii, S. (2007) k-means++: the
#'   advantages of careful seeding, in: *Proceedings of the 18th Annual
#'   ACM-SIAM Symposium on Discrete Algorithms (SODA 2007)*, pp. 1027--1035.
#' @family k-means
#' @examples
#' # inspired by the examples of kmeans() in the stats package
#' X <- cbind(rnorm(200, mean = 2, sd = 0.35), rnorm(200, mean = -1, sd = 0.35))
#' Y <- cbind(
#'   runif(200, min = -1.5, max = -0.75), runif(200, min = 0, max = 0.5)
#' )
#' Z <- cbind(rnorm(200, sd = 0.15), rnorm(200, sd = 0.5))
#' M <- matrix(c(sin(pi / 4), cos(pi / 4), -cos(pi / 4), sin(pi / 4)), ncol = 2)
#' U <- scale(rbind(X, Y, Z %*% M + c(rep(0.25, 200), rep(-0.5, 200))))
#'
#' model <- kmeans_model(3)
#' model
#' update(model, k = 4)
#' km <- fit(model, U)
#' km
#' plot(U, col = km$cluster, cex = 0.5)
#' points(km$prototypes, col = 1:3, pch = 20, cex = 2)
#'
#' # the kernel k-means, with the linear kernel
#' kkm <- fit(model, as_kernel_matrix(tcrossprod(U)))
#' plot(U, col = kkm$cluster, cex = 0.5)
#' # the prototypes in the original space
#' points(kkm$prototypes %*% U, col = 1:3, pch = 20, cex = 2)
#'
#' # numerical variables and a factor, scaled and coded as by a map
#' fkm <- fit(
#'   kmeans_model(3, scaling = "unit_variance"),
#'   ~ log(Sepal.Length) + Petal.Width + Species,
#'   data = iris
#' )
#' fkm
#' tidy(fkm)
#' @export
kmeans_model <- function(k, init = som_init_random("kmeans++"),
                         max_iter = 75,
                         scaling = c("none", "centre", "unit_variance"),
                         factors = c("balanced", "raw", "standardised", "famd"),
                         ordered = c("indicators", "integer")) {
  check_count(k)
  check_count(max_iter)
  scaling <- rlang::arg_match(scaling)
  factors <- rlang::arg_match(factors)
  ordered <- rlang::arg_match(ordered)
  init <- as_som_init(init)
  if (inherits(init, c("som_init_pca", "som_init_layout"))) {
    # nolint next: object_usage_linter. Used in a cli message.
    method <- if (inherits(init, "som_init_pca")) "PCA" else "layout"
    cli::cli_abort(
      c("The k-means cannot use the {method} initialisation",
        "i" = "It needs a prior structure: use {.fn som_init_random} or
          give the initial prototypes."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  if (inherits(init, "som_init_given")) {
    check_dimension(init$prototypes, k, "one row per cluster",
      arg = "init"
    )
  }
  structure(
    list(
      k = k, init = init, max_iter = max_iter, scaling = scaling,
      factors = factors, ordered = ordered
    ),
    class = "kmeans_model"
  )
}

#' @rdname kmeans_model
#' @param object a k-means specification, created by `kmeans_model()`.
#' @param ... for `update()`, the arguments of `kmeans_model()` to change, by
#'   name; `NULL` restores the default value of an argument.
#' @export
update.kmeans_model <- function(object, ...) {
  args <- updated_arguments(
    unclass(object), list(...), kmeans_model, "kmeans_model", "k = 4"
  )
  args$k <- args$k %||% object$k
  rlang::exec(kmeans_model, !!!args)
}

#' Fit a batch k-means clustering to data
#'
#' The [fit()] method for the specifications created by [kmeans_model()]:
#' clusters `data` with the batch k-means or, for a kernel matrix, with the
#' kernel k-means.
#'
#' A warning of class `"yasomi_warning_not_stable"` is given when the
#' partition is not stable after `max_iter` iterations: the final partition
#' is then the assignment of the observations to the last prototypes.
#'
#' The factors of a data frame, and its character and logical columns, are
#' coded by the indicators of their levels, or by integer codes, as by a
#' map: the `factors` and `ordered` arguments of [kmeans_model()] choose
#' the coding, described in the section "Factors" of [som_model()]. A
#' one-sided formula selects and transforms the variables, without
#' interactions, as for a map (see [fit()][fit.som_model()]); the formula
#' can also come first, `fit(model, ~ x + y, data)`. The k-means does not
#' accept missing values, nor contingency tables (`"table"` objects), which
#' [som_model()] maps by KORRESP.
#'
#' @param object a k-means specification, created by [kmeans_model()].
#' @param data the data to cluster: a numeric matrix or data frame of
#'   observations, a data frame with factors, or a kernel matrix (see
#'   [kmeans_model()]).
#' @param formula `NULL` (default) or a one-sided formula of the variables
#'   of `data` (see Details).
#' @param ... not used.
#' @param weights optional weights of the observations, which act as
#'   replication counts.
#' @param keep_data whether the data are kept in the result.
#' @param verbose whether to report the quantisation error of each iteration
#'   at the end of the clustering, in a message of class
#'   `"yasomi_message_training"`.
#' @returns An object of class `"kmeans_fit"` and `"kmeans_numeric"` or
#'   `"kmeans_kernel"`: a list with components
#'
#'   - `model`: the specification;
#'   - `prototypes`: the prototypes, one per row (coefficients over the
#'     observations for the kernel k-means);
#'   - `cluster`: the cluster of each observation, an integer vector;
#'   - `trace`: the training trace, a data frame with one row per
#'     assignment of the observations, whose `error` column holds the
#'     quantisation error (see [quantisation_error()]);
#'   - `data`: the data, when `keep_data` is `TRUE`, scaled and coded as
#'     the prototypes (see [augment()][kmeans_tidiers] for the data in
#'     their units);
#'   - `weights`: the weights of the observations (`NULL` without weights);
#'   - `scaling`: the centres and the scales of the variables of vector
#'     data, `NULL` without scaling (see [kmeans_model()]);
#'   - `cache`: for the kernel k-means, intermediate results (`Kp`, the
#'     kernel products between the observations and the prototypes, and
#'     `pnorms`, the squared norms of the prototypes).
#' @seealso [predict()][predict.kmeans_numeric()] to assign new observations to
#'   the clusters, and [tidy()][kmeans_tidiers] for the prototypes in the
#'   units of the data.
#' @family k-means
#' @examples
#' km <- fit(kmeans_model(3), scale(iris[1:4]))
#' km
#' table(km$cluster, iris$Species)
#'
#' # the species as a factor, coded by the indicators of its levels
#' km <- fit(kmeans_model(3, scaling = "unit_variance"), iris)
#' table(km$cluster, iris$Species)
#' @export
fit.kmeans_model <- function(object, data, formula = NULL, ...,
                             weights = NULL, keep_data = TRUE,
                             verbose = FALSE) {
  rlang::check_dots_empty()
  if (!inherits(object, "kmeans_model")) {
    cli::cli_abort(
      c("{.arg object} must be a k-means specification created by
        {.fn kmeans_model}",
        "x" = "{.arg object} is {.obj_type_friendly {object}}."
      )
    )
  }
  check_flag(keep_data)
  check_flag(verbose)
  arguments <- formula_first(data, formula)
  if (inherits(arguments$data, "table")) {
    cli::cli_abort(
      c("The k-means cannot cluster a contingency table",
        "i" = "Map its rows and its columns with {.fn som_model}
          (KORRESP), or give the counts of its rows as vectors, with
          {.fn unclass}."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  data <- prepare_training_data(arguments$data, arguments$formula, object,
    missing = FALSE, multiple = FALSE
  )
  if (inherits(data, "dist")) {
    cli::cli_abort(
      c("The k-means cannot cluster dissimilarity data",
        "i" = "Turn the dissimilarities into a kernel with
          {.fn as_kernel_matrix} for the kernel k-means."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  check_scaling(object, data)
  if (!is.null(weights)) {
    check_weights(weights, data_size(data))
  }
  coding <- attr(data, "coding")
  attr(data, "coding") <- NULL
  kernel <- inherits(data, "kernel_matrix")
  scaling <- if (!kernel) data_scaling(data, weights, object$scaling, coding)
  data <- apply_scaling(data, scaling)
  prototypes <- kmeans_init(object, data, weights)
  loop <- if (kernel) kmeans_kernel_lowlevel else kmeans_numeric_lowlevel
  result <- loop(data, prototypes, weights, object$max_iter)
  if (verbose) {
    report_kmeans(result$trace, result$stable)
  }
  if (!kernel) {
    # the variables name the prototypes, whatever the initialisation
    dimnames(result$prototypes) <- if (!is.null(colnames(data))) {
      list(NULL, colnames(data))
    }
  }
  structure(
    list(
      model = object, prototypes = result$prototypes,
      cluster = as.integer(result$cluster), trace = result$trace,
      data = if (keep_data) data, weights = weights,
      scaling = scaling, coding = coding, cache = result$cache
    ),
    class = c(if (kernel) "kmeans_kernel" else "kmeans_numeric", "kmeans_fit")
  )
}

#' Initial prototypes of a k-means
#'
#' @param model a k-means specification.
#' @param data the data, a numeric matrix or a kernel matrix.
#' @param weights the weights of the observations, or `NULL`.
#' @param call the environment of the call, for the error messages.
#' @returns The matrix of the initial prototypes.
#' @noRd
kmeans_init <- function(model, data, weights, call = rlang::caller_env()) {
  init <- model$init
  kernel <- inherits(data, "kernel_matrix")
  if (inherits(init, "som_init_random")) {
    method <- random_method(init)
    candidates <- init$candidates %||% 1L
    if (kernel) {
      convex_prototypes_random(data, model$k, method, weights, candidates)
    } else {
      prototypes_random(data, model$k, method, weights, candidates)
    }
  } else {
    type <- data_type(data)
    if (!is.null(init$type) && init$type != type) {
      cli::cli_abort(
        c("The initial prototypes must come from a map fitted to the same
          type of data",
          "x" = "They come from a map fitted to {type_description(init$type)},
          but {.arg data} holds {type_description(type)}."
        ),
        class = "yasomi_error_unsupported",
        call = call
      )
    }
    if (kernel) {
      check_dimension(init$prototypes, data_size(data),
        "one column per observation of {.arg data}",
        rows = FALSE, arg = "init", call = call
      )
    } else {
      check_dimension(init$prototypes, ncol(data),
        "one column per variable of {.arg data}",
        rows = FALSE, arg = "init", call = call
      )
    }
    init$prototypes
  }
}

#' Describe a batch k-means specification or clustering
#'
#' Print methods for the specifications created by [kmeans_model()] and the
#' clusterings returned by [fit()][fit.kmeans_model()]: the number of
#' clusters and, for a clustering, of observations, the number of iterations
#' and the final quantisation error, then the scaling of the data and the
#' coding of their factors.
#'
#' @param x a k-means specification (class `"kmeans_model"`) or clustering
#'   (class `"kmeans_fit"`).
#' @param ... not used.
#' @returns `print()` returns `x` invisibly and `format()` a character vector.
#' @family k-means
#' @examples
#' model <- kmeans_model(3)
#' model
#' fit(model, scale(iris[1:4]))
#' @export
format.kmeans_model <- function(x, ...) {
  cli::cli_format_method({
    cli::cli_h2("Batch k-means specification")
    cli::cli_ul()
    cli::cli_li("{.val {x$k}} clusters, at most {.val {x$max_iter}}
      iteration{?s}.")
    cli::cli_li("Initialisation: {init_description(x$init)}.")
    scaling_cli_item(x$scaling)
    coding_cli_items(x, NULL)
    cli::cli_end()
  })
}

#' @rdname format.kmeans_model
#' @export
print.kmeans_model <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' @rdname format.kmeans_model
#' @export
format.kmeans_fit <- function(x, ...) {
  # nolint next: object_usage_linter. Used in a cli message.
  kind <- if (inherits(x, "kmeans_kernel")) "Kernel batch" else "Batch"
  # nolint next: object_usage_linter. Used in a cli message.
  n_iter <- nrow(x$trace)
  cli::cli_format_method({
    cli::cli_h2("{kind} k-means clustering")
    cli::cli_ul()
    cli::cli_li("{.val {nrow(x$prototypes)}} cluster{?s} of {.val
      {length(x$cluster)}} observation{?s}.")
    cli::cli_li("Quantisation error: {.val {signif(quantisation_error(x),
      6)}}, after {.val {n_iter}} iteration{?s}.")
    scaling_cli_item(x$model$scaling)
    coding_cli_items(x$model, x$coding)
    cli::cli_end()
  })
}

#' @rdname format.kmeans_model
#' @export
print.kmeans_fit <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Assign new observations to the clusters of a k-means
#'
#' `predict()` assigns new observations to the clusters of a k-means
#' clustering: each observation goes to the cluster of its closest
#' prototype.
#'
#' The new observations are represented as the training data:
#'
#' - the standard k-means takes a matrix or a data frame with the variables
#'   of the training data, selected by name when they can be, as for a map
#'   (see [predict()][predict.som_numeric()]). They are scaled, and their
#'   factors coded, as the training data: a level unknown to the clustering
#'   is coded as a missing value, with a warning of class
#'   `"yasomi_warning_novel_level"`, and the observation is assigned by its
#'   other variables;
#' - the kernel k-means takes the values of the kernel between the training
#'   observations (in rows) and the new observations (in columns), and the
#'   squared norms of the new observations in the feature space of the
#'   kernel, in `new_data_norms`. Negative squared distances, which a kernel
#'   that is not positive semi-definite can give, are replaced by zero, with
#'   a warning.
#'
#' @param object a k-means clustering, an object of class `"kmeans_fit"`
#'   (see [fit()][fit.kmeans_model()]).
#' @param new_data the new observations (see Details).
#' @param new_data_norms the squared norms of the new observations in the
#'   feature space of the kernel (kernel k-means only, see Details).
#' @param ... not used.
#' @returns A data frame with one row per new observation and columns
#'   `.cluster`, the cluster of its closest prototype, and `.distance`, the
#'   distance between the observation and this prototype, in the space of
#'   the scaled and coded data.
#' @family k-means
#' @examples
#' X <- scale(iris[1:4])
#' train <- sample(nrow(X), 100)
#' km <- fit(kmeans_model(3), X[train, ])
#' head(predict(km, X[-train, ]))
#'
#' # a factor, coded as the training data
#' fkm <- fit(kmeans_model(3, scaling = "unit_variance"), iris[train, ])
#' head(predict(fkm, iris[-train, ]))
#'
#' # the kernel k-means, with the linear kernel
#' kkm <- fit(kmeans_model(3), as_kernel_matrix(tcrossprod(X[train, ])))
#' head(predict(kkm, tcrossprod(X[train, ], X[-train, ]),
#'   new_data_norms = rowSums(X[-train, ]^2)
#' ))
#' @export
predict.kmeans_numeric <- function(object, new_data, ...) {
  rlang::check_dots_empty()
  cluster_frame(new_data_units(object, new_data, call = rlang::current_env()))
}

#' @rdname predict.kmeans_numeric
#' @export
predict.kmeans_kernel <- function(object, new_data, new_data_norms, ...) {
  rlang::check_dots_empty()
  cluster_frame(new_data_units(object, new_data, new_data_norms,
    call = rlang::current_env()
  ))
}

#' Clusters of observations
#'
#' @param units the units of the observations, as given by
#'   `new_data_units()`, the clusters being the units.
#' @returns A data frame with columns `.cluster` and `.distance`.
#' @noRd
cluster_frame <- function(units) {
  data.frame(.cluster = units$.unit, .distance = units$.distance)
}

#' Tidy summaries of a k-means clustering
#'
#' These methods of the generics of the broom package describe a k-means
#' clustering with data frames:
#'
#' - `augment()` adds to the training observations their cluster and their
#'   distance to its prototype;
#' - `tidy()` gives one row per cluster, with its size and, for the
#'   standard k-means, its prototype;
#' - `glance()` gives one row of measures.
#'
#' The observations and the prototypes are given in the units of the data
#' given to [fit()][fit.kmeans_model()], as for a map (see
#' [tidy()][tidy.som_fit()]): the scaling is undone, `augment()` gives back
#' the factors, and `tidy()` gives the prototype of a factor coded by
#' indicators as one column per level, named `<variable>_<level>`, the
#' proportion of the level in the cluster. An ordered factor coded by
#' integers has its mean code. `augment()` needs the data kept in the
#' clustering (`keep_data = TRUE`, the default) for the distances; for the
#' kernel k-means, `data` gives the observations in any tabular form.
#'
#' @param x a k-means clustering, an object of class `"kmeans_fit"` (see
#'   [fit()][fit.kmeans_model()]).
#' @param data the training observations, a data frame or a matrix with one
#'   row per observation, by default those kept in a standard k-means.
#' @param ... not used.
#' @returns A data frame:
#'
#'   - `augment()`: `data` with the columns `.cluster`, the cluster of each
#'     observation, and `.distance`, the distance between the observation
#'     and the prototype of its cluster, computed on the scaled and coded
#'     data;
#'   - `tidy()`: one row per cluster, with columns `cluster`, `size` (its
#'     number of observations) and, for the standard k-means, one column
#'     per variable, or per level of a factor, with its prototype (the
#'     names are made unique if they clash with the other names);
#'   - `glance()`: one row with columns `clusters` (the number of
#'     clusters), `observations` (the number of training observations),
#'     `quantisation_error` (see [quantisation_error()]), `iterations` and
#'     `stable` (whether the partition is stable).
#' @family k-means
#' @examples
#' km <- fit(
#'   kmeans_model(3, scaling = "unit_variance"),
#'   ~ Sepal.Length + Petal.Width + Species,
#'   data = iris
#' )
#' head(augment(km))
#' tidy(km)
#' glance(km)
#' @name kmeans_tidiers
NULL

#' @rdname kmeans_tidiers
#' @export
augment.kmeans_fit <- function(x, data = NULL, ...) {
  rlang::check_dots_empty()
  if (is.null(x$data)) {
    cli::cli_abort(
      c("{.fn augment} needs the training data",
        "x" = "The k-means was fitted with {.code keep_data = FALSE}.",
        "i" = "Fit it with {.code keep_data = TRUE}."
      ),
      class = "yasomi_error_missing_data"
    )
  }
  if (is.null(data)) {
    if (inherits(x, "kmeans_kernel")) {
      cli::cli_abort(
        c("{.arg data} is required for a kernel k-means",
          "i" = "Give the training observations, for instance the data
            frame from which the kernel was computed."
        ),
        class = "yasomi_error_missing_data"
      )
    }
    data <- training_frame(x)
  }
  not_vectors <- !(is.data.frame(data) || is.matrix(data)) ||
    inherits(data, "kernel_matrix")
  if (not_vectors) {
    cli::cli_abort(
      c("{.arg data} must be a data frame or a matrix of observations",
        "x" = "{.arg data} is {.obj_type_friendly {data}}."
      ),
      class = "yasomi_error_unsupported"
    )
  }
  check_dimension(
    data, length(x$cluster),
    "one row per observation used to fit the k-means"
  )
  data <- as.data.frame(data)
  data$.cluster <- x$cluster
  data$.distance <- training_distances(x, x$cluster)
  data
}

#' @rdname kmeans_tidiers
#' @export
tidy.kmeans_fit <- function(x, ...) {
  rlang::check_dots_empty()
  k <- nrow(x$prototypes)
  result <- data.frame(
    cluster = seq_len(k), size = tabulate(x$cluster, k)
  )
  if (inherits(x, "kmeans_numeric")) {
    prototypes <- as.data.frame(undo_scaling(x$prototypes, x$scaling))
    if (is.null(colnames(x$prototypes))) {
      names(prototypes) <- paste0("V", seq_len(ncol(prototypes)))
    }
    result <- cbind(result, prototypes)
    names(result) <- make.unique(names(result))
    rownames(result) <- NULL
  }
  result
}

#' @rdname kmeans_tidiers
#' @export
glance.kmeans_fit <- function(x, ...) {
  rlang::check_dots_empty()
  trace <- x$trace
  last <- nrow(trace)
  data.frame(
    clusters = nrow(x$prototypes),
    observations = length(x$cluster),
    quantisation_error = quantisation_error(x),
    iterations = last,
    stable = trace$stable[last]
  )
}

#' Batch k-means loops
#'
#' `kmeans_numeric_lowlevel()` runs the batch k-means (Lloyd's algorithm) on
#' vector data, `kmeans_kernel_lowlevel()` the kernel k-means.
#'
#' @param data a numeric matrix of observations, or a kernel matrix.
#' @param prototypes the initial prototypes, one per row (coefficients over
#'   the observations for the kernel k-means).
#' @param weights the weights of the observations, or `NULL`.
#' @param max_iter the maximum number of iterations.
#' @param call the environment of the call, for the warning.
#' @returns A list with components `prototypes`, `cluster` (the cluster of
#'   each observation), `trace` (the training trace, one row per
#'   assignment), `stable` (whether the partition is stable) and `cache`
#'   (`NULL`, or `Kp` and `pnorms` for the kernel k-means).
#' @noRd
kmeans_numeric_lowlevel <- function(data, prototypes, weights, max_iter,
                                    call = rlang::caller_env()) {
  ncenters <- nrow(prototypes)
  if (is.null(weights)) {
    weights <- rep(1, nrow(data))
  }
  classif <- rep(NA, nrow(data))
  tr <- trace_recorder()
  for (i in 1:max_iter) {
    bmus <- bmu(prototypes, data, weights)
    nclassif <- bmus$clusters
    no_change <- identical(classif, nclassif)
    classif <- nclassif
    tr$add(1, NA, i, bmus$error, no_change)
    if (no_change) {
      break
    }
    ## prototypes update (this is slow); an empty cluster keeps its
    ## prototype
    for (j in 1:ncenters) {
      theclass <- classif == j
      total <- sum(weights[theclass])
      if (total > 0) {
        weighted <- sweep(
          data[theclass, , drop = FALSE], 1, weights[theclass], "*"
        )
        prototypes[j, ] <- colSums(weighted) / total
      }
    }
  }
  if (!no_change) {
    bmus <- bmu(prototypes, data, weights)
    classif <- bmus$clusters
    warn_kmeans_not_stable(max_iter, call = call)
    tr$add(1, NA, NA, bmus$error, FALSE)
  }
  list(
    prototypes = prototypes, cluster = classif, trace = tr$get(),
    stable = no_change, cache = NULL
  )
}

#' Best matching units of the next kernel k-means prototypes
#'
#' The k-means version of `fast_kernel_bmu()`: the prototypes are the
#' centres of mass of the clusters in the feature space, computed from
#' partial sums of the kernel over the clusters, and an empty cluster keeps
#' its previous prototype. `weighted_kernel_kmeans_bmu()` weights the
#' observations.
#'
#' @param cluster the current cluster of each observation.
#' @param nclust the number of clusters.
#' @param K the kernel matrix.
#' @param previous the previous prototypes, one row of coefficients over the
#'   observations per cluster.
#' @param weights the weights of the observations.
#' @returns As `fast_kernel_bmu()`, with a component `prototypes`, the
#'   coefficients of the prototypes.
#' @noRd
kernel_kmeans_bmu <- function(cluster, nclust, K, previous) {
  ### FIXME: could be faster (e.g., only diag(ps$bips) is needed)
  ps <- partial_sums(cluster, nclust, K)
  csize <- table(factor(cluster, levels = 1:nclust))
  kp <- sweep(ps$ps, 1, csize, "/")
  pnorms <- diag(ps$bips) / (csize^2)
  kept <- kernel_kmeans_keep_empty(kp, pnorms, csize, previous, K)
  kp <- kept$kp
  pnorms <- kept$pnorms
  predistances <- sweep(-2 * kp, 1, pnorms, "+")
  bmu <- apply(predistances, 2, which.min)
  error <- mean(predistances[cbind(bmu, seq_along(bmu))] + diag(K))
  list(
    clusters = bmu, error = error, Kp = t(kp), pnorms = pnorms,
    prototypes = kmeans_kernel_centres(cluster, nclust, NULL, previous)
  )
}

#' @rdname kernel_kmeans_bmu
#' @noRd
weighted_kernel_kmeans_bmu <- function(cluster, nclust, K, weights,
                                       previous) {
  ### FIXME: could be faster (e.g., only diag(ps$bips) is needed)
  ps <- weighted_partial_sums(cluster, nclust, K, weights)
  csize <- tapply(weights, factor(cluster, levels = 1:nclust), sum)
  csize[is.na(csize)] <- 0
  kp <- sweep(ps$ps, 1, csize, "/")
  pnorms <- diag(ps$bips) / (csize^2)
  kept <- kernel_kmeans_keep_empty(kp, pnorms, csize, previous, K)
  kp <- kept$kp
  pnorms <- kept$pnorms
  predistances <- sweep(-2 * kp, 1, pnorms, "+")
  bmu <- apply(predistances, 2, which.min)
  error <- sum(weights * (predistances[cbind(bmu, seq_along(bmu))] + diag(K))) /
    sum(weights)
  list(
    clusters = bmu, error = error, Kp = t(kp), pnorms = pnorms,
    prototypes = kmeans_kernel_centres(cluster, nclust, weights, previous)
  )
}

#' Keep the prototypes of the empty clusters of a kernel k-means
#'
#' Replaces the inner products with the observations and the squared norm
#' of the prototype of each empty cluster, undefined in the partial sums, by
#' those of its previous prototype.
#'
#' @param kp the inner products of the prototypes (rows) with the images of
#'   the observations (columns).
#' @param pnorms the squared norms of the prototypes.
#' @param csize the (weighted) sizes of the clusters.
#' @param previous the previous prototypes, one row of coefficients per
#'   cluster.
#' @param K the kernel matrix.
#' @returns A list with components `kp` and `pnorms`, corrected.
#' @noRd
kernel_kmeans_keep_empty <- function(kp, pnorms, csize, previous, K) {
  empty <- which(csize == 0)
  for (j in empty) {
    kp[j, ] <- c(previous[j, ] %*% K)
    pnorms[j] <- c(previous[j, ] %*% kp[j, ])
  }
  list(kp = kp, pnorms = pnorms)
}

#' Prototypes of a kernel k-means
#'
#' @param cluster the cluster of each observation.
#' @param nclust the number of clusters.
#' @param weights the weights of the observations, or `NULL`.
#' @param previous the previous prototypes, kept for the empty clusters.
#' @returns The coefficients of the prototypes over the observations, one
#'   row per cluster: the centres of mass of the clusters.
#' @noRd
kmeans_kernel_centres <- function(cluster, nclust, weights, previous) {
  if (is.null(weights)) {
    weights <- rep(1, length(cluster))
  }
  prototypes <- previous
  for (j in seq_len(nclust)) {
    mask <- cluster == j
    total <- sum(weights[mask])
    if (total > 0) {
      prototypes[j, ] <- ifelse(mask, weights / total, 0)
    }
  }
  prototypes
}


#' @rdname kmeans_numeric_lowlevel
#' @noRd
kmeans_kernel_lowlevel <- function(data, prototypes, weights, max_iter,
                                   call = rlang::caller_env()) {
  ncenters <- nrow(prototypes)
  classif <- rep(NA, nrow(data))
  tr <- trace_recorder()
  ## initialisation round
  bmus <- kernel_bmu(prototypes, data, weights)
  classif <- bmus$clusters
  tr$add(1, NA, 1, bmus$error, FALSE)
  no_change <- FALSE
  for (i in seq_len(max_iter - 1L) + 1L) {
    if (is.null(weights)) {
      bmus <- kernel_kmeans_bmu(classif, ncenters, data, prototypes)
    } else {
      bmus <- weighted_kernel_kmeans_bmu(
        classif, ncenters, data, weights, prototypes
      )
    }
    prototypes <- bmus$prototypes
    nclassif <- bmus$clusters
    no_change <- identical(classif, nclassif)
    classif <- nclassif
    tr$add(1, NA, i, bmus$error, no_change)
    if (no_change) {
      break
    }
  }
  ## for latter use
  prototypes <- kmeans_kernel_centres(classif, ncenters, weights, prototypes)
  ### FIXME: this is slow
  kp <- tcrossprod(data, prototypes)
  pnorms <- double(nrow(prototypes))
  for (i in seq_along(pnorms)) {
    pnorms[i] <- c(prototypes[i, ] %*% kp[, i])
  }
  if (!no_change) {
    if (is.null(weights)) {
      bmus <- kernel_kmeans_bmu(classif, ncenters, data, prototypes)
    } else {
      bmus <- weighted_kernel_kmeans_bmu(
        classif, ncenters, data, weights, prototypes
      )
    }
    classif <- bmus$clusters
    warn_kmeans_not_stable(max_iter, call = call)
    tr$add(1, NA, NA, bmus$error, FALSE)
  }
  list(
    prototypes = prototypes, cluster = classif, trace = tr$get(),
    stable = no_change, cache = list(Kp = kp, pnorms = pnorms)
  )
}

#' Warn that a batch k-means did not reach a stable partition
#'
#' @param max_iter the maximal number of iterations.
#' @param call the environment of the call, for the warning message.
#' @returns `NULL`, invisibly.
#' @noRd
warn_kmeans_not_stable <- function(max_iter, call = rlang::caller_env()) {
  cli::cli_warn(
    c("The clustering did not reach a stable partition",
      "i" = "The partition still changed after {max_iter}
                           iteration{?s}: increase {.arg max_iter} in
                           {.fn kmeans_model}."
    ),
    class = "yasomi_warning_not_stable", call = call
  )
  invisible(NULL)
}

#' Report the progress of a batch k-means
#'
#' @param trace the trace of the clustering, recorded by `trace_recorder()`
#'   with one step and one row per iteration.
#' @param converged whether the clustering reached a stable partition.
#' @returns `NULL`, invisibly.
#' @noRd
report_kmeans <- function(trace, converged) {
  epochs <- trace[!is.na(trace$iteration), ]
  lines <- paste0(
    "Iteration ", epochs$iteration, ": error ",
    vapply(epochs$error, format, character(1), digits = 6)
  )
  cli::cli_inform(
    c(
      "i" = "Batch k-means, {nrow(epochs)} iteration{?s}{if (converged)
               \" (stable)\" else \" (not stable)\"}.",
      rlang::set_names(lines, rep("*", length(lines))),
      "v" = "Final quantisation error:
               {format(trace$error[nrow(trace)], digits = 6)}."
    ),
    class = "yasomi_message_training"
  )
  invisible(NULL)
}
