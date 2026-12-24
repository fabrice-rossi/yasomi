#' Specify a batch k-means clustering
#'
#' `kmeans_model()` specifies a k-means clustering, which [fit()] then
#' applies to data. The batch k-means (Lloyd's algorithm) alternates the
#' assignment of the observations to their closest prototype and the
#' replacement of each prototype by the centre of mass of its cluster, until
#' the partition is stable.
#'
#' A k-means is a self-organising map without neighbourhood: each unit is a
#' cluster, and its prototype depends on its own observations only. The
#' specification follows that of a map ([som_model()]), and [fit()] accepts
#' the same data: vectors, with missing values and factors, dissimilarities,
#' kernels, and their approximations (see [fit()][fit.kmeans_model()]).
#'
#' @section Initialisation:
#' The initial prototypes are drawn at random by default, with the seeding
#' of k-means++ (`som_init_random("kmeans++")`, see [som_init_random()]):
#' observations spread over the data, each drawn with a probability
#' proportional to its squared distance to the closest one already drawn.
#' The result of a k-means depends on its initial prototypes. [fit()]
#' therefore draws them `n_init` times and keeps the clustering of lowest
#' quantisation error, the first one when several starts reach it. Set the
#' seed of the random number generator of R with [set.seed()] to reproduce a
#' clustering.
#'
#' With robust updates, the default is `som_init_random("kmeans++", cap =
#' 0.2)`. The outliers are far from the other observations, so that
#' k-means++ starts from them, and the robust updates cannot move a
#' prototype away from an outlier that is alone in its cluster. The cap
#' makes the farthest fifth of the observations no more likely than the
#' others (see [som_init_random()]): raise it for data with more than 20% of
#' outliers.
#'
#' The initial prototypes can also be given, as a matrix (one row per
#' cluster), with [som_init_given()], or as a k-means or a map fitted to
#' the same type of data: there is then a single start. The other random
#' methods of [som_init_random()] are available. The PCA and layout
#' initialisations, which need a prior structure, are not.
#'
#' @section Algorithm:
#' `algorithm` is the algorithm of a map, [som_batch()], whose options
#' apply to the k-means:
#'
#' - `max_iter`: the maximum number of iterations, 75 by default;
#' - `robust`: the robust updates of [som_robust()], which limit the
#'   influence of the outliers on the prototypes. The iterations go on until
#'   the robust weights are stable too: the sum of their changes must be at
#'   most a ten-thousandth of their sum. The quantisation error, which
#'   the outliers dominate, does not choose the best start: it is replaced
#'   by a robust error (see below);
#' - `adaptive`: the adaptive weights of the variables, of groups of
#'   variables or of several dissimilarities ([som_adaptive()]). The k-means
#'   minimises the quantisation error weighted by them, their product
#'   being 1. The sparse weights (`som_adaptive(sparse = TRUE)`) leave out
#'   the variables that the clusters do not separate more than chance (see
#'   the section "Sparse weights").
#'
#' `annealing` and `cut` concern the neighbourhood of a map: the first is
#' not used, and the second cannot be changed. The online algorithm
#' ([som_online()]) and the median one ([som_median()]) are not available
#' for a k-means.
#'
#' The robust error of a start is \eqn{s^2 \sum_i w_i \rho(d_i / s) / \sum_i
#' w_i}{s^2 sum_i w[i] rho(d[i] / s) / sum_i w[i]}, where \eqn{d_i}{d[i]} is
#' the distance between the observation \eqn{i} and its prototype,
#' \eqn{w_i}{w[i]} its weight, and \eqn{s} the weighted median of the
#' distances (Yohai and Zamar, 1988). The loss \eqn{\rho} is that of the
#' robust weights: \eqn{\rho(u) = u^2} for the small values of \eqn{u},
#' then with \eqn{c} the tuning constant,
#' \eqn{2 c u - c^2} beyond \eqn{c} for `"huber"`, and
#' \eqn{c^2 (1 - (1 - (u / c)^2)^3) / 3}, constant beyond \eqn{c}, for
#' `"bisquare"`. Without outliers, the robust error is thus close to the
#' quantisation error. For `"absolute"` and `"median"`, it is the square of
#' the mean distance.
#'
#' @section Sparse weights:
#' With `som_batch(adaptive = som_adaptive(sparse = TRUE))`, each start
#' selects its variables, or its dissimilarities, as a map does (see
#' [som_adaptive()]), and the start of lowest error is kept. The sparse
#' weights also re-weight the variables they keep, which changes the
#' clusters. With `refit = TRUE`, the default, the selection is therefore
#' followed by a k-means of the variables kept, with equal weights on the
#' standardised variables. It is fitted as any k-means, from `n_init` new
#' starts, or from the sparse prototypes when the initial prototypes are
#' given; `refit_radius` is not used. The `starts` of the result are then
#' those of the refit, and its `sparse` component describes the selection,
#' with its own `starts`.
#'
#' A k-means starts at random, and each start may select other variables.
#' The starts are compared by their error at the end of the selection, and
#' the best of several starts keeps fewer noise variables: with as many
#' noise variables as real ones added to four data sets, 0.8 on average
#' for a single start, 0.4 for the best of five and 0.3 for the best of
#' ten. The clusters improved up to five starts. [fit()] therefore warns
#' when the sparse weights have fewer than five random starts (class
#' `"yasomi_warning_random_sparse"`). More than ten starts did not improve
#' the clusters: the error is lower when fewer variables are kept, so that
#' more starts also leave out more often the variables that the clusters
#' separate least. The sparse weights of a map ([som_model()] with the same
#' algorithm) need no random start, and kept as many noise variables as the
#' best of ten starts.
#'
#' @section Scaling and factors:
#' Vector data are scaled and their factors coded as by a map: `scaling`,
#' `factors` and `ordered` are those of [som_model()] (see its sections
#' "Scaling" and "Factors"), and [fit()][fit.kmeans_model()] takes a
#' formula. The prototype of a factor coded by indicators holds the
#' (weighted, coded) frequencies of its levels in the cluster, which
#' [tidy()][kmeans_tidiers] gives as proportions.
#'
#' @param k the number of clusters.
#' @param init the initialisation of the prototypes: an object created by
#'   [som_init_random()] or [som_init_given()], a matrix of initial
#'   prototypes, in the space of the scaled data, or a fitted k-means or
#'   map. By default (`NULL`), k-means++, with capped distances for robust
#'   updates (see the section "Initialisation").
#' @param n_init the number of random starts (10 by default), among which
#'   the best clustering is kept. Given prototypes are used once.
#' @param algorithm the algorithm, given by [som_batch()] (see the section
#'   "Algorithm").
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
#'   `init` (the initialisation, chosen when it is not given), `n_init`,
#'   `algorithm`, `scaling`, `factors`, `ordered` and `args`, the arguments
#'   as they were given, for `update()`, which returns the specification
#'   with some of them changed.
#' @seealso [som_model()] for self-organising maps, which provide both a
#'   clustering and a visualisation; [stats::kmeans()] for the
#'   implementations of the stats package.
#' @references Arthur, D. and Vassilvitskii, S. (2007) k-means++: the
#'   advantages of careful seeding, in: *Proceedings of the 18th Annual
#'   ACM-SIAM Symposium on Discrete Algorithms (SODA 2007)*, pp. 1027--1035.
#'
#'   Yohai, V. J. and Zamar, R. H. (1988) High breakdown-point estimates of
#'   regression by means of the minimization of an efficient scale,
#'   *Journal of the American Statistical Association*, 83, 406--413.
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
#' # robust updates, and adaptive weights of the variables
#' kmeans_model(3, algorithm = som_batch(robust = TRUE))
#' adaptive <- fit(kmeans_model(3, algorithm = som_batch(adaptive = TRUE)), U)
#' adaptive$variable_weights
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
kmeans_model <- function(k, init = NULL, n_init = 10,
                         algorithm = som_batch(),
                         scaling = c("none", "centre", "unit_variance"),
                         factors = c("balanced", "raw", "standardised", "famd"),
                         ordered = c("indicators", "integer")) {
  check_count(k)
  check_count(n_init)
  check_kmeans_algorithm(algorithm)
  scaling <- rlang::arg_match(scaling)
  factors <- rlang::arg_match(factors)
  ordered <- rlang::arg_match(ordered)
  args <- list(
    k = k, init = init, n_init = n_init, algorithm = algorithm,
    scaling = scaling, factors = factors, ordered = ordered
  )
  if (is.null(init)) {
    # k-means++ starts from the outliers, unless their distances are capped
    robust <- !is.null(algorithm$robust)
    init <- som_init_random("kmeans++", cap = if (robust) 0.2 else 0)
  }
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
      k = k, init = init, n_init = n_init, algorithm = algorithm,
      scaling = scaling, factors = factors, ordered = ordered, args = args
    ),
    class = "kmeans_model"
  )
}

#' Check the algorithm of a k-means
#'
#' Refuses the algorithms and the options of a map that a k-means does not
#' have.
#'
#' @param algorithm the value to check.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_kmeans_algorithm <- function(algorithm, call = rlang::caller_env()) {
  check_algorithm(algorithm, call = call)
  if (!inherits(algorithm, "som_batch")) {
    # nolint next: object_usage_linter. Used in a cli message.
    name <- if (inherits(algorithm, "som_online")) "online" else "median"
    cli::cli_abort(
      c("The {name} algorithm is not available for a k-means",
        "i" = "Use the batch algorithm, {.fn som_batch}."
      ),
      class = "yasomi_error_unsupported", call = call
    )
  }
  if (!algorithm$cut %in% c(0, som_batch()$cut)) {
    cli::cli_abort(
      c("{.arg cut} does not apply to a k-means",
        "x" = "It is {.val {algorithm$cut}} in {.arg algorithm}.",
        "i" = "Leave it to its default in {.fn som_batch}: the clusters
          have no neighbourhood whose small influences could be ignored."
      ),
      class = "yasomi_error_unsupported", call = call
    )
  }
  invisible(NULL)
}

#' Maximum number of iterations of a k-means
#'
#' @param model a k-means specification.
#' @returns The `max_iter` of its algorithm, 75 when it was not given.
#' @noRd
kmeans_max_iter <- function(model) {
  model$algorithm$max_iter %||% 75
}

#' @rdname kmeans_model
#' @param object a k-means specification, created by `kmeans_model()`.
#' @param ... for `update()`, the arguments of `kmeans_model()` to change, by
#'   name; `NULL` restores the default value of an argument.
#' @export
update.kmeans_model <- function(object, ...) {
  args <- updated_arguments(
    object$args, list(...), kmeans_model, "kmeans_model", "k = 4"
  )
  args$k <- args$k %||% object$k
  rlang::exec(kmeans_model, !!!args)
}

#' Fit a k-means clustering to data
#'
#' The [fit()] method for the specifications created by [kmeans_model()].
#' The type of the data selects the variant of the k-means, as for a map:
#'
#' - a numeric matrix or a data frame (vector data): the standard k-means,
#'   whose prototypes are vectors;
#' - a `"dist"` object (dissimilarities between the observations): the
#'   *relational* k-means (Hathaway, Davenport and Bezdek, 1989), whose
#'   prototypes are linear combinations of the observations;
#' - a list of `"dist"` objects: the relational k-means of their
#'   combination, whose weights can be adapted by [som_adaptive()] (see the
#'   section "Several dissimilarities" of [fit()][fit.som_model()]);
#' - a kernel matrix (a `"kernel_matrix"` object, see
#'   [as_kernel_matrix()]): the *kernel* k-means, which (implicitly)
#'   clusters the data in the feature space of the kernel;
#' - a Nyström approximation of dissimilarities or of a kernel
#'   ([nystrom_data()]), or the principal coordinates of vector data
#'   ([reduced_data()]): the k-means of their coordinates.
#'
#' For dissimilarities and kernels, the prototypes are given by their
#' coefficients over the observations, one row per cluster and one column
#' per observation: the weights of the observations in the centre of mass of
#' the cluster.
#'
#' The factors of a data frame, and its character and logical columns, are
#' coded by the indicators of their levels, or by integer codes, as by a
#' map: the `factors` and `ordered` arguments of [kmeans_model()] choose
#' the coding, described in the section "Factors" of [som_model()]. A
#' one-sided formula selects and transforms the variables, without
#' interactions, as for a map (see [fit()][fit.som_model()]); the formula
#' can also come first, `fit(model, ~ x + y, data)`.
#'
#' Vector data may contain missing values, as long as each observation and
#' each variable has an observed value: the distances and the centres of
#' mass are computed on the observed values, as by a map.
#'
#' The k-means accepts neither contingency tables (`"table"` objects) nor
#' surveys ([disjunctive_table()]), which [som_model()] maps by KORRESP and
#' KDISJ.
#'
#' A cluster that loses all its observations keeps its prototype. A warning
#' of class `"yasomi_warning_not_stable"` is given when the partition is not
#' stable after the maximum number of iterations: the final partition is
#' then the assignment of the observations to the last prototypes. With
#' several starts, only the one that is kept can give this warning.
#'
#' @param object a k-means specification, created by [kmeans_model()].
#' @param data the data to cluster: a numeric matrix or data frame of
#'   observations, a data frame with factors, dissimilarities, a kernel
#'   matrix, or an approximation of them (see Details).
#' @param formula `NULL` (default) or a one-sided formula of the variables
#'   of `data` (see Details).
#' @param ... not used.
#' @param weights optional weights of the observations, which act as
#'   replication counts.
#' @param keep_data whether the data are kept in the result.
#' @param keep_history whether the prototypes used by each assignment of
#'   the observations are kept in the result.
#' @param verbose whether to report the quantisation error of each iteration
#'   at the end of the clustering, in a message of class
#'   `"yasomi_message_training"`.
#' @returns An object of class `"kmeans_fit"`, and of a class specific to
#'   the data: `"kmeans_numeric"`, `"kmeans_relational"` or
#'   `"kmeans_kernel"` (and `"kmeans_nystrom"` or `"kmeans_reduced"` before
#'   `"kmeans_numeric"` for the approximations). It is a list with components
#'
#'   - `model`: the specification;
#'   - `prototypes`: the prototypes, one per row (coefficients over the
#'     observations for dissimilarities and kernels);
#'   - `cluster`: the cluster of each observation, an integer vector;
#'   - `trace`: the training trace of the start that is kept, a data frame
#'     with one row per assignment of the observations and columns
#'     `iteration` (`NA` for the final assignment when the maximum number
#'     of iterations is reached), `error` (the quantisation error, see
#'     [quantisation_error()]) and `stable` (whether the assignment left
#'     the partition, and the robust weights, unchanged);
#'   - `starts`: a data frame with one row per start and columns `error`,
#'     its final quantisation error, `loss`, which chooses the best start
#'     (the same error; with robust updates, the robust error described in
#'     [kmeans_model()]; with sparse weights, the error at the end of the
#'     selection of the variables), `iterations`, `stable`, and `best`,
#'     `TRUE` for the start that is kept;
#'   - `data`: the data, when `keep_data` is `TRUE`, scaled and coded as
#'     the prototypes (see [augment()][kmeans_tidiers] for the data in
#'     their units);
#'   - `weights`: the weights of the observations (`NULL` without weights);
#'   - `scaling`: the centres and the scales of the variables of vector
#'     data, `NULL` without scaling (see [kmeans_model()]);
#'   - `history`: when `keep_history` is `TRUE`, the prototypes used by each
#'     assignment, an array with one slice per row of `trace`;
#'   - `cache`: for dissimilarities and kernels, intermediate results of
#'     the computations of distances to the prototypes;
#'   - `robust_weights`: with the robust weights of [som_robust()], those of
#'     the observations, small for the outliers;
#'   - `variable_weights`, `dissimilarity_weights` and `weight_history`:
#'     with adaptive weights, the weights of the variables, or of several
#'     dissimilarities, and their successive values (see the value of
#'     [fit()][fit.som_model()]);
#'   - `sparse`: with sparse weights, the selection of the variables by
#'     the start that is kept, as for a map (see the value of
#'     [fit()][fit.som_model()]): the `weights` at its end, the `views` kept,
#'     the `margin` and its `trace`, and with a refit `starts`, the starts
#'     of the selection.
#' @references Hathaway, R. J., Davenport, J. W. and Bezdek, J. C. (1989)
#'   Relational duals of the c-means clustering algorithms, *Pattern
#'   Recognition*, 22(2), 205--212.
#' @seealso [predict()][predict.kmeans_numeric()] to assign new observations to
#'   the clusters, and [tidy()][kmeans_tidiers] for the prototypes in the
#'   units of the data.
#' @family k-means
#' @examples
#' X <- scale(iris[1:4])
#' km <- fit(kmeans_model(3), X)
#' km
#' table(km$cluster, iris$Species)
#' # the ten starts
#' km$starts
#'
#' # the species as a factor, coded by the indicators of its levels
#' fkm <- fit(kmeans_model(3, scaling = "unit_variance"), iris)
#' table(fkm$cluster, iris$Species)
#'
#' # dissimilarities, and a kernel
#' rkm <- fit(kmeans_model(3), dist(X, method = "manhattan"))
#' kkm <- fit(kmeans_model(3), as_kernel_matrix(tcrossprod(X)))
#' # the prototypes in the original space
#' kkm$prototypes %*% X
#' @export
fit.kmeans_model <- function(object, data, formula = NULL, ...,
                             weights = NULL, keep_data = TRUE,
                             keep_history = FALSE, verbose = FALSE) {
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
  check_flag(keep_history)
  check_flag(verbose)
  arguments <- formula_first(data, formula)
  check_not_table(arguments$data)
  data <- prepare_training_data(arguments$data, arguments$formula, object)
  check_scaling(object, data)
  check_median_update(object$algorithm, data)
  if (!is.null(weights)) {
    check_weights(weights, data_size(data))
  }
  km <- best_kmeans(
    object, data, weights, keep_history,
    call = rlang::current_env()
  )
  if (!keep_data) {
    km["data"] <- list(NULL)
  }
  if (verbose) {
    report_kmeans(km)
  }
  random <- inherits(object$init, "som_init_random")
  sparse <- isTRUE(object$algorithm$adaptive$sparse)
  if (random && sparse && object$n_init < 5L) {
    warn_few_sparse_starts(object$n_init)
  }
  if (!is_stable(km)) {
    warn_kmeans_not_stable(kmeans_max_iter(object))
  }
  km
}

#' Refuse the tables that only a map analyses
#'
#' @param data the data given to `fit()`.
#' @param call the environment of the call, for the error message.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_not_table <- function(data, call = rlang::caller_env()) {
  if (inherits(data, "table")) {
    cli::cli_abort(
      c("The k-means cannot cluster a contingency table",
        "i" = "Map its rows and its columns with {.fn som_model}
          (KORRESP), or give the counts of its rows as vectors, with
          {.fn unclass}."
      ),
      class = "yasomi_error_unsupported", call = call
    )
  }
  if (inherits(data, "disjunctive_table")) {
    cli::cli_abort(
      c("The k-means cannot cluster a disjunctive table",
        "i" = "Map its individuals and its levels with {.fn som_model}
          (KDISJ), or give the data frame of the factors, whose levels the
          k-means codes by their indicators."
      ),
      class = "yasomi_error_unsupported", call = call
    )
  }
  invisible(NULL)
}

#' The best of the starts of a k-means
#'
#' Fits the map without neighbourhood of the specification from each random
#' start and keeps the first one of lowest loss. A start is better only
#' when it improves the loss beyond the rounding errors, so that the choice
#' between equal clusterings does not depend on the platform, nor on the
#' representation of the data.
#'
#' @param model a k-means specification.
#' @param data the data, prepared by `prepare_training_data()`.
#' @param weights the weights of the observations, or `NULL`.
#' @param keep_history whether to keep the prototypes of each assignment.
#' @param call the environment of the call, for the messages.
#' @returns The fitted k-means, with its data.
#' @noRd
best_kmeans <- function(model, data, weights, keep_history, call) {
  som <- kmeans_som_model(model)
  adaptive <- model$algorithm$adaptive
  refit <- isTRUE(adaptive$sparse) && adaptive$refit
  if (refit) {
    ## the starts select the variables, and the refit follows them
    som$algorithm$adaptive$refit <- FALSE
  }
  random <- inherits(model$init, "som_init_random")
  n_starts <- if (random) model$n_init else 1L
  starts <- vector("list", n_starts)
  best <- NULL
  with_negative_summary(
    for (i in seq_len(n_starts)) {
      ## fit() warns once about the random starts of sparse weights
      map <- withCallingHandlers(
        fit_som(data, som, weights,
          keep_data = TRUE, keep_history = keep_history, verbose = FALSE,
          call = call
        ),
        yasomi_warning_random_sparse = function(cnd) rlang::cnd_muffle(cnd)
      )
      last <- nrow(map$trace)
      starts[[i]] <- data.frame(
        error = map$trace$error[last], loss = kmeans_loss(map, model$algorithm),
        iterations = sum(!is.na(map$trace$iteration)),
        stable = map$trace$stable[last]
      )
      if (i == 1L || starts[[i]]$loss < (1 - 1e-8) * starts[[best]]$loss) {
        best <- i
        best_map <- map
      }
    },
    call = call
  )
  starts <- do.call(rbind, starts)
  starts$best <- seq_len(n_starts) == best
  clustering <- new_kmeans_fit(model, best_map, starts)
  if (refit) {
    clustering <- sparse_refit(
      model, data, weights, clustering, keep_history, call
    )
  }
  clustering
}

#' Refit a k-means on the variables kept by its sparse weights
#'
#' The sparse weights re-weight the variables they keep, which changes the
#' clusters. The refit is a k-means of the views kept with their initial
#' weights, those of standardised views (see `refit_weights()`), fitted as
#' any k-means: the best of the starts of the specification, or from the
#' sparse prototypes when the initial prototypes are given. In the study of
#' #231, new starts gave clusters much closer to those of the variables
#' that matter than a refit from the sparse prototypes of each start.
#'
#' @inheritParams best_kmeans
#' @param selection the k-means with sparse weights that selected the views.
#' @returns The refitted k-means, with the weights of the refit, its own
#'   `starts`, and the `sparse` component of the selection, to which the
#'   `starts` of the selection are added.
#' @noRd
sparse_refit <- function(model, data, weights, selection, keep_history,
                         call) {
  adaptive <- model$algorithm$adaptive
  kept <- selection$sparse$views$kept
  plain <- model
  plain$algorithm$adaptive <- NULL
  plain$scaling <- "none"
  given <- !inherits(model$init, "som_init_random")
  if (inherits(data, "dist_list")) {
    squared <- lapply(data, function(d) as.matrix(d)^2)
    chance <- dissimilarity_chance(
      squared, weights %||% rep(1, nrow(squared[[1]])),
      adaptive_groups(adaptive), adaptive$margin
    )
    alpha <- refit_weights(chance, kept, floor = 0)
    names(alpha) <- names(data)
    if (given) {
      plain$init <- som_init_given(selection$prototypes)
    }
    refitted <- best_kmeans(
      plain, combine_dissimilarities(data, alpha), weights, keep_history, call
    )
    refitted$dissimilarity_weights <- alpha
  } else {
    coding <- attr(data, "coding")
    attr(data, "coding") <- NULL
    scaling <- data_scaling(data, weights, model$scaling, coding)
    scaled <- apply_scaling(data, scaling)
    chance <- vector_chance(
      scaled, weights %||% rep(1, nrow(scaled)),
      adaptive_columns(adaptive, coding), adaptive$margin
    )
    lambda <- stats::setNames(
      refit_weights(chance, kept, floor = 1e-12), colnames(scaled)
    )
    if (given) {
      ## the sparse prototypes, from their weights to those of the refit
      plain$init <- som_init_given(sweep(
        selection$prototypes, 2,
        sqrt(lambda / selection$variable_weights), "*"
      ))
    }
    refitted <- best_kmeans(
      plain, sweep(scaled, 2, sqrt(lambda), "*"), weights, keep_history, call
    )
    refitted$scaling <- fold_variable_weights(scaling, lambda)
    refitted$coding <- coding
    refitted$variable_weights <- lambda
  }
  refitted$model <- model
  refitted$weight_history <- selection$weight_history
  refitted$sparse <- c(selection$sparse, list(starts = selection$starts))
  refitted
}

#' The map without neighbourhood of a k-means
#'
#' A k-means is trained as a map whose units, in a row, do not influence each
#' other: a zero-one neighbourhood of radius 0.5, smaller than the distance
#' between two units, in the stepwise annealing, with a single radius. The
#' component `kmeans` of the specification, read by `model_control()`,
#' gives the loops the conventions of the k-means (see
#' `batch_schedule()`).
#'
#' @param model a k-means specification.
#' @returns A SOM specification.
#' @noRd
kmeans_som_model <- function(model) {
  algorithm <- model$algorithm
  algorithm$annealing <- "stepwise"
  algorithm$max_iter <- kmeans_max_iter(model)
  algorithm$cut <- 0
  som <- som_model(som_grid(model$k, 1),
    neighbourhood = "zero_one", steps = 1, init = model$init,
    algorithm = algorithm, scaling = model$scaling, factors = model$factors,
    ordered = model$ordered
  )
  som$radii <- 0.5
  som$kmeans <- TRUE
  som
}

#' Turn the map without neighbourhood of a k-means into a k-means, and back
#'
#' `new_kmeans_fit()` makes the fitted k-means from its map.
#' `kmeans_map()` gives the map back: the functions that do not use the
#' grid of a map then apply to a k-means.
#'
#' @param model the k-means specification.
#' @param map the fitted map (see `kmeans_som_model()`).
#' @param starts the data frame describing the starts.
#' @returns An object of class `"kmeans_fit"`, or `"som_fit"` for
#'   `kmeans_map()`.
#' @noRd
new_kmeans_fit <- function(model, map, starts) {
  others <- c(
    "data", "weights", "scaling", "coding", "history", "cache",
    "robust_weights", "variable_weights", "dissimilarity_weights",
    "weight_history", "sparse", "nystrom", "reduction"
  )
  trace <- map$trace[c("iteration", "error", "stable")]
  if (!is.null(map$sparse)) {
    map$sparse$trace <- map$sparse$trace[c("iteration", "error", "stable")]
  }
  prototypes <- unname(map$prototypes)
  # the variables name the prototypes of vector data
  colnames(prototypes) <- if (som_type(map) == "numerical") {
    colnames(map$prototypes)
  }
  structure(
    c(
      list(
        model = model, prototypes = prototypes, cluster = map$unit,
        trace = trace, starts = starts
      ),
      unclass(map)[intersect(others, names(map))]
    ),
    class = sub("^som_", "kmeans_", class(map))
  )
}

#' @rdname new_kmeans_fit
#' @param object a fitted k-means.
#' @noRd
kmeans_map <- function(object) {
  map <- unclass(object)
  map$model <- kmeans_som_model(object$model)
  map$unit <- map$cluster
  map$cluster <- NULL
  structure(map, class = sub("^kmeans_", "som_", class(object)))
}

#' The map of a fitted object
#'
#' The entry check of the functions that describe a map by its units and
#' its prototypes, without its grid: they accept a k-means, whose clusters
#' are the units of a map in a row (see `kmeans_map()`).
#'
#' @param object the value to check.
#' @param arg the name of the argument, for the error message.
#' @param call the environment of the call, for the error message.
#' @returns `object` when it is a fitted map, or the map of a k-means.
#' @noRd
as_fitted_map <- function(object, arg = rlang::caller_arg(object),
                          call = rlang::caller_env()) {
  if (inherits(object, "kmeans_fit")) {
    return(kmeans_map(object))
  }
  check_som_fit(object, arg = arg, call = call)
  object
}

#' Whether the partition of a k-means is stable
#'
#' @param object a fitted k-means.
#' @returns A logical value.
#' @noRd
is_stable <- function(object) {
  object$trace$stable[nrow(object$trace)]
}

#' Loss that chooses the best start of a k-means
#'
#' The quantisation error or, with robust updates, the square of the tau
#' scale of Yohai and Zamar (1988) of the distances to the prototypes,
#' described in `kmeans_model()`: the quantisation error would favour the
#' starts whose prototypes follow the outliers. The adaptive weights, of
#' product 1, keep the quantisation errors of the starts comparable. With
#' sparse weights, the starts are compared by their errors at the end of
#' the selection of the variables, as in the study of #231.
#'
#' @param map the fitted map of a start, with its data.
#' @param algorithm the algorithm of the k-means.
#' @returns A number.
#' @noRd
kmeans_loss <- function(map, algorithm) {
  robust <- algorithm$robust
  if (!is.null(map$sparse)) {
    ## the error of the selection, before the refit
    return(map$sparse$trace$error[nrow(map$sparse$trace)])
  }
  if (is.null(robust)) {
    return(map$trace$error[nrow(map$trace)])
  }
  distances <- training_distances(map)
  weights <- map$weights %||% rep(1, length(distances))
  if (robust$method %in% c("absolute", "median")) {
    return(weighted_average(distances, weights)^2)
  }
  scale <- weighted_median(distances, weights)
  if (scale == 0) {
    return(0)
  }
  u <- distances / scale
  tuning <- robust$tuning
  loss <- if (robust$method == "huber") {
    ifelse(u <= tuning, u^2, 2 * tuning * u - tuning^2)
  } else {
    tuning^2 / 3 * (1 - (1 - pmin(u / tuning, 1)^2)^3)
  }
  scale^2 * weighted_average(loss, weights)
}

#' Describe a k-means specification or clustering
#'
#' Print methods for the specifications created by [kmeans_model()] and the
#' clusterings returned by [fit()][fit.kmeans_model()]: the number of
#' clusters and, for a clustering, of observations, the final quantisation
#' error, the number of iterations and of starts, then the robust updates or
#' the adaptive weights, the scaling of the data and the coding of their
#' factors.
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
  # nolint next: object_usage_linter. Used in a cli message.
  max_iter <- kmeans_max_iter(x)
  cli::cli_format_method({
    cli::cli_h2("Batch k-means specification")
    cli::cli_ul()
    cli::cli_li("{.val {x$k}} cluster{?s}, at most {.val {max_iter}}
      iteration{?s}.")
    if (inherits(x$init, "som_init_random")) {
      cli::cli_li("Initialisation: {init_description(x$init)}, best of
        {.val {x$n_init}} start{?s}.")
    } else {
      cli::cli_li("Initialisation: {init_description(x$init)}.")
    }
    kmeans_cli_items(x, NULL)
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
  # nolint start: object_usage_linter. Used in a cli message.
  n_iter <- sum(!is.na(x$trace$iteration))
  n_starts <- nrow(x$starts)
  # nolint end
  cli::cli_format_method({
    cli::cli_h2(kmeans_title(x))
    cli::cli_ul()
    cli::cli_li("{.val {nrow(x$prototypes)}} cluster{?s} of {.val
      {length(x$cluster)}} observation{?s}.")
    cli::cli_li("Quantisation error: {.val {signif(quantisation_error(x),
      6)}}, after {.val {n_iter}} iteration{?s}{if (n_starts > 1)
      sprintf(\" (best of %d starts)\", n_starts)}.")
    nystrom_cli_item(x$nystrom)
    reduction_cli_item(x$reduction)
    kmeans_cli_items(x$model, x$coding)
    cli::cli_end()
  })
}

#' Title of the description of a k-means
#'
#' @param object a fitted k-means.
#' @returns A character string.
#' @noRd
kmeans_title <- function(object) {
  if (inherits(object, "kmeans_relational")) {
    "Relational batch k-means clustering"
  } else if (inherits(object, "kmeans_kernel")) {
    "Kernel batch k-means clustering"
  } else {
    "Batch k-means clustering"
  }
}

#' Describe the updates and the data of a k-means with cli
#'
#' @param model the specification of the k-means.
#' @param coding the coding of the variables of a clustering, or `NULL`.
#' @returns The value of the last cli call, used for its side effect.
#' @noRd
kmeans_cli_items <- function(model, coding) {
  if (is_adaptive(model$algorithm$adaptive)) {
    # the refit of a k-means has no radius
    # nolint next: object_usage_linter. Used in a cli message.
    weights <- sub(
      " from the radius [^)]*", "",
      adaptive_description(model$algorithm$adaptive)
    )
    cli::cli_li("Weights: {weights}.")
  }
  if (!is.null(model$algorithm$robust)) {
    # nolint next: object_usage_linter. Used in a cli message.
    robust <- robust_method_description(model$algorithm$robust)
    cli::cli_li("Robust updates: {robust}.")
  }
  scaling_cli_item(model$scaling)
  coding_cli_items(model, coding)
}

#' @rdname format.kmeans_model
#' @export
print.kmeans_fit <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Summarise a k-means clustering
#'
#' `summary()` measures how well the clusters of a k-means separate the
#' observations: the dispersion of each cluster, the proportion of the
#' variance that the clusters explain and, for vector data, an analysis of
#' variance of each variable.
#'
#' The sums of squares are those of the super-clusters of a map (see
#' [summary()][summary.som_super_cluster()]), computed in the space of the
#' scaled and coded data: the proportion of variance explained is one minus
#' the ratio of the sum of squares within the clusters to the total one,
#' and the pseudo-\eqn{F} statistic of Caliński and Harabasz (1974)
#' compares clusterings with different numbers of clusters (the larger, the
#' better). As for the super-clusters, these statistics are descriptive:
#' the clusters are built from the data, so that the p-values of the
#' analyses of variance are too small. The weights of the observations are
#' those used to fit the k-means.
#'
#' @param object a k-means clustering, an object of class `"kmeans_fit"`
#'   (see [fit()][fit.kmeans_model()]), fitted with `keep_data = TRUE`.
#' @param x an object of class `"summary_kmeans_fit"`.
#' @param ... not used.
#' @returns `summary()` returns an object of class `"summary_kmeans_fit"`, a
#'   list with components
#'
#'   - `clusters`: a data frame with one row per cluster, its number
#'     (`cluster`), its number of `observations` of positive weight, its
#'     `weight` (the total weight of its observations) and its
#'     `dispersion`, the weighted mean of the squared distances between its
#'     observations and its prototype (`NA` for an empty cluster);
#'   - `quantisation_error`: the quantisation error (see
#'     [quantisation_error()]);
#'   - `r_squared`: the proportion of variance explained by the clusters;
#'   - `pseudo_f`: the pseudo-\eqn{F} statistic (`NA` for a single
#'     cluster);
#'   - `anova`: for vector data, a data frame with one row per variable, its
#'     `f` statistic, `p_value` and `r_squared`; `NULL` otherwise;
#'   - `iterations`, `stable` and `starts`: the number of iterations of the
#'     start that is kept, whether its partition is stable, and the number
#'     of starts.
#'
#'   `print()` returns `x` invisibly and `format()` a character vector.
#' @references Caliński, T. and Harabasz, J. (1974) A dendrite method for
#'   cluster analysis, *Communications in Statistics*, 3(1), 1--27.
#' @family k-means
#' @examples
#' km <- fit(kmeans_model(3, scaling = "unit_variance"), iris[1:4])
#' summary(km)
#' @export
summary.kmeans_fit <- function(object, ...) {
  rlang::check_dots_empty()
  if (is.null(object$data)) {
    abort_missing_data("The summary of a k-means",
      hint = "Fit it with {.code keep_data = TRUE}."
    )
  }
  map <- kmeans_map(object)
  stats <- observation_sums(map)
  labels <- object$cluster
  k <- nrow(object$prototypes)
  positive <- stats$weights > 0
  total <- within_sum_squares(stats, rep(1L, length(labels)))
  within <- within_sum_squares(stats, labels)
  weight <- weighted_counts(labels, stats$weights, k)
  squared <- training_distances(map)^2
  dispersion <- weighted_counts(labels, stats$weights * squared, k) / weight
  clusters <- data.frame(
    cluster = seq_len(k),
    observations = tabulate(labels[positive], k),
    weight = weight,
    dispersion = ifelse(weight > 0, dispersion, NA_real_)
  )
  structure(
    list(
      title = kmeans_title(object), clusters = clusters,
      quantisation_error = quantisation_error(object),
      r_squared = 1 - within / total,
      pseudo_f = pseudo_f_statistic(
        total, within, sum(positive), length(unique(labels[positive]))
      ),
      anova = variable_anova(map, labels, stats$weights),
      iterations = sum(!is.na(object$trace$iteration)),
      stable = is_stable(object), starts = nrow(object$starts)
    ),
    class = "summary_kmeans_fit"
  )
}

#' @rdname summary.kmeans_fit
#' @export
format.summary_kmeans_fit <- function(x, ...) {
  # nolint next: object_usage_linter. Used in a cli message.
  status <- if (x$stable) "stable" else "not stable"
  cli::cli_format_method({
    cli::cli_h2(x$title)
    cli::cli_bullets(c(
      "*" = "{nrow(x$clusters)} cluster{?s}, with
             {.val {x$clusters$observations}} observations.",
      "*" = "Quantisation error: {.val {signif(x$quantisation_error, 6)}},
             after {.val {x$iterations}} iteration{?s} ({status}){if
             (x$starts > 1) sprintf(\", best of %d starts\", x$starts)}.",
      "*" = "Explained variance: {format_percent(x$r_squared)}.",
      "*" = "Pseudo-F: {format(x$pseudo_f, digits = 4)}."
    ))
    if (!is.null(x$anova)) {
      cli::cli_text("")
      cli::cli_text("Analysis of variance of the variables:")
      cli::cli_verbatim(utils::capture.output(print(
        data.frame(
          F = signif(x$anova$f, 4),
          p.value = format.pval(x$anova$p_value, digits = 3),
          R2 = round(x$anova$r_squared, 3),
          row.names = x$anova$variable
        )
      )))
    }
  })
}

#' @rdname summary.kmeans_fit
#' @export
print.summary_kmeans_fit <- function(x, ...) {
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
#'   other variables. The k-means of a Nyström approximation or of principal
#'   coordinates takes the new data of the corresponding map;
#' - the relational k-means takes the dissimilarities between the training
#'   observations (in rows) and the new observations (in columns), a list
#'   of such matrices for several dissimilarities;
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
#'
#' # the relational k-means
#' distances <- as.matrix(dist(X))
#' rkm <- fit(kmeans_model(3), as.dist(distances[train, train]))
#' head(predict(rkm, distances[train, -train]))
#' @export
predict.kmeans_numeric <- function(object, new_data, ...) {
  rlang::check_dots_empty()
  cluster_frame(new_data_units(kmeans_map(object), new_data,
    call = rlang::current_env()
  ))
}

#' @rdname predict.kmeans_numeric
#' @export
predict.kmeans_relational <- predict.kmeans_numeric

#' @rdname predict.kmeans_numeric
#' @export
predict.kmeans_kernel <- function(object, new_data, new_data_norms, ...) {
  rlang::check_dots_empty()
  cluster_frame(new_data_units(kmeans_map(object), new_data, new_data_norms,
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
#' integers has its mean code. The k-means of principal coordinates
#' ([reduced_data()]) has its prototypes in the original variables, but
#' `augment()` gives the coordinates. `augment()` needs the data kept in the
#' clustering (`keep_data = TRUE`, the default) for the distances, except
#' for the relational k-means; for the relational and kernel k-means, `data`
#' gives the observations in any tabular form.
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
#'     `stable` (whether the partition is stable), for the start that is
#'     kept.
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
  if (is.null(x$data) && !inherits(x, "kmeans_relational")) {
    cli::cli_abort(
      c("{.fn augment} needs the training data",
        "x" = "The k-means was fitted with {.code keep_data = FALSE}.",
        "i" = "Fit it with {.code keep_data = TRUE}."
      ),
      class = "yasomi_error_missing_data"
    )
  }
  if (is.null(data)) {
    if (!inherits(x, "kmeans_numeric")) {
      # nolint start: object_usage_linter. Used in a cli message.
      relational <- inherits(x, "kmeans_relational")
      type <- if (relational) "relational" else "kernel"
      source <- if (relational) "dissimilarities were" else "kernel was"
      # nolint end
      cli::cli_abort(
        c("{.arg data} is required for a {type} k-means",
          "i" = "Give the training observations, for instance the data
            frame from which the {source} computed."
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
  data$.distance <- training_distances(kmeans_map(x))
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
    prototypes <- as.data.frame(
      undo_scaling(original_prototypes(x), x$scaling)
    )
    if (is.null(colnames(x$prototypes)) && is.null(x$reduction)) {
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
  data.frame(
    clusters = nrow(x$prototypes),
    observations = length(x$cluster),
    quantisation_error = quantisation_error(x),
    iterations = sum(!is.na(x$trace$iteration)),
    stable = is_stable(x)
  )
}

#' Weighted median
#'
#' @param x a numeric vector.
#' @param weights the weights of its values.
#' @returns The smallest value at which the cumulative weight of the sorted
#'   values reaches half the total weight, as the scale of the robust
#'   weights (`src/som.cpp`).
#' @noRd
weighted_median <- function(x, weights) {
  sorted <- order(x)
  cumulated <- cumsum(weights[sorted])
  x[sorted][which(cumulated >= sum(weights) / 2 * (1 - 1e-12))[1L]]
}

#' Warn that the sparse weights of a k-means have few random starts
#'
#' Each start may select other variables, and the best of several starts
#' keeps fewer noise variables. In the study of #231, the clusters of the
#' variables kept improved up to five starts (decision of the user,
#' 2026-12-24: warn below five starts).
#'
#' @param n_init the number of random starts.
#' @param call the environment of the call, for the warning message.
#' @returns `NULL`, invisibly.
#' @noRd
warn_few_sparse_starts <- function(n_init, call = rlang::caller_env()) {
  starts <- "The best of {n_init} starts"
  if (n_init == 1L) {
    starts <- "A single start"
  }
  cli::cli_warn(
    c("The sparse weights of a k-means need several random starts",
      "x" = paste(starts, "may keep noise variables."),
      "i" = "Use at least 5 starts ({.arg n_init}), 10 by default."
    ),
    class = "yasomi_warning_random_sparse", call = call
  )
  invisible(NULL)
}

#' Warn that a k-means did not reach a stable partition
#'
#' @param max_iter the maximal number of iterations.
#' @param call the environment of the call, for the warning message.
#' @returns `NULL`, invisibly.
#' @noRd
warn_kmeans_not_stable <- function(max_iter, call = rlang::caller_env()) {
  cli::cli_warn(
    c("The clustering did not reach a stable partition",
      "i" = "It still changed after {max_iter} iteration{?s}: increase
        {.arg max_iter} in the {.fn som_batch} algorithm of
        {.fn kmeans_model}."
    ),
    class = "yasomi_warning_not_stable", call = call
  )
  invisible(NULL)
}

#' Report the iterations of a k-means
#'
#' @param object a fitted k-means.
#' @returns `NULL`, invisibly.
#' @noRd
report_kmeans <- function(object) {
  trace <- object$trace
  starts <- object$starts
  epochs <- trace[!is.na(trace$iteration), ]
  lines <- paste0(
    "Iteration ", epochs$iteration, ": error ",
    vapply(epochs$error, format, character(1), digits = 6)
  )
  # nolint next: object_usage_linter. Used in a cli message.
  status <- if (is_stable(object)) "stable" else "not stable"
  cli::cli_inform(
    c(
      "i" = "Batch k-means, {nrow(epochs)} iteration{?s} ({status}).",
      if (nrow(starts) > 1L) {
        c("i" = "Best of {nrow(starts)} starts: start {which(starts$best)}.")
      },
      rlang::set_names(lines, rep("*", length(lines))),
      "v" = "Final quantisation error:
               {format(trace$error[nrow(trace)], digits = 6)}."
    ),
    class = "yasomi_message_training"
  )
  invisible(NULL)
}
