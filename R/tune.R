#' Tune the parameters of a self-organising map
#'
#' `som_tune()` selects the parameters of a self-organising map, or of a
#' generative topographic mapping, that minimise an error criterion, with a
#' grid search: it fits a map for each combination of the candidate values
#' of the arguments of [som_model()] (or [gtm_model()]) given in `...`, and
#' keeps the best one.
#'
#' Each argument in `...` gives the candidate values of an argument of
#' [som_model()] (or [gtm_model()]): a vector (e.g. `max_radius = c(2, 3, 4)` or
#' `neighbourhood = c("gaussian", "linear")`) or a list (e.g. `init =
#' list(som_init_pca(), som_init_random())` or `algorithm =
#' list(som_batch("continuous"), som_batch("stepwise"))`). Each combination
#' of these values is applied to `model` with [update()][update.som_model()],
#' so that the defaults of the other arguments follow (for instance, the
#' number of radii follows the initial radius unless `steps` is set in
#' `model`). Without `...`, `model` is fitted alone, which is useful with a
#' random initialisation and `n_init > 1`.
#'
#' The configurations whose fit is random are fitted `n_init` times: those
#' with a random initialisation ([som_init_random()]) or trained by the
#' online algorithm ([som_online()]). The other ones are fitted once, as
#' their fit is deterministic.
#'
#' The criterion is a function that takes a fitted map and returns a number:
#' `som_tune()` selects the map with the lowest value. It must not need new
#' data, e.g. [quantisation_error()] (the default for a self-organising
#' map), [kaski_lagus_error()], [topographic_error()] or a combination of
#' them. The prior structure can be tuned (with `grid = list(...)`), but
#' most quantisation-related criteria decrease with the size of the grid.
#'
#' @section Generative topographic mappings:
#' With a specification created by [gtm_model()], `som_tune()` tunes its
#' arguments, e.g. `basis`, `width` and `regularisation`. The default
#' criterion is then the negative log-likelihood per observation (see
#' [logLik()][logLik.gtm_fit()]), minus the log-likelihood divided by the
#' total weight of the observations. On the training observations, it
#' always favours the most flexible mapping: compare the mappings by the
#' log-likelihood of observations left out of their fit, with `folds`
#' (see the section "Cross-validation").
#'
#' @section k-means:
#' With a specification created by [kmeans_model()], `som_tune()` tunes its
#' arguments, chiefly the number of clusters `k`. The quantisation error
#' always decreases when clusters are added, also on observations left
#' out, so that it cannot choose their number. The default criterion is
#' then minus the average silhouette width: the silhouette of an
#' observation (Rousseeuw, 1987) compares its mean distance \eqn{a} to the
#' other observations of its cluster with its smallest mean distance
#' \eqn{b} to those of another cluster, as \eqn{(b - a) / \max(a, b)}, from
#' -1 to 1. Its computing time grows as the square of the number of
#' observations. The measures known for a k-means are
#' `"quantisation_error"`, `"silhouette"`, `"explained_variance"` (the
#' proportion of variance explained by the clusters), `"pseudo_f"` (the
#' statistic of Caliński and Harabasz, 1974, see
#' [summary()][summary.kmeans_fit()]) and `"size"` (the number of
#' clusters): the last one is minimised, the three before are maximised.
#' Each configuration is fitted by [fit()][fit.kmeans_model()], which
#' already keeps the best of its `n_init` starts. [som_reliability()]
#' measures the stability of the clusters of a configuration by bootstrap.
#'
#' @section Cross-validation:
#' With `folds`, the criterion of each configuration is cross-validated.
#' The observations are split into folds, given or drawn at random (call
#' [set.seed()] first for a reproducible split). Each fold is left out in
#' turn: the map is fitted to the other observations, the left-out ones
#' having zero weights, which is exactly equivalent to removing them. The
#' criterion is computed on the left-out observations, as
#' `criterion(map, weights = )` with their weights, zero for the others:
#' the criterion must accept `weights`, as [quantisation_error()],
#' [topographic_error()] and [kaski_lagus_error()] do, which then measure
#' the left-out observations only. The criterion of the configuration is
#' the mean of those of the folds, weighted by the total weights of their
#' observations. Each configuration is then fitted to all the
#' observations: these maps give `best`, the measures and the Pareto
#' front.
#'
#' The held-out criterion measures how well a map generalises, chiefly the
#' log-likelihood of a GTM. Held-out quantisation errors of a
#' self-organising map still decrease with the size of the map (see
#' [som_reliability()]).
#'
#' @section Pareto front:
#' A single criterion hides the trade-off between the quantisation of the
#' data and the organisation of the map: the final radius, for instance,
#' trades one for the other. `measures` gives other measures of the maps,
#' recorded for every fit. A fit *dominates* another one when it is at
#' least as good for the criterion and every measure, and better for one of
#' them; the fits that no other fit dominates form the *Pareto front* of the
#' tuning, the best compromises, among which the choice is left to the
#' user. Removing the front and repeating gives the following fronts, whose
#' rank is recorded for every fit (a fit with a missing value has none).
#' `som_tune()` keeps the maps of the first front.
#'
#' The measures are given by name, among:
#'
#' - `"quantisation_error"`, `"topographic_error"` and
#'   `"kaski_lagus_error"`, the errors of [quantisation_error()],
#'   [topographic_error()] and [kaski_lagus_error()], to minimise;
#' - `"organisation"`, the organisation of the prototypes, the area under
#'   the \eqn{R_{NX}(K)}{R_NX(K)} curve of their co-ranking
#'   ([co_ranking()] with `level = "prototypes"`, see
#'   [glance.som_co_ranking()]), from 0 for prototypes placed at random to
#'   1, to maximise; it does not depend on the quantisation of the data;
#' - `"size"`, the number of units of the map, to minimise, which puts the
#'   size of the map among the objectives when the prior structure is
#'   tuned: the quantisation error always decreases with the size;
#' - `"log_likelihood"`, for a GTM only, the log-likelihood per
#'   observation of the training observations, to maximise;
#'
#' or as functions that take a fitted map and return a number to
#' minimise, named by the names of a list (e.g. `measures =
#' list("organisation", spread = function(map) ...)`). The criterion counts
#' as an objective of the front too. `autoplot()`
#' ([autoplot.som_tune()]) draws the front in the plane of two
#' objectives.
#'
#' @param model the specification of the map, created by [som_model()] or
#'   [gtm_model()], or of a k-means, created by [kmeans_model()].
#' @param data the data to which the maps are fitted, as for [fit()]: e.g. a
#'   matrix or data frame of observations (which should be scaled), a `"dist"`
#'   object or a kernel matrix.
#' @param ... the candidate values of arguments of [som_model()] (or of
#'   [gtm_model()] or [kmeans_model()]), by name (see Details).
#' @param n_init the number of fits of the configurations whose fit is
#'   random: with a random initialisation or the online algorithm.
#' @param criterion the error criterion, a function (see Details), or
#'   `NULL` (default) for [quantisation_error()] for a self-organising map,
#'   the negative log-likelihood per observation for a GTM (see the
#'   section "Generative topographic mappings") and minus the average
#'   silhouette width for a k-means (see the section "k-means").
#' @param measures other measures of the maps, recorded for every fit, which
#'   define the Pareto front of the tuning with the criterion: a character
#'   vector of the names of known measures, or a list of these names and of
#'   named functions (see the section "Pareto front"). `NULL` (default)
#'   records none.
#' @param weights optional weights of the observations, as for [fit()].
#' @param folds `NULL` (default), or the folds of the cross-validation of
#'   the criterion: a number of folds, at least 2, into which the
#'   observations are split at random, or a vector giving the fold of each
#'   observation (see the section "Cross-validation").
#' @param verbose whether to show a progress bar during the tuning and to
#'   report the best configuration at its end, in a message of class
#'   `"yasomi_message_training"`.
#' @param x an object of class `"som_tune"`.
#' @returns `som_tune()` returns an object of class `"som_tune"`, a list with
#'   components
#'
#'   - `best`: the best map according to the criterion;
#'   - `results`: a data frame with one row per fitted map, one column per
#'     tuned argument (the candidate values, or descriptions of them when
#'     they are not single numbers, strings or flags: `"principal component
#'     analysis"`, `"random (<method>)"`, `"layout of the observations in
#'     the plane (<n> neighbours)"` and `"given prototypes"` for the
#'     initialisations, `"batch (<annealing>)"` (with the method of the
#'     robust updates and `"adaptive"` when they are used), `"online"`
#'     and `"median (<annealing>)"` for the algorithms, the dimensions,
#'     topology and shape of a grid, e.g. `"8 x 6 hexagonal torus"`,
#'     `"sphere (<size> units)"`, and `"default"` for `NULL`), `run` (the
#'     index of the fit for a configuration with a random initialisation, 1
#'     otherwise), `criterion` (the value of the criterion, cross-validated
#'     with `folds`) and
#'     `quantisation_error`; with `measures`, one column per measure (by its
#'     name), `front` (the rank of the Pareto front of the fit, `NA` with a
#'     missing value) and `pareto` (whether the fit is on the first front);
#'   - `best_index`: the row of `results` of the best map;
#'   - `parameters`: the names of the tuned arguments;
#'   - `criterion`: the name of the criterion (`"quantisation_error"` and
#'     `"negative_log_likelihood"` for the defaults), and
#'     `is_quantisation`, whether it is [quantisation_error()] without
#'     `folds` (the column `criterion` of `results` then repeats
#'     `quantisation_error`);
#'   - `model`: the `model` argument;
#'   - with `folds`, `folds`, the fold of each observation, from 1;
#'   - with `measures`, `objectives`, the directions (`"min"` or `"max"`) of
#'     the objectives of the front, named by their columns in `results`
#'     (`criterion` first), and `front_maps`, the maps of the first front,
#'     named by their rows in `results`.
#'
#'   `print()` returns `x` invisibly and `format()` a character vector.
#' @note This function is modelled after `tune()` of the e1071 package.
#' @references Caliński, T. and Harabasz, J. (1974) A dendrite method for
#'   cluster analysis, *Communications in Statistics*, 3(1), 1--27.
#'
#'   Rousseeuw, P. J. (1987) Silhouettes: a graphical aid to the
#'   interpretation and validation of cluster analysis, *Journal of
#'   Computational and Applied Mathematics*, 20, 53--65.
#' @seealso [autoplot()][autoplot.som_tune()] to display the results.
#' @family SOM fitting
#' @examples
#' X <- scale(iris[1:4])
#' model <- som_model(som_grid(8, 8, topology = "hexagonal"))
#'
#' # choose the initial radius with Kaski and Lagus' error measure
#' tuned <- som_tune(model, X,
#'   max_radius = seq(2, 6, length.out = 5),
#'   criterion = kaski_lagus_error
#' )
#' tuned
#' tuned$results
#' head(u_matrix(tuned$best))
#'
#' # compare neighbourhood kernels and initialisations, with weights
#' tuned <- som_tune(model, X,
#'   neighbourhood = c("gaussian", "linear"),
#'   init = list(som_init_pca(), som_init_random()),
#'   n_init = 3,
#'   weights = c(rep(3, 50), rep(1, 100))
#' )
#' tuned$results
#'
#' # the trade-off between the quantisation and the organisation along the
#' # final radius: the Pareto front
#' X <- scale(na.omit(countries[, 8:26]))
#' grid <- som_grid(8, 6, topology = "hexagonal")
#' tuned <- som_tune(som_model(grid), X,
#'   min_radius = seq(0, 2, by = 0.25), measures = "organisation"
#' )
#' tuned$results
#' names(tuned$front_maps)
#'
#' # the basis functions of a GTM, by the log-likelihood of the countries
#' # left out of the fits
#' set.seed(1)
#' tuned <- som_tune(gtm_model(som_grid(14, 10)), X,
#'   basis = list(som_grid(2, 2), som_grid(3, 3)), width = c(1, 2),
#'   folds = 3, measures = "log_likelihood"
#' )
#' tuned
#' tuned$results
#'
#' # the number of clusters of a k-means, chosen by the silhouette
#' som_tune(kmeans_model(2), X, k = 2:5, measures = "explained_variance")
#' @export
som_tune <- function(model, data, ..., n_init = 1, criterion = NULL,
                     measures = NULL, weights = NULL, folds = NULL,
                     verbose = FALSE) {
  call <- rlang::current_env()
  kind <- check_tune_model(model)
  if (is.null(criterion)) {
    criterion_name <- switch(kind,
      gtm = "negative_log_likelihood",
      kmeans = "negative_silhouette",
      som = "quantisation_error"
    )
    criterion <- switch(kind,
      gtm = negative_log_likelihood,
      kmeans = negative_silhouette,
      som = quantisation_error
    )
  } else {
    criterion_name <- rlang::as_label(substitute(criterion))
  }
  check_count(n_init)
  check_flag(verbose)
  if (!is.null(weights)) {
    check_weights(weights, data_size(data))
  }
  fold <- tune_folds(folds, data_size(data))
  if (!is.function(criterion)) {
    cli::cli_abort(
      c("{.arg criterion} must be a function",
        "x" = "{.arg criterion} is {.obj_type_friendly {criterion}}.",
        "i" = "Use for instance {.fn quantisation_error} or
          {.fn kaski_lagus_error}."
      )
    )
  }
  values <- tune_values(rlang::list2(...), kind)
  parameters <- as.character(names(values))
  measures <- tune_measures(measures, parameters, kind)
  ## the configurations: one row per combination of values
  if (length(values) == 0L) {
    configurations <- data.frame(row.names = 1L)
  } else {
    configurations <- expand.grid(lapply(values, seq_along),
      KEEP.OUT.ATTRS = FALSE
    )
  }
  models <- lapply(seq_len(nrow(configurations)), function(i) {
    changes <- lapply(parameters, function(name) {
      values[[name]][[configurations[i, name]]]
    })
    names(changes) <- parameters
    rlang::try_fetch(
      rlang::exec(stats::update, model, !!!changes),
      error = function(cnd) {
        cli::cli_abort("Configuration {.val {i}} of the tuning is invalid.",
          parent = cnd, call = call
        )
      }
    )
  })
  random <- vapply(models, random_fit, logical(1))
  if (n_init > 1 && !any(random)) {
    cli::cli_warn(
      c("The fit of every configuration is deterministic: {.arg n_init} is
        ignored",
        "i" = "Use {.fn som_init_random} for several random
          initialisations, or the online algorithm {.fn som_online}."
      ),
      class = "yasomi_warning_deterministic"
    )
  }
  runs <- ifelse(random, n_init, 1L)
  fits <- rep(seq_along(models), runs)
  run <- sequence(runs)
  n_fits <- length(fits)
  scores <- double(n_fits)
  quantisation <- double(n_fits)
  recorded <- matrix(NA_real_, n_fits, length(measures),
    dimnames = list(NULL, names(measures))
  )
  directions <- c(criterion = "min", vapply(measures, function(measure) {
    measure$direction
  }, character(1)))
  front <- integer()
  front_maps <- list()
  best <- NULL
  best_index <- NA_integer_
  if (verbose) {
    cli::cli_progress_bar("Fitting the maps", total = n_fits, .envir = call)
  }
  for (k in seq_len(n_fits)) {
    map <- tune_fit(models[[fits[k]]], data, weights, k, call)
    score <- if (is.null(fold)) {
      tune_score(criterion, map, NULL, call)
    } else {
      cross_validate(models[[fits[k]]], data, weights, fold, criterion, k,
        call = call
      )
    }
    scores[k] <- score
    quantisation[k] <- quantisation_error(map)
    for (name in names(measures)) {
      recorded[k, name] <- tune_measure_value(measures[[name]], map, name)
    }
    if (!is.na(score) && (is.null(best) || score < scores[best_index])) {
      best <- map
      best_index <- k
    }
    if (length(measures) > 0L) {
      ## the maps of the front so far: a new fit enters it unless a fit
      ## of the front dominates it, and removes those it dominates
      objectives <- minimised(cbind(scores, recorded), directions)
      if (!anyNA(objectives[k, ])) {
        beaten <- vapply(front, function(j) {
          dominates(objectives[j, ], objectives[k, ])
        }, logical(1))
        if (!any(beaten)) {
          kept <- !vapply(front, function(j) {
            dominates(objectives[k, ], objectives[j, ])
          }, logical(1))
          front <- c(front[kept], k)
          front_maps <- c(front_maps[kept], list(map))
        }
      }
    }
    if (verbose) {
      cli::cli_progress_update(.envir = call)
    }
  }
  if (verbose) {
    cli::cli_progress_done(.envir = call)
    cli::cli_inform(
      c("v" = "Best of {n_fits} fit{?s}: fit {best_index}, with
        {criterion_name} {format(scores[best_index], digits = 6)}."),
      class = "yasomi_message_training"
    )
  }
  results <- data.frame(row.names = seq_len(n_fits))
  for (name in parameters) {
    results[[name]] <- tune_column(values[[name]])[configurations[fits, name]]
  }
  results$run <- run
  results$criterion <- scores
  results$quantisation_error <- quantisation
  tuning <- list(
    best = best, results = results, best_index = best_index,
    parameters = parameters, criterion = criterion_name,
    is_quantisation = identical(criterion, quantisation_error) &&
      is.null(fold),
    model = model
  )
  if (!is.null(fold)) {
    tuning$folds <- fold
  }
  if (length(measures) > 0L) {
    for (name in names(measures)) {
      results[[name]] <- recorded[, name]
    }
    ranks <- pareto_ranks(minimised(cbind(scores, recorded), directions))
    results$front <- ranks
    results$pareto <- !is.na(ranks) & ranks == 1L
    names(front_maps) <- as.character(front)
    tuning$results <- results
    tuning$objectives <- directions
    tuning$front_maps <- front_maps[order(front)]
  }
  structure(tuning, class = "som_tune")
}

#' Check the specification of a tuning
#'
#' @param model the `model` argument of `som_tune()`.
#' @param call the environment of the call, for the error messages.
#' @returns The kind of the specification, `"som"`, `"gtm"` or `"kmeans"`,
#'   or stops.
#' @noRd
check_tune_model <- function(model, call = rlang::caller_env()) {
  if (inherits(model, "gtm_model")) {
    return("gtm")
  }
  if (inherits(model, "kmeans_model")) {
    return("kmeans")
  }
  if (!inherits(model, "som_model")) {
    cli::cli_abort(
      c("{.arg model} must be a specification created by {.fn som_model},
          {.fn gtm_model} or {.fn kmeans_model}",
        "x" = "{.arg model} is {.obj_type_friendly {model}}."
      ),
      call = call
    )
  }
  validate_som_model(model, call = call)
  "som"
}

#' Folds of the cross-validation of a tuning
#'
#' @param folds the `folds` argument of `som_tune()`: `NULL`, a number of
#'   folds, or the fold of each observation.
#' @param n the number of observations.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` without folds, otherwise an integer vector giving the
#'   fold of each observation, from 1 to the number of folds. A number of
#'   folds `k` splits the observations at random into `k` folds of sizes
#'   that differ by one at most.
#' @noRd
tune_folds <- function(folds, n, call = rlang::caller_env()) {
  if (is.null(folds)) {
    return(NULL)
  }
  if (length(folds) == 1L) {
    check_count(folds, call = call)
    if (folds < 2 || folds > n) {
      cli::cli_abort(
        c("{.arg folds} must be between 2 and the number of observations",
          "x" = "{.arg folds} is {folds}, for {n} observations."
        ),
        call = call
      )
    }
    return(sample(rep_len(seq_len(folds), n)))
  }
  problem <- if (!is.atomic(folds) || is.null(folds)) {
    "{.arg folds} is {.obj_type_friendly {folds}}."
  } else if (length(folds) != n) {
    "{.arg folds} has length {length(folds)}, for {n} observations."
  } else if (anyNA(folds)) {
    "{.arg folds} has missing values."
  }
  if (!is.null(problem)) {
    cli::cli_abort(
      c("{.arg folds} must be a number of folds or the fold of each
          observation",
        "x" = problem
      ),
      call = call
    )
  }
  fold <- match(folds, unique(folds))
  if (max(fold) < 2L) {
    cli::cli_abort(
      c("{.arg folds} must give at least two folds",
        "x" = "Every observation is in the same fold."
      ),
      call = call
    )
  }
  fold
}

#' Fit a map of a tuning
#'
#' @param model a specification.
#' @param data,weights the data and their weights.
#' @param k the index of the fit, for the error message.
#' @param call the environment of the call, for the error messages.
#' @returns The fitted map, or stops naming the fit.
#' @noRd
tune_fit <- function(model, data, weights, k, call) {
  rlang::try_fetch(
    fit(model, data, weights = weights),
    error = function(cnd) {
      cli::cli_abort("Fit {.val {k}} of the tuning failed.",
        parent = cnd, call = call
      )
    }
  )
}

#' Value of the criterion of a tuning
#'
#' @param criterion the criterion, a function.
#' @param map a fitted map.
#' @param weights `NULL`, or the weights of the held-out observations (zero
#'   for the others), given to the criterion as `weights`.
#' @param call the environment of the call, for the error messages.
#' @returns The value of the criterion, a number.
#' @noRd
tune_score <- function(criterion, map, weights, call) {
  score <- if (is.null(weights)) {
    criterion(map)
  } else {
    rlang::try_fetch(
      criterion(map, weights = weights),
      error = function(cnd) {
        cli::cli_abort(
          c("The criterion failed on held-out observations",
            "i" = "With {.arg folds}, {.arg criterion} is called with the
              weights of the held-out observations, as {.code
              criterion(map, weights = )}."
          ),
          parent = cnd, call = call
        )
      }
    )
  }
  if (!(is.numeric(score) && length(score) == 1L)) {
    cli::cli_abort(
      c("{.arg criterion} must return a single number",
        "x" = "It returned {.obj_type_friendly {score}}."
      ),
      call = call
    )
  }
  score
}

#' Cross-validated criterion of a specification
#'
#' Fits the specification once per fold, the observations of the fold
#' left out by zero weights, and computes the criterion on them, through
#' their weights.
#'
#' @param model a specification.
#' @param data,weights the data and their weights (`NULL` for equal
#'   weights).
#' @param fold the fold of each observation (see `tune_folds()`).
#' @param criterion the criterion, a function.
#' @param k the index of the fit, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns The mean of the criteria of the folds, weighted by the total
#'   weights of their observations.
#' @noRd
cross_validate <- function(model, data, weights, fold, criterion, k, call) {
  if (is.null(weights)) {
    weights <- rep(1, length(fold))
  }
  folds <- seq_len(max(fold))
  scores <- vapply(folds, function(f) {
    held_out <- fold == f
    map <- tune_fit(model, data, ifelse(held_out, 0, weights), k, call)
    tune_score(criterion, map, ifelse(held_out, weights, 0), call)
  }, double(1))
  totals <- vapply(folds, function(f) sum(weights[fold == f]), double(1))
  sum(scores * totals) / sum(totals)
}

#' Negative log-likelihood of a GTM per observation
#'
#' The default criterion of `som_tune()` for a GTM.
#'
#' @param map a fitted GTM.
#' @param weights `NULL`, or weights replacing those of the training
#'   observations (see `logLik.gtm_fit()`).
#' @returns Minus the log-likelihood divided by the total weight of the
#'   observations.
#' @noRd
negative_log_likelihood <- function(map, weights = NULL) {
  likelihood <- stats::logLik(map, weights = weights)
  -as.numeric(likelihood) / attr(likelihood, "nobs")
}

#' Measures known by `som_tune()`
#'
#' @returns A named list of the measures that `som_tune()` knows by name,
#'   each a list with the function computing it from a fitted map and its
#'   direction (`"min"` or `"max"`).
#' @noRd
tune_known_measures <- function(kind = "som") {
  if (kind == "kmeans") {
    return(list(
      quantisation_error = list(fun = quantisation_error, direction = "min"),
      silhouette = list(fun = average_silhouette, direction = "max"),
      explained_variance = list(fun = clusters_r_squared, direction = "max"),
      pseudo_f = list(fun = pseudo_f, direction = "max"),
      size = list(
        fun = function(km) as.numeric(nrow(km$prototypes)),
        direction = "min"
      )
    ))
  }
  maps <- list(
    quantisation_error = list(fun = quantisation_error, direction = "min"),
    topographic_error = list(fun = topographic_error, direction = "min"),
    kaski_lagus_error = list(fun = kaski_lagus_error, direction = "min"),
    organisation = list(
      fun = function(map) {
        glance(co_ranking(map, level = "prototypes"))$auc
      },
      direction = "max"
    ),
    size = list(
      fun = function(map) as.numeric(map$model$grid$size),
      direction = "min"
    ),
    log_likelihood = list(
      fun = function(map) -negative_log_likelihood(map),
      direction = "max"
    )
  )
  ## only a GTM has a log-likelihood
  maps[c(TRUE, TRUE, TRUE, TRUE, TRUE, kind == "gtm")]
}

#' Measures recorded by the tuning
#'
#' @param measures the `measures` argument of `som_tune()`.
#' @param parameters the names of the tuned arguments.
#' @param kind the kind of the tuned specification (see
#'   `check_tune_model()`), on which the known measures depend.
#' @param call the environment of the call, for the error messages.
#' @returns A named list of measures, each a list with `fun` and
#'   `direction`.
#' @noRd
tune_measures <- function(measures, parameters, kind,
                          call = rlang::caller_env()) {
  if (is.null(measures)) {
    return(list())
  }
  known <- tune_known_measures(kind)
  valid <- is.character(measures) || (is.list(measures) && !is.object(measures))
  if (!valid || length(measures) == 0L) {
    cli::cli_abort(
      c("{.arg measures} must be a character vector or a list",
        "x" = "{.arg measures} is {.obj_type_friendly {measures}}.",
        "i" = "For instance, {.code measures = \"organisation\"}."
      ),
      call = call
    )
  }
  measures <- as.list(measures)
  labels <- names(measures) %||% rep("", length(measures))
  result <- lapply(seq_along(measures), function(i) {
    measure <- measures[[i]]
    if (is.function(measure) && labels[i] != "") {
      list(fun = measure, direction = "min")
    } else if (is.function(measure)) {
      cli::cli_abort(
        c("The functions of {.arg measures} must be named",
          "i" = "For instance, {.code measures = list(spread = f)}."
        ),
        call = call
      )
    } else if (rlang::is_string(measure) && measure %in% names(known)) {
      known[[measure]]
    } else {
      cli::cli_abort(
        c("{.arg measures} must contain names of known measures or functions",
          "x" = "Element {i} is not one of them.",
          "i" = "The known measures are {.val {names(known)}}."
        ),
        call = call
      )
    }
  })
  ## unnamed elements are names of known measures
  names(result) <- labels
  unnamed <- labels == ""
  names(result)[unnamed] <- unlist(measures[unnamed])
  ## the known quantisation error reuses its column of the results
  reserved <- c(parameters, "run", "criterion", "front", "pareto")
  own <- !vapply(result, function(measure) {
    identical(measure, known$quantisation_error)
  }, logical(1))
  # nolint next: object_usage_linter. Used in a cli message.
  bad <- unique(c(
    intersect(names(result), reserved),
    intersect(names(result)[own], "quantisation_error"),
    names(result)[duplicated(names(result))]
  ))
  if (length(bad) > 0L) {
    cli::cli_abort(
      c("The names of the measures must be distinct and free",
        "x" = "{.val {bad}} {?is/are} already used.",
        "i" = "Tuned arguments, {.val run}, {.val criterion},
          {.val quantisation_error}, {.val front} and {.val pareto} name
          columns of the results."
      ),
      call = call
    )
  }
  result
}

#' Value of a measure for a fitted map
#'
#' @param measure a measure, a list with `fun` and `direction`.
#' @param map a fitted map.
#' @param name the name of the measure, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns The value, a number.
#' @noRd
tune_measure_value <- function(measure, map, name,
                               call = rlang::caller_env()) {
  value <- measure$fun(map)
  if (!(is.numeric(value) && length(value) == 1L)) {
    cli::cli_abort(
      c("The measure {.val {name}} must return a single number",
        "x" = "It returned {.obj_type_friendly {value}}."
      ),
      call = call
    )
  }
  value
}

#' Objectives to minimise
#'
#' @param values a matrix with one column per objective.
#' @param directions the directions of the objectives, `"min"` or `"max"`.
#' @returns The matrix, the columns to maximise negated.
#' @noRd
minimised <- function(values, directions) {
  values <- unname(values)
  values[, directions == "max"] <- -values[, directions == "max"]
  values
}

#' Whether a vector of objectives dominates another one
#'
#' @param a,b vectors of objectives to minimise.
#' @returns `TRUE` when `a` is at least as good as `b` for every objective
#'   and better for one.
#' @noRd
dominates <- function(a, b) {
  all(a <= b) && any(a < b)
}

#' Ranks of the Pareto fronts
#'
#' @param objectives a matrix of objectives to minimise, one row per point.
#' @returns The rank of the front of each point: 1 for the points that no
#'   other point dominates, 2 for those that only points of the first front
#'   dominate, and so on; `NA` for the points with a missing objective.
#' @noRd
pareto_ranks <- function(objectives) {
  ranks <- rep(NA_integer_, nrow(objectives))
  remaining <- which(stats::complete.cases(objectives))
  rank <- 0L
  while (length(remaining) > 0L) {
    rank <- rank + 1L
    beaten <- vapply(remaining, function(i) {
      any(vapply(remaining, function(j) {
        dominates(objectives[j, ], objectives[i, ])
      }, logical(1)))
    }, logical(1))
    ranks[remaining[!beaten]] <- rank
    remaining <- remaining[beaten]
  }
  ranks
}

#' Whether the fit of a specification is random
#'
#' @param model a map specification, created by [som_model()].
#' @returns `TRUE` when two fits of `model` to the same data can differ: with
#'   a random initialisation or the online algorithm, whose presentations are
#'   random.
#' @noRd
random_fit <- function(model) {
  inherits(model$init, "som_init_random") ||
    inherits(model$algorithm, "som_online")
}

#' Candidate values of the tuned arguments
#'
#' @param values the arguments of `som_tune()` in `...`.
#' @param kind the kind of the tuned specification (see
#'   `check_tune_model()`).
#' @param call the environment of the call, for the error messages.
#' @returns A named list with, for each argument, the list of its candidate
#'   values: a vector is split into its elements, a list kept as is, and any
#'   other object is a single value (an initialisation, an algorithm, a
#'   grid, a matrix of prototypes).
#' @noRd
tune_values <- function(values, kind = "som", call = rlang::caller_env()) {
  if (length(values) == 0L) {
    return(list())
  }
  if (is.null(names(values)) || any(names(values) == "")) {
    cli::cli_abort(
      c("The arguments to tune must be named",
        "i" = "For instance, {.code som_tune(model, data, max_radius = c(2,
          3))}."
      ),
      call = call
    )
  }
  specification <- switch(kind,
    gtm = gtm_model,
    kmeans = kmeans_model,
    som = som_model
  )
  unknown <- setdiff(names(values), names(formals(specification)))
  if (length(unknown) > 0L) {
    # nolint next: object_usage_linter. Used in a cli message.
    name <- paste0(kind, "_model")
    cli::cli_abort(
      c("The arguments to tune must be arguments of {.fn {name}}",
        "x" = "Unknown argument{?s}: {.arg {unknown}}."
      ),
      call = call
    )
  }
  duplicated_names <- unique(names(values)[duplicated(names(values))])
  if (length(duplicated_names) > 0L) {
    cli::cli_abort(
      "{.arg {duplicated_names}} must be given only once.",
      call = call
    )
  }
  values <- lapply(values, function(value) {
    if (is.list(value) && !is.object(value)) {
      value
    } else if (is.atomic(value) && !is.object(value) && is.null(dim(value))) {
      as.list(value)
    } else {
      list(value)
    }
  })
  empty <- names(values)[lengths(values) == 0L]
  if (length(empty) > 0L) {
    cli::cli_abort(
      c("Every tuned argument needs at least one candidate value",
        "x" = "No value for {.arg {empty}}."
      ),
      call = call
    )
  }
  values
}

#' Column of the tuning results for a tuned argument
#'
#' @param values the list of the candidate values of the argument.
#' @returns The values themselves when they are all single numbers, strings
#'   or flags, their descriptions otherwise.
#' @noRd
tune_column <- function(values) {
  scalar <- vapply(values, function(value) {
    is.atomic(value) && !is.object(value) && length(value) == 1L &&
      is.null(dim(value))
  }, logical(1))
  if (all(scalar)) {
    unlist(values)
  } else {
    vapply(values, tune_label, character(1))
  }
}

#' Description of a candidate value of a tuned argument
#'
#' @param value a candidate value.
#' @returns A string.
#' @noRd
tune_label <- function(value) {
  if (is.null(value)) {
    "default"
  } else if (inherits(value, "som_init")) {
    init_description(value)
  } else if (inherits(value, "som_batch")) {
    robust <- if (robust_code(value) > 0) paste0(", ", value$robust$method)
    adaptive <- if (is_adaptive(value$adaptive)) ", adaptive"
    paste0("batch (", value$annealing, robust, adaptive, ")")
  } else if (inherits(value, "gtm_robust")) {
    if (is.null(value$nu)) "Student" else paste0("Student (", value$nu, ")")
  } else if (inherits(value, "gtm_saliency")) {
    saliency_description(value)
  } else if (inherits(value, "som_online")) {
    "online"
  } else if (inherits(value, "som_median")) {
    paste0("median (", value$annealing, ")")
  } else if (inherits(value, "som_grid") && is_sphere(value)) {
    paste0("sphere (", value$size, " units)")
  } else if (inherits(value, "som_grid")) {
    label <- sprintf("%d x %d %s", value$xdim, value$ydim, value$topology)
    shape <- wrap_shape(value)
    if (shape == "cylinder") {
      shape <- paste0("cylinder (wrapped ", wrap_shape_direction(value), ")")
    }
    if (shape != "sheet") {
      label <- paste(label, shape)
    }
    if (!identical(value$distance, "euclidean")) {
      label <- paste0(label, " (", value$distance, ")")
    }
    label
  } else if (is.matrix(value) || inherits(value, "som_fit")) {
    "given prototypes"
  } else if (is.atomic(value) && length(value) == 1L) {
    as.character(value)
  } else {
    class(value)[1]
  }
}

#' Axis label of a tuned parameter
#'
#' @param name the name of an argument of `som_model()` or `gtm_model()`,
#'   or `"run"`.
#' @returns A label for the plots, the name itself when it has none.
#' @noRd
tune_axis_label <- function(name) {
  labels <- c(
    grid = "Prior structure", neighbourhood = "Neighbourhood kernel",
    normalised = "Normalised kernel", assignment = "Assignment rule",
    max_radius = "Initial radius", min_radius = "Final radius",
    steps = "Number of radii", decrease = "Radius decrease",
    algorithm = "Algorithm", init = "Initialisation",
    run = "Initialisation run", basis = "Basis functions",
    width = "Width of the basis functions",
    regularisation = "Regularisation", robust = "Robust noise",
    saliency = "Saliency of the variables"
  )
  if (name %in% names(labels)) unname(labels[name]) else name
}

#' @rdname som_tune
#' @export
format.som_tune <- function(x, ...) {
  best <- x$best_index
  results <- x$results
  # nolint next: object_usage_linter. Used in a cli message.
  n_fits <- nrow(results)
  values <- vapply(x$parameters, function(name) {
    value <- results[[name]][best]
    if (is.character(value)) {
      encodeString(value, quote = "\"")
    } else {
      format(value)
    }
  }, character(1))
  # nolint start: object_usage_linter. Used in cli messages.
  setting <- paste(x$parameters, "=", values, collapse = ", ")
  if (!is.null(x$objectives)) {
    objectives <- vapply(names(x$objectives), tune_measure_label,
      character(1),
      x = x
    )
    front <- which(results$pareto)
  }
  criterion <- tune_measure_label("criterion", x)
  gtm <- inherits(x$model, "gtm_model")
  kmeans <- inherits(x$model, "kmeans_model")
  # nolint end
  cli::cli_format_method({
    if (gtm) {
      cli::cli_h2("Tuning of a generative topographic mapping")
    } else if (kmeans) {
      cli::cli_h2("Tuning of a k-means")
    } else {
      cli::cli_h2("Tuning of a self-organising map")
    }
    cli::cli_ul()
    if (length(x$parameters) > 0L) {
      cli::cli_li("{.val {n_fits}} fit{?s}, tuning {.arg {x$parameters}}.")
    } else {
      cli::cli_li("{.val {n_fits}} fit{?s}.")
    }
    if (!is.null(x$folds)) {
      cli::cli_li("Criterion cross-validated over {.val {max(x$folds)}}
        folds, each map refitted to all the observations.")
    }
    if (x$is_quantisation) {
      cli::cli_li("Best fit: {.val {best}}, with {criterion}
        {.val {signif(results$criterion[best], 6)}}.")
    } else {
      cli::cli_li("Best fit: {.val {best}}, with {criterion}
        {.val {signif(results$criterion[best], 6)}} and quantisation error
        {.val {signif(results$quantisation_error[best], 6)}}.")
    }
    if (length(x$parameters) > 0L) {
      cli::cli_li("Best setting: {.code {setting}}.")
    }
    if (!is.null(x$objectives)) {
      cli::cli_li("Pareto front of the {objectives}: {.val {length(front)}}
        of {.val {n_fits}} fit{?s} ({cli::qty(length(front))}fit{?s} {.val
        {front}}).")
    }
    cli::cli_end()
    cli::cli_text(if (kmeans) "Best clustering:" else "Best map:")
    cli::cli_ul()
    if (gtm) {
      gtm_cli_items(x$best$model)
    } else if (kmeans) {
      cli::cli_li("{.val {nrow(x$best$prototypes)}} cluster{?s} of {.val
        {length(x$best$cluster)}} observation{?s}.")
      kmeans_cli_items(x$best$model, x$best$coding)
    } else {
      som_cli_items(x$best$model)
    }
    cli::cli_end()
  })
}

#' @rdname som_tune
#' @export
print.som_tune <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Label of a measure of the tuning
#'
#' @param name the name of a column of the results: `"criterion"`,
#'   `"quantisation_error"` or a measure.
#' @param x the tuning results.
#' @returns A label for the descriptions and the plots.
#' @noRd
tune_measure_label <- function(name, x) {
  criterion <- name == "criterion"
  if (criterion) {
    name <- x$criterion
  }
  labels <- c(
    quantisation_error = "quantisation error",
    topographic_error = "topographic error",
    kaski_lagus_error = "Kaski and Lagus' error",
    organisation = "organisation of the prototypes",
    size = "number of units",
    log_likelihood = "log-likelihood",
    negative_log_likelihood = "negative log-likelihood",
    silhouette = "average silhouette width",
    negative_silhouette = "minus the average silhouette width",
    explained_variance = "explained variance",
    pseudo_f = "pseudo-F"
  )
  label <- if (name == "size" && inherits(x$model, "kmeans_model")) {
    "number of clusters"
  } else if (name %in% names(labels)) {
    unname(labels[name])
  } else {
    gsub("_", " ", name, fixed = TRUE)
  }
  if (criterion && !is.null(x$folds)) {
    label <- paste(label, "(held out)")
  }
  label
}
