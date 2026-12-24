#' Robust updates of the batch algorithm
#'
#' `som_robust()` specifies the robust updates of the prototypes of the
#' batch algorithm, for the `robust` argument of [som_batch()]. They limit
#' the influence of the outliers on the prototypes of a map, or of a k-means
#' ([kmeans_model()]).
#'
#' The batch algorithm minimises the weighted sum of the squared distances
#' between the observations and the prototypes, weighted by the influences
#' of the units: an outlier can pull the prototypes of its unit and of its
#' neighbours far from the other observations. The robust updates are those
#' of an M-estimator, computed by iteratively reweighted means (López-Rubio
#' et al., 2015): after each assignment, every observation \eqn{i} receives
#' a robust weight \eqn{\rho(u_i)}{rho(u[i])}, which multiplies its weight
#' in the next update, where \eqn{u_i}{u[i]} is the distance between the
#' observation and the prototype of its unit divided by the weighted median
#' of these distances over all the observations, and \eqn{c} = `tuning`:
#'
#' - `"huber"` (Huber's weights): \eqn{\rho(u) = 1} for \eqn{u \le c}{u <=
#'   c}, \eqn{c / u} otherwise (`tuning` 2 by default);
#' - `"bisquare"` (Tukey's biweight): \eqn{\rho(u) = (1 - (u/c)^2)^2} for
#'   \eqn{u < c}, 0 otherwise: the observations too far from their
#'   prototypes are ignored (`tuning` 7 by default);
#' - `"absolute"`: \eqn{\rho(u) = 1 / \max(u, 0.001)}{rho(u) = 1 /
#'   max(u, 0.001)}, so that the algorithm minimises the weighted sum of
#'   the distances (not squared) between the observations and the
#'   prototypes, whose minima are spatial medians, by the iterations of
#'   Weiszfeld (`tuning` is not used). The bound stops an observation that
#'   reaches its prototype from taking over the update: these weights are
#'   those of `"huber"` with `tuning = 0.001`, up to a factor that the
#'   updates cancel, and the prototypes are spatial medians up to a
#'   thousandth of the median distance.
#' - `"median"`: each variable of a prototype is the weighted median of
#'   this variable over the observations, weighted by the influences of
#'   their units and by their weights: the coordinate-wise median, which
#'   minimises the weighted sum of the absolute differences between the
#'   observations and the prototype, variable by variable (their L1
#'   distances). When the cumulative weight of the sorted values reaches
#'   exactly half the total weight, every value between two of them is a
#'   median, and the update takes their midpoint. The medians are computed
#'   directly, without robust weights, and `tuning` is not used.
#'
#' For a single variable with Gaussian residuals, the default `tuning`
#' values are close to the classical constants 1.345 (Huber) and 4.685
#' (bisquare) in standard deviations: the median absolute value of these
#' residuals is about 0.674 standard deviations. The fitted map holds the
#' robust weights of the observations computed from the final assignment,
#' `robust_weights`: the observations of low weight are the outliers of the
#' map.
#'
#' Whatever the update, the observations are assigned to the closest
#' prototype in the Euclidean distance. The coordinate-wise medians are
#' implemented for vector data only (with missing values, the median of a
#' variable is that of its observed values): they depend on the variables,
#' which principal coordinates (see [reduced_data()] and
#' [nystrom_data()]) rotate, and dissimilarities and kernels have none.
#' The median algorithm, [som_median()], is their counterpart for
#' dissimilarities.
#'
#' The other robust updates are implemented for vector, dissimilarity and
#' kernel data, but not for contingency tables. The prototypes of
#' dissimilarity and kernel data are combinations of the observations, whose
#' coefficients the robust weights multiply as the weights of the
#' observations: their maps are the robust maps of the vector data that the
#' dissimilarities or the kernel describe. For a kernel, the prototypes are
#' M-estimators in its feature space (Kim and Scott, 2012). The distances
#' between the observations and the prototypes come from the relational
#' formula, whose negative values on dissimilarities that are not Euclidean
#' count as zero: [as_kernel_matrix()] with `spectrum` corrects such
#' dissimilarities first.
#'
#' The robust updates cannot be combined with the adaptive weights of
#' [som_adaptive()].
#'
#' @param method the robust update: `"huber"` (default), `"bisquare"` or
#'   `"absolute"` (robust weights), or `"median"` (coordinate-wise medians).
#' @param tuning the tuning constant of the robust weights (2 for
#'   `"huber"` and 7 for `"bisquare"` by default; not used by the other
#'   methods).
#' @returns An object of class `"som_robust"`, a list with components
#'   `method` and `tuning` (`NA` for the methods without a tuning constant).
#' @references López-Rubio, E., Palomo, E. J. and Domínguez, E. (2015)
#'   Robust self-organization with M-estimators, *Neurocomputing*, 151,
#'   408--423.
#'
#'   Kim, J. and Scott, C. D. (2012) Robust kernel density estimation,
#'   *Journal of Machine Learning Research*, 13, 2529--2565.
#' @family SOM fitting
#' @examples
#' som_robust()
#' som_robust("bisquare", tuning = 5)
#' median <- som_batch(robust = som_robust("median"))
#' map <- fit(
#'   som_model(som_grid(6, 5), algorithm = median),
#'   scale(iris[1:4])
#' )
#' map
#' summary(map$robust_weights)
#' @export
som_robust <- function(method = c("huber", "bisquare", "absolute", "median"),
                       tuning = NULL) {
  method <- rlang::arg_match(method)
  if (is.null(tuning)) {
    tuning <- switch(method,
      huber = 2,
      bisquare = 7,
      NA_real_
    )
  } else {
    check_number(tuning, positive = TRUE)
  }
  structure(list(method = method, tuning = tuning), class = "som_robust")
}

#' @export
format.som_robust <- function(x, ...) {
  cli::cli_format_method({
    cli::cli_text("Robust updates: {robust_method_description(x)}.")
  })
}

#' @export
print.som_robust <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Describe robust updates
#'
#' @param robust an object of class `"som_robust"`.
#' @returns A character string.
#' @noRd
robust_method_description <- function(robust) {
  switch(robust$method,
    huber = sprintf("Huber's robust weights (tuning %s)", robust$tuning),
    bisquare = sprintf("bisquare robust weights (tuning %s)", robust$tuning),
    absolute = "absolute robust weights (spatial medians)",
    median = "coordinate-wise medians"
  )
}

#' Resolve the `robust` argument of `som_batch()`
#'
#' @param robust `FALSE`, `TRUE` or an object of class `"som_robust"`.
#' @param call the environment of the call, for the error message.
#' @returns `NULL` without robust updates, otherwise the specification of
#'   the robust updates (`som_robust()` for `TRUE`).
#' @noRd
robust_specification <- function(robust, call = rlang::caller_env()) {
  if (inherits(robust, "som_robust")) {
    return(robust)
  }
  if (!rlang::is_bool(robust)) {
    cli::cli_abort(
      c("{.arg robust} must be {.code TRUE}, {.code FALSE} or a
         specification made by {.fn som_robust}",
        "x" = "It is {.obj_type_friendly {robust}}."
      ),
      call = call
    )
  }
  if (robust) som_robust() else NULL
}
