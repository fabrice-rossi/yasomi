#' Impute missing values with a self-organising map
#'
#' `som_impute()` fills the missing values of vector data with the
#' corresponding values of the prototype of their best matching unit
#' (Cottrell and Letrémy, 2005).
#'
#' A map can be fitted to vector data with missing values: the distances
#' between an observation and the prototypes are computed on its observed
#' variables only, and each variable of a prototype is updated from the
#' observed values of this variable (see [fit()]). The prototype of the
#' best matching unit of an observation then gives a value to each of its
#' missing variables. The imputed values are those of a weighted mean of
#' similar observations, the influence of the neighbouring units decreasing
#' with the final radius of the training.
#'
#' @param object a map fitted to vector data, an object of class
#'   `"som_numeric"` (see [fit()]), or a k-means clustering of vector data
#'   (see [fit()][fit.kmeans_model()]).
#' @param new_data a matrix or a data frame of observations with the
#'   variables of the map, or `NULL` (default) for the training data, which
#'   must have been kept in the map.
#' @returns The data with their missing values replaced, in their original
#'   units (when the specification scales the data, see the `scaling`
#'   argument of [som_model()], the imputed values are the prototypes in
#'   the original units): a data frame when `new_data` is a data frame, a
#'   numeric matrix otherwise. For a map fitted with factors or a formula
#'   (see [fit()][fit.som_model()]), a data frame of its variables (those
#'   of the formula, such as `log(x)`), each missing factor taking the
#'   level of largest proportion in the prototype (the indicators of the
#'   prototypes are the proportions of the levels in the neighbourhood of
#'   the unit). The best matching units of the training
#'   data are those of the map (its `unit` component), those of new data
#'   are computed as by [predict()].
#' @references Cottrell, M. and Letrémy, P. (2005) Missing values:
#'   processing with the Kohonen algorithm, in: *Proceedings of Applied
#'   Stochastic Models and Data Analysis (ASMDA 2005)*, pp. 489--496.
#' @seealso [fit()] for the training with missing values.
#' @family fitted map tools
#' @examples
#' X <- scale(iris[1:4])
#' # remove one value in ten
#' set.seed(1)
#' missing <- matrix(runif(length(X)) < 0.1, nrow(X))
#' incomplete <- X
#' incomplete[missing] <- NA
#' map <- fit(som_model(som_grid(6, 5)), incomplete)
#' imputed <- som_impute(map)
#' # mean absolute error of the imputation
#' mean(abs(imputed[missing] - X[missing]))
#' # against the means of the variables
#' means <- matrix(colMeans(incomplete, na.rm = TRUE), nrow(X), 4,
#'   byrow = TRUE
#' )
#' mean(abs(means[missing] - X[missing]))
#' @export
som_impute <- function(object, new_data = NULL) {
  object <- as_fitted_map(object)
  if (!inherits(object, "som_numeric")) {
    abort_not_numerical(object)
  }
  if (is.null(new_data)) {
    if (is.null(object$data)) {
      abort_missing_data("{.fn som_impute} without {.arg new_data}")
    }
    data <- undo_scaling(completed_data(object), object$scaling)
    if (!is.null(object$coding)) {
      data <- decode_frame(object$coding, data)
    }
    return(data)
  }
  data <- prepare_new_vectors(object, new_data, scale = FALSE)
  unit <- bmu(object$prototypes, apply_scaling(data, object$scaling))$clusters
  prototypes <- undo_scaling(object$prototypes, object$scaling)
  missing <- which(is.na(data), arr.ind = TRUE)
  data[missing] <- prototypes[cbind(unit[missing[, 1]], missing[, 2])]
  if (!is.null(object$coding)) {
    imputed <- decode_frame(object$coding, data)
    if (!is.null(rownames(new_data))) {
      rownames(imputed) <- rownames(new_data)
    }
    return(imputed)
  }
  if (is.data.frame(new_data)) {
    data <- as.data.frame(data)
  }
  data
}

#' Training data completed by a map
#'
#' The training data of a map fitted to vector data, whose missing values
#' are replaced by the corresponding values of the prototypes of their
#' units, in the space of the map (scaled when the specification scales the
#' data). The measures and displays that need the observations themselves
#' use them.
#'
#' @param map a map fitted to vector data, with its training data.
#' @returns A numeric matrix.
#' @noRd
completed_data <- function(map) {
  data <- as.matrix(map$data)
  missing <- which(is.na(data), arr.ind = TRUE)
  data[missing] <- map$prototypes[cbind(map$unit[missing[, 1]], missing[, 2])]
  data
}
