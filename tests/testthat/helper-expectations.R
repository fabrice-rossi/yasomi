#' Expect an output to match its recorded reference
#'
#' A recorded error (a `reference_error` object) must still be an error;
#' any other output must be equal up to the default numerical tolerance.
#'
#' @param actual the output of the current implementation, computed with
#'   `reference_try()`.
#' @param expected the recorded output.
#' @param label a description of the output, for failure messages.
#' @noRd
expect_reference <- function(actual, expected, label) {
  if (inherits(expected, "reference_error")) {
    expect(
      inherits(actual, "reference_error"),
      sprintf(
        "%s: the reference failed (%s) but the current code succeeds",
        label, expected$message
      )
    )
  } else {
    if (inherits(actual, "reference_error")) {
      fail(sprintf("%s: the current code fails (%s)", label, actual$message))
    } else {
      expect_equal(actual, expected, label = label)
    }
  }
}

#' Expect an output to have the shape of its recorded reference
#'
#' For the tie-sensitive reference cases, whose values depend on the
#' platform: when both the reference and the current code produce the
#' output, it must have the same type, dimensions and (if `same_length`)
#' length.
#'
#' @inheritParams expect_reference
#' @param same_length whether the lengths must agree: the number of
#'   iterations, hence the length of the errors, depends on the trajectory.
#' @noRd
expect_reference_shape <- function(actual, expected, label,
                                   same_length = TRUE) {
  if (inherits(actual, "reference_error") ||
    inherits(expected, "reference_error")) {
    succeed()
  } else {
    expect_identical(typeof(actual), typeof(expected), label = label)
    expect_identical(dim(actual), dim(expected), label = label)
    if (same_length) {
      expect_identical(lengths(actual), lengths(expected), label = label)
    }
  }
}

#' Expect a reference case to match the equivalent numerical SOM
#'
#' For the reference cases whose recorded outputs the fix of #26 invalidates
#' (see `reference_empty_units()`): the fitted relational or kernel map must
#' have no missing coefficient and the same units, prototypes (in input
#' space), quantisation and topographic errors as the numerical SOM fitted
#' from the same initial prototypes. Their training errors are compared too,
#' unless the relational or kernel loop detected an oscillation, which moves
#' it to the next radius while the compiled loop of the numerical SOM runs
#' all the epochs of the radius.
#'
#' @param fit the fitted relational or kernel map.
#' @param case a row of `reference_cases()`.
#' @noRd
expect_reference_equivalent <- function(fit, case) {
  ref <- reference_numeric_equivalent(case)
  expect_false(anyNA(fit$prototypes), label = case$id)
  expect_equal(fit$unit, ref$unit, ignore_attr = TRUE, label = case$id)
  expect_equal(fit$prototypes %*% reference_data()$train, ref$prototypes,
    ignore_attr = TRUE, label = case$id
  )
  expect_equal(quantisation_error(fit), quantisation_error(ref),
    label = case$id
  )
  expect_equal(kaski_lagus_error(fit), kaski_lagus_error(ref),
    label = case$id
  )
  if (!any(fit$trace$oscillating)) {
    expect_equal(fit$trace$error, ref$trace$error, label = case$id)
  }
}

#' Expect two initial grids to be the same up to the direction of the axes
#'
#' The PCA initialisations lay the grid in the plane of the first two
#' principal axes, whose directions depend on the eigendecomposition: the
#' prototypes, unit by unit, must have the same coordinates on each axis up
#' to its sign, and nothing outside the plane of the axes.
#'
#' @param actual,expected the prototypes, one row per unit, in input space.
#' @param center the centre of the data.
#' @param axes the principal axes of the data, one per column.
#' @param label a label for the failures.
#' @noRd
expect_same_grid <- function(actual, expected, center, axes, label = NULL) {
  coords <- function(points) sweep(unname(points), 2, center) %*% axes
  a <- coords(actual)
  e <- coords(expected)
  for (k in seq_len(ncol(axes))) {
    flip <- if (sum(a[, k] * e[, k]) < 0) -1 else 1
    expect_equal(a[, k], flip * e[, k], label = label)
  }
}
