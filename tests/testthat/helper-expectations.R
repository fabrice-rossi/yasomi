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
