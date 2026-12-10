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
