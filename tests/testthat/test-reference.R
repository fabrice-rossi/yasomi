# The original implementation (yasomi 0.3.0.9000, C code) recorded its
# outputs in fixtures/reference.rds: every later version must reproduce them,
# including the recorded failures (see fixtures/make-reference.R).

reference <- readRDS(test_path("fixtures", "reference.rds"))

for (i in seq_len(nrow(reference$cases))) {
  case <- reference$cases[i, ]
  test_that(paste("batchsom() reproduces the reference:", case$id), {
    expected <- reference$results[[case$id]]
    fit <- reference_try(reference_fit(case))
    if (inherits(expected, "reference_error")) {
      expect_reference(fit, expected, case$id)
    } else if (inherits(fit, "reference_error")) {
      fail(sprintf("%s: the current code fails (%s)", case$id, fit$message))
    } else {
      actual <- reference_outputs(fit, case)
      expect_named(actual, names(expected))
      for (output in names(expected)) {
        expect_reference(
          actual[[output]], expected[[output]],
          paste(case$id, output, sep = ": ")
        )
      }
    }
  })
}

test_that("the initialisations reproduce the reference", {
  actual <- reference_inits()
  expect_named(actual, names(reference$init))
  for (key in names(reference$init)) {
    expect_reference(actual[[key]], reference$init[[key]], key)
  }
})

test_that("batchkmeans() reproduces the reference", {
  actual <- reference_kmeans()
  expect_named(actual, names(reference$kmeans))
  for (key in names(reference$kmeans)) {
    expect_reference(actual[[key]], reference$kmeans[[key]], key)
  }
})
