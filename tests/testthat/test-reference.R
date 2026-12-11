# The original implementation (yasomi 0.3.0.9000, C code) recorded its
# outputs in fixtures/reference.rds: every later version must reproduce them,
# including the recorded failures (see fixtures/make-reference.R).
#
# The bugs fixed since then are applied to the expected outputs of the
# affected cases by reference_corrections() and, for the initialisations and
# the k-means, reference_init_corrections() and
# reference_kmeans_corrections() (in helper-reference.R), which list them.
# The cases whose recorded prototypes contain NaN (#26), invalid from an
# unrecorded epoch, are compared instead with the equivalent numerical SOM
# (see reference_empty_units()). The PCA initialisations changed by #13 are
# compared up to the direction of the axes (see reference_pca_changes()),
# and their fits start from the recorded initial prototypes (see
# reference_pca_init()).
#
# The outputs of the tie-sensitive cases (fixtures/tie-sensitive.txt, see
# fixtures/find-tie-sensitive.R) depend on how the platform rounds: they are
# compared exactly only off CI and CRAN, on the machine that recorded the
# reference; elsewhere, only their shape (but not the number of iterations)
# and the radii (which do not depend on the data) are checked. A failure of the exact comparison after a change
# of the code may come from a tie broken differently.

reference <- readRDS(test_path("fixtures", "reference.rds"))
tie_sensitive <- readLines(test_path("fixtures", "tie-sensitive.txt"))
empty_units <- reference_empty_units(reference)

for (i in seq_len(nrow(reference$cases))) {
  case <- reference$cases[i, ]
  expected <- reference$results[[case$id]]
  sensitive <- case$id %in% tie_sensitive
  emptied <- case$id %in% empty_units
  test_that(paste("fit() reproduces the reference:", case$id), {
    fit <- reference_try(reference_fit(case))
    if (inherits(expected, "reference_error")) {
      expect_reference(fit, expected, case$id)
    } else if (inherits(fit, "reference_error")) {
      fail(sprintf("%s: the current code fails (%s)", case$id, fit$message))
    } else if (emptied && !sensitive) {
      expect_reference_equivalent(fit, case)
    } else {
      expected <- reference_corrections(expected, fit, case)
      actual <- reference_outputs(fit, case)
      expect_named(actual, names(expected))
      for (output in names(expected)) {
        label <- paste(case$id, output, sep = ": ")
        if (sensitive && output != "radii") {
          expect_reference_shape(actual[[output]], expected[[output]], label,
            same_length = output != "errors"
          )
        } else {
          expect_reference(actual[[output]], expected[[output]], label)
        }
      }
    }
  })
  if (sensitive) {
    test_that(paste("fit() reproduces the tied reference:", case$id), {
      skip_on_cran()
      skip_on_ci()
      fit <- reference_fit(case)
      if (emptied) {
        expect_reference_equivalent(fit, case)
      } else {
        expected <- reference_corrections(expected, fit, case)
        actual <- reference_outputs(fit, case)
        for (output in names(expected)) {
          expect_reference(
            actual[[output]], expected[[output]],
            paste(case$id, output, sep = ": ")
          )
        }
      }
    })
  }
}

test_that("the initialisations reproduce the reference", {
  actual <- reference_inits()
  expected <- reference_init_corrections(reference$init)
  changed <- reference_pca_changes(reference$init)
  expect_named(actual, names(expected))
  for (key in names(expected)) {
    if (key %in% names(changed)) {
      points <- actual[[key]]
      if (!startsWith(key, "pca-numeric")) {
        points <- points %*% reference_data()$train
      }
      expect_same_grid(points, changed[[key]]$points,
        changed[[key]]$center, changed[[key]]$axes,
        label = key
      )
    } else {
      expect_reference(actual[[key]], expected[[key]], key)
    }
  }
})

test_that("the k-means reproduces the reference", {
  actual <- reference_kmeans()
  expected <- reference_kmeans_corrections(reference$kmeans)
  expect_named(actual, names(expected))
  for (key in names(expected)) {
    expect_reference(actual[[key]], expected[[key]], key)
  }
})
