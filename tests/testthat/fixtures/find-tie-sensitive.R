## Reference cases whose outputs depend on how exact ties are broken.
##
## With compactly supported neighbourhood kernels (linear, zero-one), several
## units can collapse onto the same data points: their prototypes are then
## equal up to rounding, and the best matching unit of a data point is decided
## by the last bits of the computations. Platforms that round differently
## (compilers that fuse multiplications and additions, BLAS libraries) follow
## different trajectories from there. The same happens with some random
## initialisations.
##
## A case is tie-sensitive when a relative perturbation of the training data of
## 1e-12 or 1e-10 changes its outputs beyond a tolerance of 1e-6. This script
## lists those cases in tie-sensitive.txt; test-reference.R compares them
## exactly with the reference only on the machine that recorded it.
##
## Run from the package root, on the commit that introduced this script (same
## algorithms as make-reference.R):
##   Rscript tests/testthat/fixtures/find-tie-sensitive.R
## Never rerun it after the algorithms have changed.

pkgload::load_all(quiet = TRUE)
source("tests/testthat/helper-reference.R")

reference <- readRDS("tests/testthat/fixtures/reference.rds")
cases <- reference$cases
original_data <- reference_data

same_outputs <- function(actual, expected) {
  if (inherits(expected, "reference_error")) {
    return(inherits(actual, "reference_error"))
  }
  if (inherits(actual, "reference_error")) {
    return(FALSE)
  }
  all(mapply(
    function(a, b) isTRUE(all.equal(a, b, tolerance = 1e-6)),
    actual[names(expected)], expected
  ))
}

sensitive <- character()
for (eps in c(1e-12, -1e-12, 1e-10, -1e-10)) {
  for (seed in 1:3) {
    set.seed(1000 + seed)
    data <- original_data()
    noise <- matrix(stats::rnorm(length(data$train)), nrow(data$train))
    perturbed <- data
    perturbed$train <- data$train * (1 + eps * noise)
    ## reference_fit() and reference_newdata() call reference_data()
    reference_data <- function() perturbed
    for (i in seq_len(nrow(cases))) {
      case <- cases[i, ]
      fit <- reference_try(reference_fit(case))
      actual <- if (inherits(fit, "reference_error")) {
        fit
      } else {
        reference_outputs(fit, case)
      }
      if (!same_outputs(actual, reference$results[[case$id]])) {
        sensitive <- union(sensitive, case$id)
      }
    }
  }
}
reference_data <- original_data

writeLines(sort(sensitive), "tests/testthat/fixtures/tie-sensitive.txt")
