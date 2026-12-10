## Reference outputs of yasomi 0.3.0.9000 (phase 0 of the modernisation), the
## last version with the original C code. The tests of test-reference.R check
## that later versions reproduce them.
##
## Run from the package root, on the commit that introduced this script:
##   Rscript tests/testthat/fixtures/make-reference.R
## Never rerun it after the algorithms have changed: the whole point of the
## fixture is to record the original behaviour. Only the code that rebuilds
## the calls (tests/testthat/helper-reference.R) evolves with the API.

pkgload::load_all(quiet = TRUE)
source("tests/testthat/helper-reference.R")

cases <- reference_cases()
results <- lapply(seq_len(nrow(cases)), function(i) {
  case <- cases[i, ]
  fit <- reference_try(reference_fit(case))
  if (inherits(fit, "reference_error")) fit else reference_outputs(fit, case)
})
names(results) <- cases$id

init <- reference_inits()
kmeans <- reference_kmeans()

reference <- list(
  yasomi_version = as.character(utils::packageVersion("yasomi")),
  r_version = R.version.string,
  date = as.character(Sys.Date()),
  cases = cases,
  results = results,
  init = init,
  kmeans = kmeans
)
saveRDS(reference, "tests/testthat/fixtures/reference.rds", version = 3)
