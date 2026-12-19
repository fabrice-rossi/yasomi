# Reference outputs of the GTM by ugtm 2.3.0 (Python), an independent
# implementation, for test-gtm.R. Generated once by
#
#   Rscript make-gtm-reference.R <path of ugtm>
#
# from tests/testthat/fixtures, with Python 3, numpy, scipy, scikit-learn
# and ugtm 2.3.0 (`pip install --target <path of ugtm> --no-deps ugtm`).
# Never regenerate it: test-gtm.R checks that yasomi reproduces it.
#
# The data are the scaled measurements of iris, centred: ugtm adds their
# mean to its initial prototypes only, and fits the weights of the constant
# to the uncentred data, whereas yasomi centres the data during the fit.
# ugtm lays 6 x 6 latent points and 3 x 3 centres on [-1, 1]^2, of
# variance 0.3 times the squared distance between neighbouring centres, the
# regularisation being 0.1; its initialisation differs from that of yasomi,
# whose EM is started from the initial model of ugtm in the test.
args <- commandArgs(trailingOnly = TRUE)
directory <- tempfile("gtm-reference")
dir.create(directory)
data <- unname(scale(as.matrix(iris[1:4])))
attributes(data) <- list(dim = dim(data))
write.table(data, file.path(directory, "data.csv"),
  sep = ",", row.names = FALSE, col.names = FALSE
)
status <- system2("python3", c("make-gtm-reference.py", directory),
  env = paste0("PYTHONPATH=", args[1])
)
stopifnot(status == 0)
read <- function(name) {
  unname(as.matrix(utils::read.csv(file.path(directory, paste0(name, ".csv")),
    header = FALSE
  )))
}
reference <- list(
  data = data, k = 6, m = 3, s = 0.3, regularisation = 0.1,
  latent = read("latent"), centres = read("centres"),
  width = read("width")[1, 1], phi = read("phi"),
  initial = list(w = read("w0"), y = read("y0"), beta_inv = read("beta_inv0")[1, 1])
)
reference$fits <- lapply(c(1, 2, 10), function(niter) {
  list(
    iterations = niter, w = read(paste0("w", niter)),
    y = read(paste0("y", niter)),
    beta_inv = read(paste0("beta_inv", niter))[1, 1],
    r = read(paste0("r", niter)), means = read(paste0("means", niter))
  )
})
saveRDS(reference, "gtm-reference.rds")
