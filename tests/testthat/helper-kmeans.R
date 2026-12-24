## Naive k-means++, shared by test-kmeans.R and test-nystrom.R

#' Seeds of k-means++, computed naively
#'
#' @param squared the matrix of the squared distances between the
#'   observations.
#' @param k the number of seeds.
#' @param weights the weights of the observations, or `NULL`.
#' @param candidates the number of candidates of each step.
#' @param cap the share of the largest squared distances that are capped.
#' @returns The indices of the seeds, drawn as `plus_plus_seeds()` draws
#'   them.
#' @noRd
naive_plus_plus <- function(squared, k, weights = NULL, candidates = 1,
                            cap = 0) {
  n <- nrow(squared)
  w <- if (is.null(weights)) rep(1, n) else weights
  seeds <- sample.int(n, 1, prob = w)
  closest <- squared[, seeds]
  while (length(seeds) < k) {
    # the smallest distance below which a share 1 - cap of the weight lies
    limit <- Inf
    if (cap > 0) {
      limit <- min(closest[w > 0 & vapply(closest, function(value) {
        sum(w[closest <= value]) >= (1 - cap) * sum(w) * (1 - 1e-12)
      }, logical(1))])
    }
    p <- w * pmin(closest, limit)
    if (all(p == 0)) {
      p <- w
    }
    drawn <- sample.int(n, candidates, replace = TRUE, prob = p)
    potentials <- vapply(drawn, function(j) {
      sum(w * pmin(closest, squared[, j], limit))
    }, double(1))
    best <- drawn[which.min(potentials)]
    seeds <- c(seeds, best)
    closest <- pmin(closest, squared[, best])
  }
  seeds
}
