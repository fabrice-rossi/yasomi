## Dominance between the points of a Pareto front, written from its
## definition, for the tests of som_tune() and of its displays (#110)

#' Points dominated by others, from the definition of dominance
#'
#' @param objectives a matrix of objectives to minimise.
#' @returns For each pair (i, j), whether point i dominates point j.
#' @noRd
dominance_ref <- function(objectives) {
  n <- nrow(objectives)
  outer(seq_len(n), seq_len(n), Vectorize(function(i, j) {
    all(objectives[i, ] <= objectives[j, ]) &&
      any(objectives[i, ] < objectives[j, ])
  }))
}
