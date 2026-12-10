#include <Rcpp.h>

using namespace Rcpp;

//' Lengths of the shortest paths in a weighted graph
//'
//' Floyd-Warshall algorithm.
//'
//' @param x the square matrix of the lengths of the edges of the graph, `NA`
//'   when there is no edge between two nodes.
//' @returns The square matrix of the lengths of the shortest paths between
//'   the nodes, `NA` when there is no path between two nodes.
//' @noRd
// [[Rcpp::export]]
NumericMatrix cpp_shortest_paths(NumericMatrix x) {
  const int n = x.nrow();
  if (x.ncol() != n) {
    stop("'x' is not a square matrix");
  }
  NumericMatrix d(n, n);
  for (int i = 0; i < n * n; i++) {
    d[i] = ISNAN(x[i]) ? R_PosInf : x[i];
  }
  for (int k = 0; k < n; k++) {
    for (int j = 0; j < n; j++) {
      const double dkj = d(k, j);
      if (dkj == R_PosInf) {
        continue;
      }
      for (int i = 0; i < n; i++) {
        const double through_k = d(i, k) + dkj;
        if (through_k < d(i, j)) {
          d(i, j) = through_k;
        }
      }
    }
  }
  for (int i = 0; i < n * n; i++) {
    if (d[i] == R_PosInf) {
      d[i] = NA_REAL;
    }
  }
  return d;
}
