#include <Rcpp.h>
#include <cmath>
#include <vector>
#include "yasomi.h"

using namespace Rcpp;

//' Euclidean distances between two sets of points (compiled version)
//'
//' The squared differences of each pair of rows are summed in the order of
//' the columns, a missing difference (NA or NaN) counting as 0, then the
//' square root is taken: the same operations in the same order as the R
//' loop of `cross_distances_r()`, which gives the same values. The pairs
//' are computed in parallel over the rows of `y`, each pair independently,
//' so that the result does not depend on the number of threads.
//'
//' @param x,y numeric matrices with the same number of columns.
//' @param threads the number of threads.
//' @returns A matrix with one row per row of `x` and one column per row of
//'   `y`.
//' @noRd
// [[Rcpp::export]]
NumericMatrix cpp_cross_distances(NumericMatrix x, NumericMatrix y,
                                  int threads = 1) {
  const int nx = x.nrow();
  const int ny = y.nrow();
  const int dim = x.ncol();
  check_shape(y.ncol() == dim,
              "the two sets of points have different numbers of columns");
  NumericMatrix result(nx, ny);
  const std::vector<double> xs = row_major(x.begin(), nx, dim);
  const std::vector<double> ys = row_major(y.begin(), ny, dim);
  double *out = result.begin();
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
  for (int j = 0; j < ny; j++) {
    const double *b = ys.data() + static_cast<size_t>(j) * dim;
    double *column = out + static_cast<R_xlen_t>(j) * nx;
    for (int i = 0; i < nx; i++) {
      const double *a = xs.data() + static_cast<size_t>(i) * dim;
      double sum = 0;
      for (int k = 0; k < dim; k++) {
        const double difference = a[k] - b[k];
        const double term = difference * difference;
        if (!std::isnan(term)) {
          sum += term;
        }
      }
      column[i] = std::sqrt(sum);
    }
  }
  return result;
}
