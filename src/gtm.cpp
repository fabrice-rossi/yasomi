#include <Rcpp.h>
#include <cmath>
#include <vector>
#include "yasomi.h"

using namespace Rcpp;

// The E step of the generative topographic mapping: the responsibilities
// of the units for the observations, from the squared distances between
// the observations and the prototypes.
//
// The operations are those of the R version, `distance_posterior_r()`, in
// the same order, so that both give the same values: the exponents, their
// largest value in each row (the first one, as `max.col(ties.method =
// "first")`), the exponentials of the differences, their sums in the order
// of the units, accumulated in long double as `rowSums()` does, and the
// divisions. A product is never added in the loop that computes it: a
// compiler could contract both into one operation, rounded once.
//
// The observations are handled by chunks of a fixed number of rows, each
// independently of the others: the chunks run in parallel, and the result
// does not depend on the number of threads.

namespace {

// rows of a chunk: its values in a column are contiguous, and the columns
// of a chunk stay in the cache from one pass to the next
const int CHUNK_ROWS = 128;

struct Posterior {
  // squared distances, or inner products of the observations and the
  // prototypes (with norms), n rows and units columns
  const double *values;
  // squared norms of the observations, or null when values are distances
  const double *row_norms;
  // squared norms of the prototypes: one per unit, or one per observation
  // and unit (observations with missing values)
  const double *column_norms;
  bool column_matrix;
  // logarithms multiplying the densities, or null
  const double *offsets;
  // dimension of the space of each observation (n_dimension is 1 or n)
  const double *dimension;
  R_xlen_t n_dimension;
  // weights multiplying the responsibilities, or null
  const double *weights;
  R_xlen_t n;
  int units;
  double beta;
  // degrees of freedom of the Student distributions
  bool student;
  double nu;
  // results
  double *out;
  double *robust;
  double *largest;
  double *sums;
  int *modes;
};

// The rows first to last - 1 (at most CHUNK_ROWS of them).
void posterior_chunk(const Posterior &p, R_xlen_t first, R_xlen_t last) {
  const int rows = static_cast<int>(last - first);
  const R_xlen_t n = p.n;
  long double total[CHUNK_ROWS];
  bool missing[CHUNK_ROWS];
  double factor[CHUNK_ROWS];
  double numerator[CHUNK_ROWS];
  const double half = (-p.beta) / 2;
  const double ratio = p.student ? p.beta / p.nu : 0;
  for (int r = 0; r < rows; r++) {
    missing[r] = false;
    total[r] = 0;
    if (p.student) {
      const double dimension =
          p.dimension[p.n_dimension == 1 ? 0 : first + r];
      numerator[r] = p.nu + dimension;
      factor[r] = (-numerator[r]) / 2;
    }
  }
  // the exponents, and the first largest one of each row
  for (int k = 0; k < p.units; k++) {
    const R_xlen_t start = static_cast<R_xlen_t>(k) * n + first;
    const double *values = p.values + start;
    double *target = p.out + start;
    for (int r = 0; r < rows; r++) {
      double distance = values[r];
      if (p.row_norms != nullptr) {
        // twice a number is exact
        const double norm =
            p.column_matrix ? p.column_norms[start + r] : p.column_norms[k];
        distance = (p.row_norms[first + r] + norm) - 2 * distance;
      }
      if (distance < 0) {
        distance = 0;
      }
      if (p.student) {
        target[r] = factor[r] * std::log1p(ratio * distance);
        // completed in the last pass
        p.robust[start + r] = p.beta * distance;
      } else {
        target[r] = half * distance;
      }
    }
    for (int r = 0; r < rows; r++) {
      if (p.offsets != nullptr) {
        target[r] = target[r] + p.offsets[start + r];
      }
      const double exponent = target[r];
      if (std::isnan(exponent)) {
        missing[r] = true;
      } else if (k == 0 || p.largest[first + r] < exponent) {
        p.largest[first + r] = exponent;
        p.modes[first + r] = k + 1;
      }
    }
  }
  for (int r = 0; r < rows; r++) {
    if (missing[r]) {
      p.largest[first + r] = NA_REAL;
      p.modes[first + r] = NA_INTEGER;
    }
  }
  // the exponentials and their sums
  for (int k = 0; k < p.units; k++) {
    double *target = p.out + static_cast<R_xlen_t>(k) * n + first;
    for (int r = 0; r < rows; r++) {
      const double value = std::exp(target[r] - p.largest[first + r]);
      target[r] = value;
      total[r] += value;
    }
  }
  for (int r = 0; r < rows; r++) {
    p.sums[first + r] = static_cast<double>(total[r]);
  }
  // the responsibilities
  for (int k = 0; k < p.units; k++) {
    const R_xlen_t start = static_cast<R_xlen_t>(k) * n + first;
    double *target = p.out + start;
    for (int r = 0; r < rows; r++) {
      const double share = target[r] / p.sums[first + r];
      target[r] = p.weights != nullptr ? share * p.weights[first + r] : share;
      if (p.student) {
        p.robust[start + r] = numerator[r] / (p.nu + p.robust[start + r]);
      }
    }
  }
}

} // namespace

//' Responsibilities of the units of a GTM (compiled version)
//'
//' The same operations in the same order as `distance_posterior_r()`, in
//' parallel over chunks of observations handled independently, so that
//' the result does not depend on the number of threads.
//'
//' @param values the squared distances between the observations and the
//'   prototypes (observations x units), or their inner products when
//'   `row_norms` is given: the squared distances are then the sums of the
//'   norms minus twice the products.
//' @param row_norms `NULL`, or the squared norms of the observations.
//' @param column_norms `NULL`, or the squared norms of the prototypes: one
//'   per unit, or one per observation and unit (observations x units).
//' @param beta the inverse of the variance of the Gaussians, or of the
//'   squared scale of the Student distributions.
//' @param dimension the dimension of the space of the data, a number or
//'   one per observation (used with Student noise only).
//' @param nu `NULL` for Gaussian noise, or the degrees of freedom of the
//'   Student distributions.
//' @param offsets `NULL`, or the logarithms of what multiplies the
//'   density of the noise (observations x units, Student noise only).
//' @param weights `NULL`, or the weights of the observations, which then
//'   multiply their responsibilities.
//' @param threads the number of threads.
//' @returns A list with components `responsibilities` (observations x
//'   units, with the names of `values`), `largest` (the largest exponent
//'   of each observation), `sums` (the sum of the exponentials of the
//'   exponents minus the largest one), `modes` (the first unit of largest
//'   exponent of each observation, from 1) and `robust` (`NULL`, or with
//'   Student noise the factors of the precision of the noise).
//' @noRd
// [[Rcpp::export]]
List cpp_gtm_posterior(NumericMatrix values, Nullable<NumericVector> row_norms,
                       Nullable<NumericVector> column_norms, double beta,
                       NumericVector dimension, Nullable<NumericVector> nu,
                       Nullable<NumericMatrix> offsets,
                       Nullable<NumericVector> weights, int threads = 1) {
  const R_xlen_t n = values.nrow();
  const int units = values.ncol();
  const R_xlen_t size = n * units;
  Posterior p;
  p.values = values.begin();
  p.n = n;
  p.units = units;
  p.beta = beta;
  p.row_norms = nullptr;
  p.column_norms = nullptr;
  p.column_matrix = false;
  check_shape(row_norms.isNull() == column_norms.isNull(),
              "the norms of the observations and of the prototypes go "
              "together");
  if (row_norms.isNotNull()) {
    NumericVector rows(row_norms), columns(column_norms);
    check_shape(rows.size() == n, "one norm per observation is needed");
    check_shape(columns.size() == units || columns.size() == size,
                "one norm per unit, or per observation and unit, is needed");
    p.row_norms = rows.begin();
    p.column_norms = columns.begin();
    p.column_matrix = columns.size() != units;
  }
  check_shape(dimension.size() == 1 || dimension.size() == n,
              "one dimension, or one per observation, is needed");
  p.dimension = dimension.begin();
  p.n_dimension = dimension.size();
  p.student = nu.isNotNull();
  p.nu = 0;
  if (p.student) {
    NumericVector degrees(nu);
    check_shape(degrees.size() == 1, "a single number of degrees of freedom "
                                     "is needed");
    p.nu = degrees[0];
  }
  p.offsets = nullptr;
  if (offsets.isNotNull()) {
    NumericMatrix given(offsets);
    check_shape(p.student, "the offsets are for Student noise");
    check_shape(given.nrow() == n && given.ncol() == units,
                "the offsets do not match the distances");
    p.offsets = given.begin();
  }
  p.weights = nullptr;
  if (weights.isNotNull()) {
    NumericVector given(weights);
    check_shape(given.size() == n, "one weight per observation is needed");
    p.weights = given.begin();
  }
  NumericMatrix out(no_init(values.nrow(), units));
  NumericVector largest(n), sums(n);
  IntegerVector modes(n);
  RObject robust = R_NilValue;
  p.out = out.begin();
  p.largest = largest.begin();
  p.sums = sums.begin();
  p.modes = modes.begin();
  p.robust = nullptr;
  if (p.student) {
    robust = NumericMatrix(no_init(values.nrow(), units));
    p.robust = REAL(robust);
  }
  const R_xlen_t chunks = (n + CHUNK_ROWS - 1) / CHUNK_ROWS;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
  for (R_xlen_t chunk = 0; chunk < chunks; chunk++) {
    const R_xlen_t first = chunk * CHUNK_ROWS;
    const R_xlen_t last = first + CHUNK_ROWS < n ? first + CHUNK_ROWS : n;
    posterior_chunk(p, first, last);
  }
  SEXP names = values.attr("dimnames");
  if (!Rf_isNull(names)) {
    out.attr("dimnames") = names;
    if (p.student) {
      robust.attr("dimnames") = names;
    }
    SEXP row_names = VECTOR_ELT(names, 0);
    if (!Rf_isNull(row_names)) {
      sums.attr("names") = row_names;
    }
  }
  return List::create(_["responsibilities"] = out, _["largest"] = largest,
                      _["sums"] = sums, _["modes"] = modes,
                      _["robust"] = robust);
}
