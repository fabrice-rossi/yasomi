#include <Rcpp.h>
#include <algorithm>
#include <vector>
#include "yasomi.h"

using namespace Rcpp;

bool has_missing(const double *x, R_xlen_t n) {
  for (R_xlen_t i = 0; i < n; i++) {
    if (std::isnan(x[i])) {
      return true;
    }
  }
  return false;
}

namespace {

// The rows of a matrix stored in column major order (nrow rows, ncol
// columns), copied in row major order: the distances read each observation
// and each prototype contiguously.
std::vector<double> row_major(const double *x, int nrow, int ncol) {
  std::vector<double> rows(static_cast<size_t>(nrow) * ncol);
  for (int k = 0; k < ncol; k++) {
    const double *column = x + static_cast<R_xlen_t>(k) * nrow;
    for (int i = 0; i < nrow; i++) {
      rows[static_cast<size_t>(i) * ncol + k] = column[i];
    }
  }
  return rows;
}

// The squared distance between two rows of dim values, summed in the order
// of the variables as squared_distance(), or a partial sum as soon as it
// shows that the distance does not beat the candidate: a value above best,
// or equal to best when the unit comes after the candidate (the first unit
// wins the ties). The terms are non-negative and the rounding of a sum is
// monotone, so that the partial sums never decrease.
template <bool missing>
inline double bounded_distance(const double *x, const double *m, int dim,
                               double best, bool after) {
  double dist = 0;
  for (int k = 0; k < dim; k++) {
    const double value = x[k];
    if (missing && std::isnan(value)) {
      continue;
    }
    const double tmp = value - m[k];
    dist += tmp * tmp;
    if (dist > best || (after && dist == best)) {
      return dist;
    }
  }
  return dist;
}

// The loops over the observations run in parallel with OpenMP: each
// observation is handled independently, and the error is summed afterwards
// in the order of the observations, so that the results do not depend on
// the number of threads.
//
// The winner of an observation is the first unit of smallest distance
// (none when no distance is finite and below infinity), as when the units
// are scanned in order. The search starts from its previous winner, which
// is often still the winner during the training, so that the distances of
// most other units are abandoned after a few variables (partial distance
// search); the winners and their distances are exactly those of the full
// scan.
template <bool missing>
bool bmu_assign_impl(const double *proto, int nproto, const double *data,
                     int ndata, int dim, const double *weights, int *winner,
                     double *error, int threads, double *squared) {
  std::vector<double> best(ndata);
  const std::vector<double> rows = row_major(data, ndata, dim);
  const std::vector<double> units = row_major(proto, nproto, dim);
  int changed = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static) \
    reduction(| : changed)
#endif
  for (int i = 0; i < ndata; i++) {
    const double *x = rows.data() + static_cast<size_t>(i) * dim;
    double best_dist = R_PosInf;
    int best_so_far = -1;
    const int previous = winner[i];
    if (previous >= 0 && previous < nproto) {
      const double dist = bounded_distance<missing>(
          x, units.data() + static_cast<size_t>(previous) * dim, dim,
          R_PosInf, true);
      if (dist < best_dist) {
        best_dist = dist;
        best_so_far = previous;
      }
    }
    for (int j = 0; j < nproto; j++) {
      if (j == best_so_far) {
        continue;
      }
      const bool after = j > best_so_far;
      const double dist = bounded_distance<missing>(
          x, units.data() + static_cast<size_t>(j) * dim, dim, best_dist,
          after);
      if (dist < best_dist || (!after && dist == best_dist)) {
        best_dist = dist;
        best_so_far = j;
      }
    }
    best[i] = best_dist;
    if (best_so_far != winner[i]) {
      winner[i] = best_so_far;
      changed = 1;
    }
  }
  *error = weighted_error(best.data(), weights, ndata);
  if (squared != nullptr) {
    std::copy(best.begin(), best.end(), squared);
  }
  return changed != 0;
}

template <bool missing>
bool bmu_heskes_assign_impl(const double *proto, const double *neigh,
                            int nproto, const double *data, int ndata,
                            int dim, const double *weights, int *winner,
                            double *error, int threads, double *squared) {
  std::vector<double> best(ndata);
  int changed = 0;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    std::vector<double> distances(nproto);
#ifdef _OPENMP
#pragma omp for schedule(static) reduction(| : changed)
#endif
    for (int i = 0; i < ndata; i++) {
      // squared distances to all the prototypes
      for (int j = 0; j < nproto; j++) {
        distances[j] =
            squared_distance<missing>(data, i, ndata, proto, j, nproto, dim);
      }
      // Heskes' distances
      double best_dist = R_PosInf;
      int best_so_far = -1;
      for (int j = 0; j < nproto; j++) {
        double full_dist = 0;
        const int base = j * nproto;
        for (int n = 0; n < nproto; n++) {
          full_dist += distances[n] * neigh[base + n];
        }
        if (full_dist < best_dist) {
          best_dist = full_dist;
          best_so_far = j;
        }
      }
      best[i] = distances[best_so_far];
      if (best_so_far != winner[i]) {
        winner[i] = best_so_far;
        changed = 1;
      }
    }
  }
  *error = weighted_error(best.data(), weights, ndata);
  if (squared != nullptr) {
    std::copy(best.begin(), best.end(), squared);
  }
  return changed != 0;
}

template <bool missing>
void second_bmu_impl(const double *proto, int nproto, const double *x,
                     int ndata, int dim, int *best, int *second,
                     int threads) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
  for (int i = 0; i < ndata; i++) {
    double best_dist = R_PosInf, second_best_dist = R_PosInf;
    int best_so_far = -1, second_best_so_far = -1;
    for (int j = 0; j < nproto; j++) {
      const double dist =
          squared_distance<missing>(x, i, ndata, proto, j, nproto, dim);
      if (dist < second_best_dist) {
        if (dist < best_dist) {
          second_best_dist = best_dist;
          second_best_so_far = best_so_far;
          best_dist = dist;
          best_so_far = j;
        } else {
          second_best_dist = dist;
          second_best_so_far = j;
        }
      }
    }
    best[i] = best_so_far + 1;
    // no second best matching unit in a map with a single unit
    second[i] = second_best_so_far < 0 ? NA_INTEGER : second_best_so_far + 1;
  }
}

} // namespace

bool bmu_assign(const double *proto, int nproto, const double *data,
                int ndata, int dim, const double *weights, int *winner,
                double *error, int threads, bool missing, double *squared) {
  if (missing) {
    return bmu_assign_impl<true>(proto, nproto, data, ndata, dim, weights,
                                 winner, error, threads, squared);
  }
  return bmu_assign_impl<false>(proto, nproto, data, ndata, dim, weights,
                                winner, error, threads, squared);
}

bool bmu_heskes_assign(const double *proto, const double *neigh, int nproto,
                       const double *data, int ndata, int dim,
                       const double *weights, int *winner, double *error,
                       int threads, bool missing, double *squared) {
  if (missing) {
    return bmu_heskes_assign_impl<true>(proto, neigh, nproto, data, ndata,
                                        dim, weights, winner, error, threads,
                                        squared);
  }
  return bmu_heskes_assign_impl<false>(proto, neigh, nproto, data, ndata, dim,
                                       weights, winner, error, threads,
                                       squared);
}

double weighted_error(const double *squared, const double *weights,
                      int ndata) {
  double error = 0, norm = 0;
  for (int i = 0; i < ndata; i++) {
    error += weights[i] * squared[i];
    norm += weights[i];
  }
  return error / norm;
}

//' Best matching units of vector data (compiled version)
//'
//' @param prototypes a matrix of prototypes, one per row.
//' @param data a matrix of observations, with the same columns.
//' @param weights the weights of the observations.
//' @param threads the number of threads.
//' @returns As `bmu()`.
//' @noRd
// [[Rcpp::export]]
List cpp_bmu(NumericMatrix prototypes, NumericMatrix data,
             NumericVector weights, int threads = 1) {
  check_shape(prototypes.ncol() == data.ncol(),
              "the prototypes and the data have different numbers of columns");
  check_shape(weights.size() == data.nrow(),
              "one weight per observation is needed");
  IntegerVector clusters(data.nrow());
  double error;
  bmu_assign(prototypes.begin(), prototypes.nrow(), data.begin(), data.nrow(),
             data.ncol(), weights.begin(), clusters.begin(), &error, threads,
             has_missing(data.begin(), data.size()));
  return List::create(_["clusters"] = one_based(clusters.begin(), clusters.end()),
                      _["error"] = error);
}

//' Best matching units of vector data with Heskes' rule (compiled version)
//'
//' @inheritParams cpp_bmu
//' @param neigh the transposed matrix of the neighbourhood influences.
//' @returns As `bmu_heskes()`.
//' @noRd
// [[Rcpp::export]]
List cpp_bmu_heskes(NumericMatrix prototypes, NumericMatrix neigh,
                    NumericMatrix data, NumericVector weights,
                    int threads = 1) {
  check_shape(prototypes.ncol() == data.ncol(),
              "the prototypes and the data have different numbers of columns");
  check_shape(neigh.nrow() == prototypes.nrow() &&
                  neigh.ncol() == prototypes.nrow(),
              "the influences do not match the number of prototypes");
  check_shape(weights.size() == data.nrow(),
              "one weight per observation is needed");
  IntegerVector clusters(data.nrow());
  double error;
  bmu_heskes_assign(prototypes.begin(), neigh.begin(), prototypes.nrow(),
                    data.begin(), data.nrow(), data.ncol(), weights.begin(),
                    clusters.begin(), &error, threads,
                    has_missing(data.begin(), data.size()));
  return List::create(_["clusters"] = one_based(clusters.begin(), clusters.end()),
                      _["error"] = error);
}

//' Best and second best matching units of vector data (compiled version)
//'
//' @inheritParams cpp_bmu
//' @returns As `second_bmu()`.
//' @noRd
// [[Rcpp::export]]
IntegerMatrix cpp_second_bmu(NumericMatrix prototypes, NumericMatrix data,
                             int threads = 1) {
  const int ndata = data.nrow(), nproto = prototypes.nrow();
  const int dim = data.ncol();
  check_shape(prototypes.ncol() == dim,
              "the prototypes and the data have different numbers of columns");
  IntegerMatrix winners(ndata, 2);
  int *best = winners.begin(), *second = best + ndata;
  const double *x = data.begin(), *proto = prototypes.begin();
  if (has_missing(x, data.size())) {
    second_bmu_impl<true>(proto, nproto, x, ndata, dim, best, second,
                          threads);
  } else {
    second_bmu_impl<false>(proto, nproto, x, ndata, dim, best, second,
                           threads);
  }
  return winners;
}
