#include <Rcpp.h>
#include <vector>
#include "yasomi.h"

using namespace Rcpp;

// The loops over the observations run in parallel with OpenMP: each
// observation is handled independently, and the error is summed afterwards
// in the order of the observations, so that the results do not depend on
// the number of threads.
bool bmu_assign(const double *proto, int nproto, const double *data,
                int ndata, int dim, const double *weights, int *winner,
                double *error, int threads) {
  std::vector<double> best(ndata);
  int changed = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static) \
    reduction(| : changed)
#endif
  for (int i = 0; i < ndata; i++) {
    double best_dist = R_PosInf;
    int best_so_far = -1;
    for (int j = 0; j < nproto; j++) {
      double dist = 0;
      for (int k = 0; k < dim; k++) {
        const double tmp = data[i + static_cast<R_xlen_t>(k) * ndata] -
                           proto[j + k * nproto];
        dist += tmp * tmp;
      }
      if (dist < best_dist) {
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
  return changed != 0;
}

bool bmu_heskes_assign(const double *proto, const double *neigh, int nproto,
                       const double *data, int ndata, int dim,
                       const double *weights, int *winner, double *error,
                       int threads) {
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
        double dist = 0;
        for (int k = 0; k < dim; k++) {
          const double tmp = data[i + static_cast<R_xlen_t>(k) * ndata] -
                             proto[j + k * nproto];
          dist += tmp * tmp;
        }
        distances[j] = dist;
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
  return changed != 0;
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
  IntegerVector clusters(data.nrow());
  double error;
  bmu_assign(prototypes.begin(), prototypes.nrow(), data.begin(), data.nrow(),
             data.ncol(), weights.begin(), clusters.begin(), &error, threads);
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
  IntegerVector clusters(data.nrow());
  double error;
  bmu_heskes_assign(prototypes.begin(), neigh.begin(), prototypes.nrow(),
                    data.begin(), data.nrow(), data.ncol(), weights.begin(),
                    clusters.begin(), &error, threads);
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
  IntegerMatrix winners(ndata, 2);
  int *best = winners.begin(), *second = best + ndata;
  const double *x = data.begin(), *proto = prototypes.begin();
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
  for (int i = 0; i < ndata; i++) {
    double best_dist = R_PosInf, second_best_dist = R_PosInf;
    int best_so_far = -1, second_best_so_far = -1;
    for (int j = 0; j < nproto; j++) {
      double dist = 0;
      for (int k = 0; k < dim; k++) {
        const double tmp = x[i + static_cast<R_xlen_t>(k) * ndata] -
                           proto[j + k * nproto];
        dist += tmp * tmp;
      }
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
  return winners;
}
