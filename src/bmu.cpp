#include <Rcpp.h>
#include <vector>
#include "yasomi.h"

using namespace Rcpp;

// Indices from 0 to indices from 1, as doubles: the .C() interface returned
// integers to which the R code added 1, and the fitted maps keep that type.
inline Rcpp::NumericVector one_based(const int *begin, const int *end) {
  Rcpp::NumericVector result(begin, end);
  return result + 1.0;
}

bool bmu_assign(const double *proto, int nproto, const double *data,
                int ndata, int dim, const double *weights, int *winner,
                double *error) {
  bool changed = false;
  double norm = 0;
  *error = 0;
  for (int i = 0; i < ndata; i++) {
    double best_dist = R_PosInf;
    int best_so_far = -1;
    for (int j = 0; j < nproto; j++) {
      double dist = 0;
      for (int k = 0; k < dim; k++) {
        const double tmp = data[i + k * ndata] - proto[j + k * nproto];
        dist += tmp * tmp;
      }
      if (dist < best_dist) {
        best_dist = dist;
        best_so_far = j;
      }
    }
    *error += weights[i] * best_dist;
    norm += weights[i];
    if (best_so_far != winner[i]) {
      winner[i] = best_so_far;
      changed = true;
    }
  }
  *error /= norm;
  return changed;
}

bool bmu_heskes_assign(const double *proto, const double *neigh, int nproto,
                       const double *data, int ndata, int dim,
                       const double *weights, int *winner, double *error,
                       double *distances) {
  bool changed = false;
  double norm = 0;
  *error = 0;
  for (int i = 0; i < ndata; i++) {
    // squared distances to all the prototypes
    for (int j = 0; j < nproto; j++) {
      double dist = 0;
      for (int k = 0; k < dim; k++) {
        const double tmp = data[i + k * ndata] - proto[j + k * nproto];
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
    *error += weights[i] * distances[best_so_far];
    norm += weights[i];
    if (best_so_far != winner[i]) {
      winner[i] = best_so_far;
      changed = true;
    }
  }
  *error /= norm;
  return changed;
}

//' Best matching units of vector data (compiled version)
//'
//' @param prototypes a matrix of prototypes, one per row.
//' @param data a matrix of observations, with the same columns.
//' @param weights the weights of the observations.
//' @returns As `bmu()`.
//' @noRd
// [[Rcpp::export]]
List cpp_bmu(NumericMatrix prototypes, NumericMatrix data,
             NumericVector weights) {
  IntegerVector clusters(data.nrow());
  double error;
  bmu_assign(prototypes.begin(), prototypes.nrow(), data.begin(), data.nrow(),
             data.ncol(), weights.begin(), clusters.begin(), &error);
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
                    NumericMatrix data, NumericVector weights) {
  IntegerVector clusters(data.nrow());
  std::vector<double> distances(prototypes.nrow());
  double error;
  bmu_heskes_assign(prototypes.begin(), neigh.begin(), prototypes.nrow(),
                    data.begin(), data.nrow(), data.ncol(), weights.begin(),
                    clusters.begin(), &error, distances.data());
  return List::create(_["clusters"] = one_based(clusters.begin(), clusters.end()),
                      _["error"] = error);
}

//' Best and second best matching units of vector data (compiled version)
//'
//' @inheritParams cpp_bmu
//' @returns As `second_bmu()`.
//' @noRd
// [[Rcpp::export]]
IntegerMatrix cpp_second_bmu(NumericMatrix prototypes, NumericMatrix data) {
  const int ndata = data.nrow(), nproto = prototypes.nrow();
  const int dim = data.ncol();
  IntegerMatrix winners(ndata, 2);
  for (int i = 0; i < ndata; i++) {
    double best_dist = R_PosInf, second_best_dist = R_PosInf;
    int best_so_far = -1, second_best_so_far = -1;
    for (int j = 0; j < nproto; j++) {
      double dist = 0;
      for (int k = 0; k < dim; k++) {
        const double tmp = data(i, k) - prototypes(j, k);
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
    winners(i, 0) = best_so_far + 1;
    // no second best matching unit in a map with a single unit
    winners(i, 1) = second_best_so_far < 0 ? NA_INTEGER : second_best_so_far + 1;
  }
  return winners;
}
