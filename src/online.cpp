#include <Rcpp.h>
#include <vector>
#include "yasomi.h"

using namespace Rcpp;

//' Online SOM training with a single radius (compiled version)
//'
//' Presents the observations `observations` (indices starting at 0) one
//' after the other: each one is assigned to its best matching unit `c`, by
//' the single or Heskes' rule, then every prototype `v` moves towards it by
//' `rates[t] * h(c, v)`, `h` being the (unnormalised) neighbourhood kernel
//' for `radius`; influences below `cut` are ignored.
//'
//' @param prototypes the matrix of the prototypes, one per row (not
//'   modified: the result is a copy).
//' @param data the matrix of the observations, with the same columns.
//' @param observations the indices of the observations presented, starting
//'   at 0.
//' @param rates the learning rate of each presentation.
//' @param assignment the assignment rule, 0 (single) or 1 (Heskes).
//' @param grid_dist the matrix of the distances between the units.
//' @param radius the radius of the neighbourhood.
//' @param kernel the neighbourhood kernel (`kernel.int`).
//' @param normalised whether the influences used by Heskes' rule are
//'   normalised.
//' @param cut the smallest influence taken into account in the updates.
//' @returns The matrix of the updated prototypes. The missing values of the
//'   observations are skipped, in the assignments and in the updates
//'   (Cottrell and Letremy, 2005).
//' @noRd
// [[Rcpp::export]]
NumericMatrix cpp_online_som(NumericMatrix prototypes, NumericMatrix data,
                             IntegerVector observations, NumericVector rates,
                             int assignment, NumericMatrix grid_dist,
                             double radius, int kernel, bool normalised,
                             double cut) {
  NumericMatrix result = clone(prototypes);
  const int nproto = result.nrow(), ndata = data.nrow(), dim = data.ncol();
  const int npresent = observations.size();
  if (rates.size() != npresent) {
    stop("one learning rate per presentation is needed");
  }
  check_shape(result.ncol() == dim,
              "the prototypes and the data have different numbers of columns");
  check_shape(grid_dist.nrow() == nproto && grid_dist.ncol() == nproto,
              "the grid distances do not match the number of prototypes");
  std::vector<double> nv(nproto * nproto);
  neighborhood(grid_dist.begin(), nv.data(), nproto, radius, kernel, false);
  std::vector<double> heskes;
  if (assignment == 1) {
    heskes.resize(nproto * nproto);
    neighborhood(grid_dist.begin(), heskes.data(), nproto, radius, kernel,
                 normalised);
  }
  std::vector<double> distances(nproto);
  double *proto = result.begin();
  const double *x = data.begin();
  const bool missing = has_missing(x, data.size());
  for (int t = 0; t < npresent; t++) {
    const int i = observations[t];
    if (i < 0 || i >= ndata) {
      stop("observation index out of range");
    }
    for (int j = 0; j < nproto; j++) {
      distances[j] =
          missing ? squared_distance<true>(x, i, ndata, proto, j, nproto, dim)
                  : squared_distance<false>(x, i, ndata, proto, j, nproto, dim);
    }
    int winner = 0;
    double best = R_PosInf;
    for (int j = 0; j < nproto; j++) {
      double value = distances[j];
      if (assignment == 1) {
        value = 0;
        const int base = j * nproto;
        for (int n = 0; n < nproto; n++) {
          value += distances[n] * heskes[base + n];
        }
      }
      if (value < best) {
        best = value;
        winner = j;
      }
    }
    const int base = winner * nproto;
    for (int v = 0; v < nproto; v++) {
      const double influence = nv[base + v];
      if (influence < cut) {
        continue;
      }
      const double step = rates[t] * influence;
      for (int k = 0; k < dim; k++) {
        const double observed = x[i + static_cast<R_xlen_t>(k) * ndata];
        if (missing && std::isnan(observed)) {
          continue;
        }
        double &value = proto[v + k * nproto];
        value += step * (observed - value);
      }
    }
  }
  return result;
}

//' Online relational and kernel SOM training with a single radius
//' (compiled version)
//'
//' The prototypes are linear combinations of the observations, given by
//' their coefficients (one column per prototype). The squared distance
//' between the observation `i` and the prototype `u` is `diag[i] + s1 *
//' m_alpha(i, u) + s2 * q[u]`, where `m_alpha` is the product of `m` and
//' the coefficients and `q` the quadratic forms of the coefficients in `m`:
//' with the squared dissimilarities `m`, `diag = 0`, `s1 = 1` and `s2 =
//' -1/2` (the relational formula); with a kernel matrix `m`, `diag` is its
//' diagonal, `s1 = -2` and `s2 = 1`. Moving the prototype `v` towards the
//' observation `i` by `lambda` multiplies its coefficients by `1 - lambda`
//' and adds `lambda` to its coefficient of `i`: `m_alpha` and `q` are
//' updated incrementally, in O(n) operations per prototype (Mariette et al.,
//' 2017).
//'
//' @param coefficients the coefficients of the prototypes, one column per
//'   prototype (n x units).
//' @param m_alpha the matrix `m %*% coefficients`.
//' @param q the quadratic forms `t(coefficients[, u]) %*% m %*%
//'   coefficients[, u]`.
//' @param m the squared dissimilarities or the kernel matrix.
//' @param diag,s1,s2 the terms of the distances (see above).
//' @param observations,rates,grid_dist,radius,kernel,cut as in
//'   `cpp_online_som()`.
//' @returns A list with the updated `coefficients`, `m_alpha` and `q`.
//' @noRd
// [[Rcpp::export]]
List cpp_online_relational(NumericMatrix coefficients, NumericMatrix m_alpha,
                           NumericVector q, NumericMatrix m,
                           NumericVector diag, double s1, double s2,
                           IntegerVector observations, NumericVector rates,
                           NumericMatrix grid_dist, double radius, int kernel,
                           double cut) {
  NumericMatrix alpha = clone(coefficients);
  NumericMatrix malpha = clone(m_alpha);
  NumericVector quad = clone(q);
  const int ndata = alpha.nrow(), nproto = alpha.ncol();
  const int npresent = observations.size();
  if (rates.size() != npresent) {
    stop("one learning rate per presentation is needed");
  }
  check_shape(malpha.nrow() == ndata && malpha.ncol() == nproto &&
                  quad.size() == nproto,
              "the products of the coefficients do not match them");
  check_shape(m.nrow() == ndata && m.ncol() == ndata && diag.size() == ndata,
              "the data matrix does not match the coefficients");
  check_shape(grid_dist.nrow() == nproto && grid_dist.ncol() == nproto,
              "the grid distances do not match the number of prototypes");
  std::vector<double> nv(nproto * nproto);
  neighborhood(grid_dist.begin(), nv.data(), nproto, radius, kernel, false);
  double *a = alpha.begin();
  double *ma = malpha.begin();
  const double *mm = m.begin();
  for (int t = 0; t < npresent; t++) {
    const int i = observations[t];
    if (i < 0 || i >= ndata) {
      stop("observation index out of range");
    }
    int winner = 0;
    double best = R_PosInf;
    for (int u = 0; u < nproto; u++) {
      const double value = diag[i] + s1 * ma[i + u * ndata] + s2 * quad[u];
      if (value < best) {
        best = value;
        winner = u;
      }
    }
    const int base = winner * nproto;
    const double *column = mm + i * static_cast<R_xlen_t>(ndata);
    for (int v = 0; v < nproto; v++) {
      const double influence = nv[base + v];
      if (influence < cut) {
        continue;
      }
      const double lambda = rates[t] * influence;
      const double keep = 1 - lambda;
      double *av = a + v * static_cast<R_xlen_t>(ndata);
      double *mav = ma + v * static_cast<R_xlen_t>(ndata);
      quad[v] = keep * keep * quad[v] + 2 * lambda * keep * mav[i] +
                lambda * lambda * column[i];
      for (int j = 0; j < ndata; j++) {
        av[j] *= keep;
        mav[j] = keep * mav[j] + lambda * column[j];
      }
      av[i] += lambda;
    }
  }
  return List::create(Named("coefficients") = alpha,
                      Named("m_alpha") = malpha, Named("q") = quad);
}
