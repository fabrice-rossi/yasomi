#include <Rcpp.h>
#include "yasomi.h"

using namespace Rcpp;

//' Partial sums of a dissimilarity matrix over clusters (compiled version)
//'
//' @param cluster the cluster of each observation, between 1 and `nclust`.
//' @param nclust the number of clusters.
//' @param diss a square matrix of (squared) dissimilarities.
//' @param weights the weights of the observations, or an empty vector for
//'   unweighted sums.
//' @returns As `partial_sums_r()`.
//' @noRd
// [[Rcpp::export]]
List cpp_partial_sums(IntegerVector cluster, int nclust, NumericMatrix diss,
                      NumericVector weights) {
  const int ndata = cluster.size();
  const bool weighted = weights.size() > 0;
  check_shape(diss.nrow() == ndata && diss.ncol() == ndata,
              "the dissimilarities do not match the clusters");
  check_shape(!weighted || weights.size() == ndata,
              "one weight per observation is needed");
  for (int k = 0; k < ndata; k++) {
    check_shape(cluster[k] >= 1 && cluster[k] <= nclust,
                "a cluster is out of range");
  }
  NumericMatrix sums(nclust, ndata);
  NumericMatrix bisums(nclust, nclust);
  double *ps = sums.begin(), *bips = bisums.begin();
  const double *d = diss.begin();
  // sums over the clusters of each column of diss
  for (int indiv = 0; indiv < ndata; indiv++) {
    const R_xlen_t base = static_cast<R_xlen_t>(indiv) * ndata;
    const R_xlen_t pos = static_cast<R_xlen_t>(indiv) * nclust;
    for (int k = 0; k < ndata; k++) {
      if (weighted) {
        ps[pos + cluster[k] - 1] += d[base + k] * weights[k];
      } else {
        ps[pos + cluster[k] - 1] += d[base + k];
      }
    }
  }
  // sums of these sums over the clusters
  for (int indiv = 0; indiv < ndata; indiv++) {
    const R_xlen_t base = static_cast<R_xlen_t>(indiv) * nclust;
    const int pos = (cluster[indiv] - 1) * nclust;
    for (int k = 0; k < nclust; k++) {
      if (weighted) {
        bips[pos + k] += ps[base + k] * weights[indiv];
      } else {
        bips[pos + k] += ps[base + k];
      }
    }
  }
  return List::create(_["ps"] = sums, _["bips"] = bisums);
}
