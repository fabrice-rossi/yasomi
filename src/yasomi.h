#ifndef YASOMI_H
#define YASOMI_H

#include <Rcpp.h>
#include <cmath>
#include <vector>

// Shared declarations of the compiled code of yasomi. Matrices are stored
// in column major order, as in R.

// Indices from 0 to indices from 1, as doubles: the .C() interface returned
// integers to which the R code added 1, and the fitted maps keep that type.
inline Rcpp::NumericVector one_based(const int *begin, const int *end) {
  Rcpp::NumericVector result(begin, end);
  return result + 1.0;
}

// Neighbourhood kernels, coded as in batchsom_control() (kernel.int).
enum kernel_type { gaussian = 0, linear = 1, zeroone = 2 };

// log(0.01): the Gaussian kernel equals 0.01 at distance radius + 1.
const double GAUSSIAN_COEFF = -4.605170185988090914009;

// Influences between the nb_unit units of a prior structure whose distance
// matrix is distances, stored in nv. When normalised, each block of nb_unit
// consecutive values (a column) is divided by its sum.
void neighborhood(const double *distances, double *nv, int nb_unit,
                  double radius, int kernel, bool normalised);

// The same influences, for the radii of a training: the kernel is computed
// once for each distinct distance between the units (a lattice has few of
// them: 1105 among the 16 million pairs of units of a hexagonal torus of
// 80 x 50 units), and the influences are looked up from them. The same
// expression on the same distance, the influences are those of
// neighborhood(). Without few distinct distances, it calls neighborhood().
class Neighbourhood {
public:
  Neighbourhood(const double *distances, int nb_unit);
  void compute(double *nv, double radius, int kernel, bool normalised);

private:
  const double *distances;
  int nb_unit;
  std::vector<int> index;     // of the distinct distance of each pair
  std::vector<double> values; // the distinct distances
  std::vector<double> table;  // their influences
};

// Squared distance between the observation i (a row of data, which has
// ndata rows) and the prototype j (a row of proto, which has nproto rows),
// over dim variables. With missing, the missing values (NA or NaN) of the
// observation are skipped: the distance is computed on its observed
// variables (Cottrell and Letremy, 2005). Without missing values, both
// versions give the same result.
template <bool missing>
inline double squared_distance(const double *data, R_xlen_t i, int ndata,
                               const double *proto, int j, int nproto,
                               int dim) {
  double dist = 0;
  for (int k = 0; k < dim; k++) {
    const double value = data[i + static_cast<R_xlen_t>(k) * ndata];
    if (missing && std::isnan(value)) {
      continue;
    }
    const double tmp = value - proto[j + k * nproto];
    dist += tmp * tmp;
  }
  return dist;
}

// The rows of a matrix stored in column major order (nrow rows, ncol
// columns), copied in row major order: the distances read each observation
// and each prototype contiguously.
std::vector<double> row_major(const double *x, int nrow, int ncol);

// Whether the n values of x contain a missing value (NA or NaN).
bool has_missing(const double *x, R_xlen_t n);

// Best matching units of the ndata observations (rows of data) among the
// nproto prototypes (rows of proto), with indices starting at 0, stored in
// winner, computed with threads threads (OpenMP). Returns true when an
// element of winner has changed; error receives the weighted mean of the
// squared distances to the winners. With missing, the missing values of
// the observations are skipped (see squared_distance()). When squared is
// not null, it receives the squared distance of each observation to its
// winner.
bool bmu_assign(const double *proto, int nproto, const double *data,
                int ndata, int dim, const double *weights, int *winner,
                double *error, int threads, bool missing,
                double *squared = nullptr);

// Same as bmu_assign() with Heskes' rule: the winner of an observation
// minimises sum_n neigh[j * nproto + n] * squared distance to prototype n.
bool bmu_heskes_assign(const double *proto, const double *neigh, int nproto,
                       const double *data, int ndata, int dim,
                       const double *weights, int *winner, double *error,
                       int threads, bool missing, double *squared = nullptr);

// Weighted mean of the ndata values of squared, summed in their order.
double weighted_error(const double *squared, const double *weights,
                      int ndata);

// Stops with an error when the arguments of a compiled entry point do not
// have consistent shapes: the loops index them without bounds checks, so
// that a wrong shape would read or write out of their memory.
inline void check_shape(bool consistent, const char *message) {
  if (!consistent) {
    Rcpp::stop(message);
  }
}

#endif // YASOMI_H
