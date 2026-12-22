#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>
#include "yasomi.h"

using namespace Rcpp;

namespace {

// Weighted median of the n values of x: the smallest value at which the
// cumulative weight of the sorted values reaches half the total weight.
double weighted_median(const std::vector<double> &x, const double *w,
                       int n) {
  std::vector<int> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(),
                   [&x](int a, int b) { return x[a] < x[b]; });
  double total = 0;
  for (int i = 0; i < n; i++) {
    total += w[i];
  }
  // the last value when rounding keeps the cumulative weight below half
  double cumulated = 0;
  int i = 0;
  while (i < n - 1) {
    cumulated += w[order[i]];
    if (cumulated >= total / 2) {
      break;
    }
    i++;
  }
  return x[order[i]];
}

// Robust weight functions of the M-estimators, coded as in som_batch()
enum robust_type { not_robust = 0, huber = 1, bisquare = 2, absolute = 3 };

// The robust weights rho(u) of the n observations, from their squared
// distances to the prototypes of their units: u is the distance divided by
// the weighted median of the distances, and the weights are all 1 when
// this median is 0.
void robust_weights(const double *squared, const double *weights, int n,
                    int robust, double tuning, double *rho) {
  std::vector<double> residual(n);
  for (int i = 0; i < n; i++) {
    residual[i] = std::sqrt(squared[i]);
  }
  const double scale = weighted_median(residual, weights, n);
  for (int i = 0; i < n; i++) {
    double w = 1;
    if (scale > 0) {
      const double u = residual[i] / scale;
      switch (robust) {
      case huber:
        w = u <= tuning ? 1 : tuning / u;
        break;
      case bisquare: {
        const double v = u / tuning;
        w = v < 1 ? (1 - v * v) * (1 - v * v) : 0;
        break;
      }
      default:
        // absolute: Weiszfeld's weights, bounded for the observations
        // close to their prototype (at least a thousandth of the median
        // distance): the weights are then those of Huber with tuning
        // 1e-3, up to a factor, and the relational and kernel formulas
        // resolve these distances
        w = 1 / std::max(u, 1e-3);
      }
    }
    rho[i] = w;
  }
}

// Work buffers and fixed inputs of the batch SOM training loops.
struct BatchSom {
  double *proto;
  int nproto;
  const double *data;
  int ndata, dim;
  const double *weights;
  bool heskes;
  const double *grid;
  int kernel;
  bool normalised;
  double cut;
  int threads;
  bool missing;                        // whether data has missing values
  int robust;                          // robust_type
  double tuning;                       // tuning constant of the weights
  std::vector<int> classif;            // best matching units, from 0
  std::vector<double> nv;              // neighbourhood influences
  Neighbourhood neighbourhood;         // their distinct values
  std::vector<double> pre_proto;       // class sums, row major
  std::vector<double> cluster_weight;  // class weights
  std::vector<int> occupied;           // units of positive class weights
  // with missing values, class weights of the observed values of each
  // variable, row major
  std::vector<double> observed_weight;
  // robust updates: squared distances of the observations to their
  // winners, robust weights and weights of the updates
  std::vector<double> squared, robust_weight, update_weight;
  const double *uw;                    // weights of the updates
  // the training trace, one element per assignment
  std::vector<int> step, iteration;
  std::vector<double> radius, error;
  std::vector<int> stable;
  // the prototypes used by each assignment, when they are kept
  bool keep_history;
  std::vector<double> history;

  BatchSom(NumericMatrix &prototypes, const NumericMatrix &x,
           const NumericVector &w, int assignment, const NumericMatrix &g,
           int kernel_, bool normalised_, double cut_, int threads_,
           bool keep_history_, int robust_, double tuning_)
      : proto(prototypes.begin()), nproto(prototypes.nrow()),
        data(x.begin()), ndata(x.nrow()), dim(x.ncol()), weights(w.begin()),
        heskes(assignment == 1), grid(g.begin()), kernel(kernel_),
        normalised(normalised_), cut(cut_), threads(threads_),
        missing(has_missing(x.begin(), x.size())), robust(robust_),
        tuning(tuning_),
        // as in the original .C() interface, every observation starts
        // assigned to the first unit
        classif(ndata, 0), nv(static_cast<size_t>(nproto) * nproto),
        neighbourhood(grid, nproto), pre_proto(nproto * dim),
        cluster_weight(nproto),
        keep_history(keep_history_) {
    if (missing) {
      observed_weight.resize(nproto * dim);
    }
    uw = weights;
    if (robust != not_robust) {
      squared.resize(ndata);
      robust_weight.assign(ndata, 1.0);
      update_weight.assign(weights, weights + ndata);
      uw = update_weight.data();
    }
  }

  void set_radius(double r) {
    neighbourhood.compute(nv.data(), r, kernel, normalised);
  }

  // assigns the observations with the current rule and records the error
  bool assign(int s, double r, int iter) {
    double total_error;
    bool changed;
    if (heskes) {
      changed = bmu_heskes_assign(proto, nv.data(), nproto, data, ndata, dim,
                                  weights, classif.data(), &total_error,
                                  threads, missing, distances());
    } else {
      changed = bmu_assign(proto, nproto, data, ndata, dim, weights,
                           classif.data(), &total_error, threads, missing,
                           distances());
    }
    reweight();
    record(s, r, iter, total_error, changed);
    return changed;
  }

  double *distances() {
    return robust == not_robust ? nullptr : squared.data();
  }

  // the robust weights of the observations, from their distances to the
  // prototypes of their units, divided by their weighted median
  void reweight() {
    if (robust == not_robust) {
      return;
    }
    robust_weights(squared.data(), weights, ndata, robust, tuning,
                   robust_weight.data());
    for (int i = 0; i < ndata; i++) {
      update_weight[i] = weights[i] * robust_weight[i];
    }
  }

  // final assignment with the single rule
  void final_assign(int s, double r) {
    double total_error;
    bool changed = bmu_assign(proto, nproto, data, ndata, dim, weights,
                              classif.data(), &total_error, threads, missing,
                              distances());
    reweight();
    record(s, r, NA_INTEGER, total_error, changed);
  }

  void record(int s, double r, int iter, double e, bool changed) {
    step.push_back(s + 1);
    radius.push_back(r);
    iteration.push_back(iter == NA_INTEGER ? NA_INTEGER : iter + 1);
    error.push_back(e);
    stable.push_back(!changed);
    if (keep_history) {
      history.insert(history.end(), proto, proto + nproto * dim);
    }
  }

  // replaces each prototype by the mean of the centres of mass of the
  // classes, weighted by the influences and the class weights
  void update_prototypes() {
    if (missing) {
      update_prototypes_missing();
      return;
    }
    std::fill(pre_proto.begin(), pre_proto.end(), 0.0);
    std::fill(cluster_weight.begin(), cluster_weight.end(), 0.0);
    for (int indiv = 0; indiv < ndata; indiv++) {
      const int j = classif[indiv];
      const double indiv_weight = uw[indiv];
      cluster_weight[j] += indiv_weight;
      const int proto_base = j * dim;
      for (int k = 0; k < dim; k++) {
        pre_proto[proto_base + k] +=
            indiv_weight * data[indiv + static_cast<R_xlen_t>(k) * ndata];
      }
    }
    // the sums run over the units of positive class weights only, in
    // their order: a large map has many empty units
    occupied.clear();
    for (int l = 0; l < nproto; l++) {
      if (cluster_weight[l] > 0) {
        occupied.push_back(l);
      }
    }
    const int noccupied = static_cast<int>(occupied.size());
    // each prototype is computed independently of the others, so that the
    // results do not depend on the number of threads
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
    {
      std::vector<double> tmp_proto(dim);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int j = 0; j < nproto; j++) {
        const R_xlen_t base = static_cast<R_xlen_t>(j) * nproto;
        double norm = 0;
        for (int o = 0; o < noccupied; o++) {
          const int l = occupied[o];
          norm += nv[base + l] * cluster_weight[l];
        }
        // update only if it is meaningful to do so
        if (norm > cut) {
          std::fill(tmp_proto.begin(), tmp_proto.end(), 0.0);
          for (int o = 0; o < noccupied; o++) {
            const int l = occupied[o];
            const double neigh = nv[base + l];
            const int proto_base = l * dim;
            for (int k = 0; k < dim; k++) {
              tmp_proto[k] += neigh * pre_proto[proto_base + k];
            }
          }
          for (int k = 0; k < dim; k++) {
            proto[j + k * nproto] = tmp_proto[k] / norm;
          }
        }
      }
    }
  }

  // the same update, variable by variable, on the observed values only
  // (Cottrell and Letremy, 2005): a variable of a prototype whose total
  // influence on its observed values is at most cut is left unchanged
  void update_prototypes_missing() {
    std::fill(pre_proto.begin(), pre_proto.end(), 0.0);
    std::fill(observed_weight.begin(), observed_weight.end(), 0.0);
    for (int indiv = 0; indiv < ndata; indiv++) {
      const int proto_base = classif[indiv] * dim;
      const double indiv_weight = uw[indiv];
      for (int k = 0; k < dim; k++) {
        const double value = data[indiv + static_cast<R_xlen_t>(k) * ndata];
        if (!std::isnan(value)) {
          pre_proto[proto_base + k] += indiv_weight * value;
          observed_weight[proto_base + k] += indiv_weight;
        }
      }
    }
    for (int j = 0; j < nproto; j++) {
      const R_xlen_t base = static_cast<R_xlen_t>(j) * nproto;
      for (int k = 0; k < dim; k++) {
        double norm = 0, sum = 0;
        for (int l = 0; l < nproto; l++) {
          const double weight = observed_weight[l * dim + k];
          if (weight > 0) {
            norm += nv[base + l] * weight;
            sum += nv[base + l] * pre_proto[l * dim + k];
          }
        }
        if (norm > cut) {
          proto[j + k * nproto] = sum / norm;
        }
      }
    }
  }

  List result(const NumericMatrix &prototypes) const {
    DataFrame trace = DataFrame::create(
        _["step"] = IntegerVector(step.begin(), step.end()),
        _["radius"] = NumericVector(radius.begin(), radius.end()),
        _["iteration"] = IntegerVector(iteration.begin(), iteration.end()),
        _["error"] = NumericVector(error.begin(), error.end()),
        _["stable"] = LogicalVector(stable.begin(), stable.end()));
    List res = List::create(
        _["prototypes"] = prototypes,
        _["classif"] = one_based(classif.data(), classif.data() + classif.size()),
        _["errors"] = NumericVector(error.begin(), error.end()),
        _["trace"] = trace);
    if (robust != not_robust) {
      res["robust_weights"] =
          NumericVector(robust_weight.begin(), robust_weight.end());
    }
    if (keep_history) {
      NumericVector kept(history.begin(), history.end());
      kept.attr("dim") = IntegerVector::create(
          nproto, dim, static_cast<int>(error.size()));
      res["history"] = kept;
    }
    return res;
  }
};

} // namespace

//' Robust weights of the observations (compiled version)
//'
//' The weights of the robust updates of `som_batch()`, shared by the
//' compiled batch loop and the R loops of the relational and kernel maps.
//'
//' @param squared the squared distances of the observations to the
//'   prototypes of their units, non negative.
//' @param weights the weights of the observations.
//' @param robust the robust weights (1 Huber, 2 bisquare, 3 absolute).
//' @param tuning the tuning constant of the robust weights.
//' @returns The robust weights of the observations: the weight function
//'   of `robust` at their distances divided by the weighted median of
//'   these distances, all 1 when this median is 0.
//' @noRd
// [[Rcpp::export]]
NumericVector cpp_robust_weights(NumericVector squared, NumericVector weights,
                                 int robust, double tuning) {
  check_shape(squared.size() == weights.size(),
              "one weight per observation is needed");
  if (robust < huber || robust > absolute) {
    stop("unknown robust weights");
  }
  NumericVector rho(squared.size());
  robust_weights(squared.begin(), weights.begin(), squared.size(), robust,
                 tuning, rho.begin());
  return rho;
}

//' Batch SOM training loops for vector data (compiled version)
//'
//' @param prototypes the matrix of initial prototypes (not modified).
//' @param data a matrix of observations.
//' @param weights the weights of the observations.
//' @param assignment the assignment rule, 0 for the single rule, 1 for
//'   Heskes' rule.
//' @param grid_dist the matrix of the distances between the units.
//' @param radii the radii of the annealing schedule.
//' @param max_iter the maximum number of epochs for one radius (stepwise
//'   mode).
//' @param kernel the neighbourhood kernel (0 Gaussian, 1 linear, 2 zero-one).
//' @param normalised whether the influences are normalised.
//' @param cut the minimal total influence for a prototype to be updated.
//' @param continuous whether to use the continuous annealing mode (one epoch
//'   per radius) rather than the stepwise one (epochs with the same radius
//'   until the assignment is stable, for at most `max_iter` epochs).
//' @param keep_history whether to keep the prototypes used by each
//'   assignment.
//' @param threads the number of threads of the assignments.
//' @param robust the robust weights of the updates (0 none, 1 Huber, 2
//'   bisquare, 3 absolute, see `som_batch()`).
//' @param tuning the tuning constant of the robust weights.
//' @returns A list with components `prototypes`, `classif` (from 1),
//'   `errors`, the quantisation error after each assignment, and `trace`, a
//'   data frame with one row per assignment: `step` (index of the radius),
//'   `radius`, `iteration` (within the step, `NA` for the final assignment,
//'   always made in the continuous mode),
//'   `error` and `stable` (whether the assignment left every best matching
//'   unit unchanged), and with `keep_history`, `history`, an array with
//'   the prototypes used by each assignment (units x variables x
//'   assignments), and with `robust`, `robust_weights`, the robust weights
//'   of the observations computed from the last assignment.
//' @noRd
// [[Rcpp::export]]
List cpp_batch_som(NumericMatrix prototypes, NumericMatrix data,
                   NumericVector weights, int assignment,
                   NumericMatrix grid_dist, NumericVector radii, int max_iter,
                   int kernel, bool normalised, double cut, bool continuous,
                   bool keep_history, int threads = 1, int robust = 0,
                   double tuning = 0) {
  const int nradii = radii.size();
  if (nradii == 0) {
    stop("the annealing schedule has no radius");
  }
  check_shape(prototypes.ncol() == data.ncol(),
              "the prototypes and the data have different numbers of columns");
  check_shape(grid_dist.nrow() == prototypes.nrow() &&
                  grid_dist.ncol() == prototypes.nrow(),
              "the grid distances do not match the number of prototypes");
  check_shape(weights.size() == data.nrow(),
              "one weight per observation is needed");
  NumericMatrix proto = clone(prototypes);
  BatchSom som(proto, data, weights, assignment, grid_dist, kernel,
               normalised, cut, threads, keep_history, robust, tuning);
  bool changed = true;
  if (continuous) {
    for (int r = 0; r < nradii; r++) {
      som.set_radius(radii[r]);
      changed = som.assign(r, radii[r], 0);
      som.update_prototypes();
    }
  } else {
    som.set_radius(radii[0]);
    for (int r = 0; r < nradii; r++) {
      for (int iter = 0; iter < max_iter; iter++) {
        changed = som.assign(r, radii[r], iter);
        // when the partition is stable or the last epoch is reached, the
        // update uses the next radius
        if (!changed || iter == max_iter - 1) {
          if (r == nradii - 1) {
            break;
          }
          som.set_radius(radii[r + 1]);
        }
        som.update_prototypes();
        if (!changed) {
          break;
        }
      }
    }
  }
  // the training ends with an assignment to the final prototypes: in the
  // continuous mode, they were updated after the last epoch (#55); in the
  // stepwise mode, they were not, and the final assignment repeats the last
  // one when it changed the partition
  if (changed || continuous) {
    som.final_assign(nradii - 1, radii[nradii - 1]);
  }
  return som.result(proto);
}
