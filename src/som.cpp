#include <Rcpp.h>
#include <algorithm>
#include <vector>
#include "yasomi.h"

using namespace Rcpp;

namespace {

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
  std::vector<int> classif;            // best matching units, from 0
  std::vector<double> nv;              // neighbourhood influences
  std::vector<double> pre_proto;       // class sums, row major
  std::vector<double> cluster_weight;  // class weights
  std::vector<double> tmp_proto;
  // with missing values, class weights of the observed values of each
  // variable, row major
  std::vector<double> observed_weight;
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
           bool keep_history_)
      : proto(prototypes.begin()), nproto(prototypes.nrow()),
        data(x.begin()), ndata(x.nrow()), dim(x.ncol()), weights(w.begin()),
        heskes(assignment == 1), grid(g.begin()), kernel(kernel_),
        normalised(normalised_), cut(cut_), threads(threads_),
        missing(has_missing(x.begin(), x.size())),
        // as in the original .C() interface, every observation starts
        // assigned to the first unit
        classif(ndata, 0), nv(nproto * nproto),
        pre_proto(nproto * dim), cluster_weight(nproto), tmp_proto(dim),
        keep_history(keep_history_) {
    if (missing) {
      observed_weight.resize(nproto * dim);
    }
  }

  void set_radius(double r) {
    neighborhood(grid, nv.data(), nproto, r, kernel, normalised);
  }

  // assigns the observations with the current rule and records the error
  bool assign(int s, double r, int iter) {
    double total_error;
    bool changed;
    if (heskes) {
      changed = bmu_heskes_assign(proto, nv.data(), nproto, data, ndata, dim,
                                  weights, classif.data(), &total_error,
                                  threads, missing);
    } else {
      changed = bmu_assign(proto, nproto, data, ndata, dim, weights,
                           classif.data(), &total_error, threads, missing);
    }
    record(s, r, iter, total_error, changed);
    return changed;
  }

  // final assignment with the single rule
  void final_assign(int s, double r) {
    double total_error;
    bool changed = bmu_assign(proto, nproto, data, ndata, dim, weights,
                              classif.data(), &total_error, threads, missing);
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
      const double indiv_weight = weights[indiv];
      cluster_weight[j] += indiv_weight;
      const int proto_base = j * dim;
      for (int k = 0; k < dim; k++) {
        pre_proto[proto_base + k] +=
            indiv_weight * data[indiv + static_cast<R_xlen_t>(k) * ndata];
      }
    }
    for (int j = 0; j < nproto; j++) {
      const int base = j * nproto;
      double norm = 0;
      for (int l = 0; l < nproto; l++) {
        if (cluster_weight[l] > 0) {
          norm += nv[base + l] * cluster_weight[l];
        }
      }
      // update only if it is meaningful to do so
      if (norm > cut) {
        std::fill(tmp_proto.begin(), tmp_proto.end(), 0.0);
        for (int l = 0; l < nproto; l++) {
          if (cluster_weight[l] > 0) {
            const double neigh = nv[base + l];
            const int proto_base = l * dim;
            for (int k = 0; k < dim; k++) {
              tmp_proto[k] += neigh * pre_proto[proto_base + k];
            }
          }
        }
        for (int k = 0; k < dim; k++) {
          proto[j + k * nproto] = tmp_proto[k] / norm;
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
      const double indiv_weight = weights[indiv];
      for (int k = 0; k < dim; k++) {
        const double value = data[indiv + static_cast<R_xlen_t>(k) * ndata];
        if (!std::isnan(value)) {
          pre_proto[proto_base + k] += indiv_weight * value;
          observed_weight[proto_base + k] += indiv_weight;
        }
      }
    }
    for (int j = 0; j < nproto; j++) {
      const int base = j * nproto;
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
//' @returns A list with components `prototypes`, `classif` (from 1),
//'   `errors`, the quantisation error after each assignment, and `trace`, a
//'   data frame with one row per assignment: `step` (index of the radius),
//'   `radius`, `iteration` (within the step, `NA` for the final assignment,
//'   always made in the continuous mode),
//'   `error` and `stable` (whether the assignment left every best matching
//'   unit unchanged), and with `keep_history`, `history`, an array with
//'   the prototypes used by each assignment (units x variables x
//'   assignments).
//' @noRd
// [[Rcpp::export]]
List cpp_batch_som(NumericMatrix prototypes, NumericMatrix data,
                   NumericVector weights, int assignment,
                   NumericMatrix grid_dist, NumericVector radii, int max_iter,
                   int kernel, bool normalised, double cut, bool continuous,
                   bool keep_history, int threads = 1) {
  const int nradii = radii.size();
  if (nradii == 0) {
    stop("the annealing schedule has no radius");
  }
  NumericMatrix proto = clone(prototypes);
  BatchSom som(proto, data, weights, assignment, grid_dist, kernel,
               normalised, cut, threads, keep_history);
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
