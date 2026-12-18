#include <cmath>
#include <unordered_map>
#include "yasomi.h"

// The kernel functions are defined such that the influence is approximately
// zero when the distance between two units is higher than or equal to the
// radius plus one.
static inline double influence(double distance, double radius,
                               kernel_type kernel) {
  double tmp;
  switch (kernel) {
  case gaussian:
    tmp = distance / (radius + 1);
    return std::exp(GAUSSIAN_COEFF * tmp * tmp);
  case linear:
    return distance < radius + 1 ? (1 - distance / (radius + 1)) : 0;
  default:
    return distance <= radius ? 1 : 0;
  }
}

// The normalisation divides each column, which preserves memory locality.
static void normalise(double *nv, int nb_unit) {
  for (int i = 0; i < nb_unit; i++) {
    const R_xlen_t base = static_cast<R_xlen_t>(i) * nb_unit;
    double tmp = 0;
    for (int j = 0; j < nb_unit; j++) {
      tmp += nv[base + j];
    }
    for (int j = 0; j < nb_unit; j++) {
      nv[base + j] /= tmp;
    }
  }
}

void neighborhood(const double *distances, double *nv, int nb_unit,
                  double radius, int kernel, bool normalised) {
  const R_xlen_t size = static_cast<R_xlen_t>(nb_unit) * nb_unit;
  const kernel_type type = static_cast<kernel_type>(kernel);
  for (R_xlen_t i = 0; i < size; i++) {
    nv[i] = influence(distances[i], radius, type);
  }
  if (normalised) {
    normalise(nv, nb_unit);
  }
}

Neighbourhood::Neighbourhood(const double *distances_, int nb_unit_)
    : distances(distances_), nb_unit(nb_unit_) {
  const R_xlen_t size = static_cast<R_xlen_t>(nb_unit) * nb_unit;
  // beyond size / 4 distinct distances (those of a sphere are computed
  // with rounding errors), the lookup gains little over the kernel
  const R_xlen_t limit = size / 4;
  std::unordered_map<double, int> seen;
  index.resize(size);
  for (R_xlen_t i = 0; i < size; i++) {
    auto found = seen.find(distances[i]);
    if (found == seen.end()) {
      if (static_cast<R_xlen_t>(values.size()) >= limit) {
        index.clear();
        values.clear();
        return;
      }
      found = seen.emplace(distances[i], static_cast<int>(values.size())).first;
      values.push_back(distances[i]);
    }
    index[i] = found->second;
  }
}

void Neighbourhood::compute(double *nv, double radius, int kernel,
                            bool normalised) {
  if (index.empty()) {
    neighborhood(distances, nv, nb_unit, radius, kernel, normalised);
    return;
  }
  const kernel_type type = static_cast<kernel_type>(kernel);
  table.resize(values.size());
  for (size_t v = 0; v < values.size(); v++) {
    table[v] = influence(values[v], radius, type);
  }
  const R_xlen_t size = static_cast<R_xlen_t>(index.size());
  for (R_xlen_t i = 0; i < size; i++) {
    nv[i] = table[index[i]];
  }
  if (normalised) {
    normalise(nv, nb_unit);
  }
}
