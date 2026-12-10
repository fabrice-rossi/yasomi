#include <cmath>
#include "yasomi.h"

// The kernel functions are defined such that the influence is approximately
// zero when the distance between two units is higher than or equal to the
// radius plus one. The normalisation divides each column, which preserves
// memory locality.
void neighborhood(const double *distances, double *nv, int nb_unit,
                  double radius, int kernel, bool normalised) {
  const int size = nb_unit * nb_unit;
  double tmp;
  switch (static_cast<kernel_type>(kernel)) {
  case gaussian:
    for (int i = 0; i < size; i++) {
      tmp = distances[i] / (radius + 1);
      nv[i] = std::exp(GAUSSIAN_COEFF * tmp * tmp);
    }
    break;
  case linear:
    for (int i = 0; i < size; i++) {
      tmp = distances[i];
      nv[i] = tmp < radius + 1 ? (1 - tmp / (radius + 1)) : 0;
    }
    break;
  case zeroone:
    for (int i = 0; i < size; i++) {
      tmp = distances[i];
      nv[i] = tmp <= radius ? 1 : 0;
    }
    break;
  }
  if (normalised) {
    for (int i = 0; i < nb_unit; i++) {
      const int base = i * nb_unit;
      tmp = 0;
      for (int j = 0; j < nb_unit; j++) {
        tmp += nv[base + j];
      }
      for (int j = 0; j < nb_unit; j++) {
        nv[base + j] /= tmp;
      }
    }
  }
}
