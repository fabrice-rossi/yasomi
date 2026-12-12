# the topographic error and the energy check their arguments

    Code
      topographic_error(lean)
    Condition
      Error in `topographic_error()`:
      ! The topographic error without `new_data` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Give new data, or fit the map with `keep_data = TRUE`.

---

    Code
      som_energy(lean)
    Condition
      Error in `som_energy()`:
      ! The energy without `new_data` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Give new data, or fit the map with `keep_data = TRUE`.

---

    Code
      som_energy(map, radius = -1)
    Condition
      Error in `som_energy()`:
      ! `radius` must be a non-negative number
      x `radius` is -1.

---

    Code
      topographic_error(map, weights = 1:2)
    Condition
      Error in `topographic_error()`:
      ! `weights` must have one value per observation of `data`
      x `weights` has length 2, but there are 50 observations.

---

    Code
      som_energy(map, data$test, weights = 1:2)
    Condition
      Error in `som_energy()`:
      ! `weights` must have one value per observation of `new_data`
      x `weights` has length 2, but there are 25 observations.

---

    Code
      topographic_error(map, data$test, extra = 1)
    Condition
      Error in `topographic_error()`:
      ! `...` must be empty.
      x Problematic argument:
      * extra = 1

---

    Code
      topographic_error(kmap, tcrossprod(data$train))
    Condition
      Error in `topographic_error()`:
      ! `new_data_norms` is required with `new_data`
      i Give the squared norms of the new observations in the feature space, `K(y, y)` for each new observation `y`.

