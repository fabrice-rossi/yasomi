# the quality measures of new data accept weights (#13)

    Code
      kaski_lagus_error(som, d$X, weights = 1:3)
    Condition
      Error in `kaski_lagus_error()`:
      ! `weights` must have one value per observation of `new_data`
      x `weights` has length 3, but there are 140 observations.

---

    Code
      quantisation_error(km, weights = d$weights)
    Condition
      Error in `quantisation_error()`:
      ! `quantisation_error()` cannot use other weights with a k-means clustering

# weights without new data replace those of the training data

    Code
      quantisation_error(numeric, weights = 1:3)
    Condition
      Error in `quantisation_error()`:
      ! `weights` must have one value per observation of `data`
      x `weights` has length 3, but there are 180 observations.

---

    Code
      quantisation_error(no_data, weights = weights)
    Condition
      Error in `quantisation_error()`:
      ! The quantisation error with `weights` without `new_data` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Give new data, or fit the map with `keep_data = TRUE`.

