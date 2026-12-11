# the quality measures of new data accept weights (#13)

    Code
      quantisation_error(som, weights = d$weights)
    Condition
      Error in `quantisation_error()`:
      ! `weights` must come with `new_data`
      i Without `new_data`, the weights of the training data are used.

---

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
      ! `weights` must come with `new_data`
      i Without `new_data`, the weights of the training data are used.

