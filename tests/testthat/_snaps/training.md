# training_quality() checks its arguments

    Code
      training_quality(plain, "energy")
    Condition
      Error in `training_quality()`:
      ! `training_quality()` needs the prototypes of the training for "energy"
      x The map was fitted with `keep_history = FALSE`.
      i Fit the map with `keep_history = TRUE`.

---

    Code
      training_quality(lean)
    Condition
      Error in `training_quality()`:
      ! `training_quality()` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Fit the map with `keep_data = TRUE`.

---

    Code
      training_quality(plain, "kaski")
    Condition
      Error in `training_quality()`:
      ! `training_quality()` needs the prototypes of the training for "kaski_lagus_error"
      x The map was fitted with `keep_history = FALSE`.
      i Fit the map with `keep_history = TRUE`.

---

    Code
      training_quality(plain, "inertia")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "quantisation_error", "topographic_error", "kaski_lagus_error", "energy", "distortion", "local_variance", "neighbourhood_variance", "neighbourhood_bias", "spread"

---

    Code
      training_quality(list())
    Condition
      Error in `training_quality()`:
      ! `object` must be a fitted map
      x `object` is an empty list.
      i Fit a map with `fit()`.

---

    Code
      fit(model, data$train, keep_history = NA)
    Condition
      Error in `fit()`:
      ! `keep_history` must be `TRUE` or `FALSE`
      x `keep_history` is NA.

# fortify() gives the quality along the training

    Code
      ggplot2::autoplot(quality, colour = "red")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `...` must be empty.
      x Problematic argument:
      * colour = "red"

