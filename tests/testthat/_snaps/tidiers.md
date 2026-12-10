# augment() checks its data

    Code
      augment(nfit)
    Condition
      Error in `augment()`:
      ! `augment()` without `data` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Give the training observations in `data`, or fit the map with `keep_data = TRUE`.
    Code
      augment(fit_reference_map("relational"))
    Condition
      Error in `augment()`:
      ! `data` is required for a relational map
      i Give the training observations, for instance the data frame from which the dissimilarities were computed.
    Code
      augment(fit_reference_map("kernel"))
    Condition
      Error in `augment()`:
      ! `data` is required for a kernel map
      i Give the training observations, for instance the data frame from which the kernel was computed.
    Code
      augment(kfit, data$train)
    Condition
      Error in `augment()`:
      ! `augment()` on a kernel map needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Fit the map with `keep_data = TRUE`.

