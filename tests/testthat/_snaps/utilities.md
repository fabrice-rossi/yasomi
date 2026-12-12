# as_kernel_matrix() normalises kernels into cosines (#15)

    Code
      as_kernel_matrix(diag(c(1, 0, 1)), cosine = TRUE)
    Condition
      Error in `as_kernel_matrix()`:
      ! The cosine normalisation needs a positive diagonal
      x Observation 2 has a null or negative norm in the feature space.

---

    Code
      as_kernel_matrix(diag(c(0, 0, 1)), cosine = TRUE)
    Condition
      Error in `as_kernel_matrix()`:
      ! The cosine normalisation needs a positive diagonal
      x Observations 1 and 2 have a null or negative norm in the feature space.

---

    Code
      as_kernel_matrix(diag(3), cosine = NA)
    Condition
      Error in `as_kernel_matrix()`:
      ! `cosine` must be `TRUE` or `FALSE`
      x `cosine` is NA.

# as_kernel_matrix() corrects the spectrum of indefinite kernels (#65)

    Code
      as_kernel_matrix(eurodist, spectrum = "square")
    Condition
      Error in `as_kernel_matrix()`:
      ! `spectrum` must be one of "none", "clip", "flip", or "shift", not "square".

