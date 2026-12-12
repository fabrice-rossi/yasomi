# the adaptive weights are described and checked

    Code
      som_batch(adaptive = TRUE)
    Output
      Batch algorithm, continuous annealing (one epoch per radius), adaptive weights
      of the variables.
    Code
      som_model(som_grid(3, 2), algorithm = som_batch(adaptive = TRUE))
    Output
      
      -- Self-organising map specification --
      
      * Grid: rectangular grid of 3 x 2 units, diameter 3.606.
      * Training: batch algorithm, continuous annealing, adaptive weights of the
      variables with 20 radii from 2.404 down to 0.
      * Neighbourhood: gaussian kernel, not normalised, single assignment rule.
      * Initialisation: principal component analysis.

---

    Code
      som_batch(robust = "huber", adaptive = TRUE)
    Condition
      Error in `som_batch()`:
      ! The adaptive weights of the variables and the robust updates cannot be combined
      i Use `robust = "none"` or `adaptive = FALSE`.

---

    Code
      fit(model, dist(iris[1:10, 1:4]))
    Condition
      Error in `fit()`:
      ! The adaptive weights are not implemented for dissimilarity data
      i They weight the variables of vector data, or several dissimilarities given as a list of <dist> objects.
      i Use `som_batch(adaptive = FALSE)`.

---

    Code
      fit(model, as_kernel_matrix(dist(iris[1:10, 1:4])))
    Condition
      Error in `fit()`:
      ! The adaptive weights are not implemented for kernel data
      i They weight the variables of vector data, or several dissimilarities given as a list of <dist> objects.
      i Use `som_batch(adaptive = FALSE)`.

---

    Code
      fit(model, incomplete)
    Condition
      Error in `fit()`:
      ! The adaptive weights of the variables need data without missing values
      i Impute the missing values first, e.g. with `som_impute()`.

---

    Code
      fit(update(model, assignment = "heskes"), iris[1:20, 1:4])
    Condition
      Error in `fit()`:
      ! The "heskes" assignment rule is not implemented for the adaptive weights of the variables
      i Use `assignment = "single"`.

