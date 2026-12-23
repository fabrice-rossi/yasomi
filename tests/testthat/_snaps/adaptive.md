# groups of variables share their adaptive weights (#64)

    Code
      som_adaptive()
    Output
      Adaptive weights of the variables.
    Code
      som_adaptive(groups = groups)
    Output
      Adaptive weights of 3 groups of variables.
    Code
      som_batch(adaptive = som_adaptive(groups = groups))
    Output
      Batch algorithm, continuous annealing (one epoch per radius), adaptive weights
      of 3 groups of variables.
    Code
      som_adaptive(groups = NA)
    Condition
      Error in `som_adaptive()`:
      ! `groups` must be `NULL` or a vector giving the group of each variable or dissimilarity, without missing values
      x It is `NA`.

---

    Code
      som_batch(adaptive = groups)
    Condition
      Error in `som_batch()`:
      ! `adaptive` must be `TRUE`, `FALSE` or a specification made by `som_adaptive()`
      x It is a character vector.
      i Give the groups of variables by `som_adaptive(groups = )`.

---

    Code
      som_adaptive(groups = list(1, 2))
    Condition
      Error in `som_adaptive()`:
      ! `groups` must be `NULL` or a vector giving the group of each variable or dissimilarity, without missing values
      x It is a list.

---

    Code
      fit(update(model, algorithm = grouped_batch(1:3)), d$X)
    Condition
      Error in `fit()`:
      ! The adaptive weights must give the group of each of the variables
      x `groups` has length 3, for 5 variables.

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
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.
      * Initialisation: principal component analysis.

---

    Code
      som_batch(robust = TRUE, adaptive = TRUE)
    Condition
      Error in `som_batch()`:
      ! The adaptive weights of the variables and the robust updates cannot be combined
      i Use `robust = FALSE` or `adaptive = FALSE`.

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

# the adaptive weights are drawn (#218)

    Code
      ggplot2::autoplot(fit(som_model(som_grid(3, 2)), d$X), type = "weights")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The map has no adaptive weights
      i Fit it with `som_batch(adaptive = TRUE)`.

