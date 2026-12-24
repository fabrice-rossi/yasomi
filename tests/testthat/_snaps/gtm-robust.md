# a robust GTM gives low weights to the outliers

    Code
      print(map$model)
    Output
      
      -- Generative topographic mapping specification --
      
      * Grid: hexagonal grid of 6 x 5 units, diameter 6.083.
      * Basis: 4 Gaussian functions and a constant, on a hexagonal grid of 2 x 2
      units, diameter 1.732, standard deviation 3.818 (width 1).
      * Regularisation: 0.001.
      * Noise: Student distributions, 3 degrees of freedom.
      * Training: EM algorithm, at most 500 iterations, tolerance 1e-04.
      * Initialisation: principal component analysis.

---

    Code
      print(map)
    Output
      
      -- Generative topographic mapping --
      
      * Grid: hexagonal grid of 6 x 5 units, diameter 6.083.
      * Basis: 4 Gaussian functions and a constant, on a hexagonal grid of 2 x 2
      units, diameter 1.732, standard deviation 3.818 (width 1).
      * Regularisation: 0.001.
      * Noise: Student distributions, 3 degrees of freedom, squared scale <value>.

---

    Code
      print(summary(robust_gtm(data, robust = TRUE))$model)
    Output
      
      -- Generative topographic mapping specification --
      
      * Grid: hexagonal grid of 6 x 5 units, diameter 6.083.
      * Basis: 4 Gaussian functions and a constant, on a hexagonal grid of 2 x 2
      units, diameter 1.732, standard deviation 3.818 (width 1).
      * Regularisation: 0.001.
      * Noise: Student distributions, degrees of freedom estimated between 1 and 100.
      * Training: EM algorithm, at most 500 iterations, tolerance 1e-04.
      * Initialisation: principal component analysis.

# the degrees of freedom stay where the likelihood is bounded

    Code
      fitted <- suppressWarnings(robust_gtm(data, robust = gtm_robust(1), grid = grid,
      max_iter = 2), classes = "yasomi_warning_not_converged")
    Condition
      Warning:
      The likelihood of the robust GTM is unbounded
      x Its degrees of freedom (1) are at or under the limit of these data (1.33): the scale of the noise can shrink to zero around the observations that the mapping goes through.
      i Use more degrees of freedom in `gtm_robust()`, or estimate them.

# the robust noise of a GTM is checked and described

    Code
      print(gtm_robust())
    Output
      Robust noise: Student distributions, degrees of freedom estimated between 1 and
      100.

---

    Code
      print(gtm_robust(2.5))
    Output
      Robust noise: Student distributions, 2.5 degrees of freedom.

---

    Code
      gtm_robust(0)
    Condition
      Error in `gtm_robust()`:
      ! `nu` must be a positive number
      x `nu` is 0.
    Code
      gtm_robust(range = c(3, 1))
    Condition
      Error in `gtm_robust()`:
      ! `range` must hold two increasing positive numbers
      x It is a double vector.
    Code
      gtm_robust(range = c(0, 10))
    Condition
      Error in `gtm_robust()`:
      ! `range` must hold two increasing positive numbers
      x It is a double vector.
    Code
      gtm_robust(range = 4)
    Condition
      Error in `gtm_robust()`:
      ! `range` must hold two increasing positive numbers
      x It is a number.
    Code
      gtm_model(grid, robust = "student")
    Condition
      Error in `gtm_model()`:
      ! `robust` must be `TRUE`, `FALSE` or a specification made by `gtm_robust()`
      x It is a string.
    Code
      gtm_model(grid, robust = som_robust())
    Condition
      Error in `gtm_model()`:
      ! `robust` must be `TRUE`, `FALSE` or a specification made by `gtm_robust()`
      x It is a <som_robust> object.

