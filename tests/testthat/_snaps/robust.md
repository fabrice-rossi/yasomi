# the robust updates are described and checked

    Code
      som_robust()
    Output
      Robust updates: Huber's robust weights (tuning 2).
    Code
      som_robust("bisquare")
    Output
      Robust updates: bisquare robust weights (tuning 7).
    Code
      som_robust("absolute", tuning = 3)
    Output
      Robust updates: absolute robust weights (spatial medians).
    Code
      som_batch(robust = TRUE)
    Output
      Batch algorithm, continuous annealing (one epoch per radius), Huber's robust
      weights (tuning 2).
    Code
      som_batch(robust = som_robust("huber"))
    Output
      Batch algorithm, continuous annealing (one epoch per radius), Huber's robust
      weights (tuning 2).
    Code
      som_batch("stepwise", robust = som_robust("bisquare", tuning = 5))
    Output
      Batch algorithm, stepwise annealing (at most 75 epochs per radius), bisquare
      robust weights (tuning 5).
    Code
      som_batch(robust = som_robust("absolute"))
    Output
      Batch algorithm, continuous annealing (one epoch per radius), absolute robust
      weights (spatial medians).
    Code
      som_batch(robust = som_robust("median"))
    Output
      Batch algorithm, continuous annealing (one epoch per radius), coordinate-wise
      medians.
    Code
      som_model(som_grid(3, 2), algorithm = som_batch(robust = som_robust("huber")))
    Output
      
      -- Self-organising map specification --
      
      * Grid: rectangular grid of 3 x 2 units, diameter 3.606.
      * Training: batch algorithm, continuous annealing, Huber's robust weights
      (tuning 2) with 20 radii from 2.404 down to 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.
      * Initialisation: principal component analysis.

---

    Code
      som_robust("huber", tuning = -1)
    Condition
      Error in `som_robust()`:
      ! `tuning` must be a positive number
      x `tuning` is -1.
    Code
      som_robust("tukey")
    Condition
      Error in `som_robust()`:
      ! `method` must be one of "huber", "bisquare", "absolute", or "median", not "tukey".
    Code
      som_batch(robust = "huber")
    Condition
      Error in `som_batch()`:
      ! `robust` must be `TRUE`, `FALSE` or a specification made by `som_robust()`
      x It is a string.

---

    Code
      fit(model, dist(X))
    Condition
      Error in `fit()`:
      ! The coordinate-wise medians need the variables of vector data
      x `data` holds dissimilarities.
      i Use another method of `som_robust()`, or `som_median()` for dissimilarities.
    Code
      fit(model, as_kernel_matrix(tcrossprod(X)))
    Condition
      Error in `fit()`:
      ! The coordinate-wise medians need the variables of vector data
      x `data` holds a kernel matrix.
      i Use another method of `som_robust()`, or `som_median()` for dissimilarities.
    Code
      fit(model, reduced_data(X, rank = 2))
    Condition
      Error in `fit()`:
      ! The coordinate-wise medians need the variables of vector data
      x `data` holds a reduction of vector data.
      i Use another method of `som_robust()`, or `som_median()` for dissimilarities.
    Code
      fit(model, table(mtcars$cyl, mtcars$gear))
    Condition
      Error in `fit()`:
      ! The coordinate-wise medians need the variables of vector data
      x `data` holds a contingency table.
      i Use another method of `som_robust()`, or `som_median()` for dissimilarities.

# robust relational maps handle dissimilarities that are not Euclidean

    Code
      cpp_robust_weights(1, 1, 4L, 1)
    Condition
      Error:
      ! unknown robust weights

