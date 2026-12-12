# the robust updates are described and checked

    Code
      som_batch(robust = "huber")
    Output
      Batch algorithm, continuous annealing (one epoch per radius), Huber's robust
      weights (tuning 2).
    Code
      som_batch("stepwise", robust = "bisquare", tuning = 5)
    Output
      Batch algorithm, stepwise annealing (at most 75 epochs per radius), bisquare
      robust weights (tuning 5).
    Code
      som_batch(robust = "absolute")
    Output
      Batch algorithm, continuous annealing (one epoch per radius), absolute robust
      weights (spatial medians).
    Code
      som_model(som_grid(3, 2), algorithm = som_batch(robust = "huber"))
    Output
      
      -- Self-organising map specification --
      
      * Grid: rectangular grid of 3 x 2 units, diameter 3.606.
      * Training: batch algorithm, continuous annealing, Huber's robust weights
      (tuning 2) with 20 radii from 2.404 down to 0.
      * Neighbourhood: gaussian kernel, not normalised, single assignment rule.
      * Initialisation: principal component analysis.

---

    Code
      som_batch(robust = "huber", tuning = -1)
    Condition
      Error in `som_batch()`:
      ! `tuning` must be a positive number
      x `tuning` is -1.

---

    Code
      fit(model, dist(iris[1:10, 1:4]))
    Condition
      Error in `fit()`:
      ! The robust updates are not implemented for dissimilarity data
      i Use `som_batch(robust = "none")`.

---

    Code
      fit(model, as_kernel_matrix(dist(iris[1:10, 1:4])))
    Condition
      Error in `fit()`:
      ! The robust updates are not implemented for kernel data
      i Use `som_batch(robust = "none")`.

