# sparse weights are specified and checked (#219)

    Code
      som_adaptive(sparse = TRUE)
    Output
      Sparse adaptive weights of the variables at the chance level (margin 2,
      refitted from the radius 1).
    Code
      som_adaptive(c(1, 1, 2), sparse = TRUE, margin = 3, refit_radius = 2)
    Output
      Sparse adaptive weights of 2 groups of variables at the chance level (margin 3,
      refitted from the radius 2).
    Code
      som_adaptive(sparse = TRUE, refit = FALSE)
    Output
      Sparse adaptive weights of the variables at the chance level (margin 2, not
      refitted).

---

    Code
      som_adaptive(sparse = NA)
    Condition
      Error in `som_adaptive()`:
      ! `sparse` must be `TRUE` or `FALSE`
      x `sparse` is NA.
    Code
      som_adaptive(margin = -1)
    Condition
      Error in `som_adaptive()`:
      ! `margin` must be a non-negative number
      x `margin` is -1.
    Code
      som_adaptive(refit = "yes")
    Condition
      Error in `som_adaptive()`:
      ! `refit` must be `TRUE` or `FALSE`
      x `refit` is "yes".
    Code
      som_adaptive(refit_radius = 0)
    Condition
      Error in `som_adaptive()`:
      ! `refit_radius` must be a positive number
      x `refit_radius` is 0.
    Code
      som_model(som_grid(3, 2), min_radius = 1, algorithm = sparse_batch())
    Condition
      Error in `som_model()`:
      ! The refit of the sparse weights must start above the final radius
      x `refit_radius` of `som_adaptive()` is 1 and `min_radius` is 1.
    Code
      som_model(som_grid(3, 2), decrease = "letremy", algorithm = sparse_batch(
        refit_radius = 0.5))
    Condition
      Error in `som_model()`:
      ! Letrémy's schedule starts at a radius of 1 or more
      x `refit_radius` of `som_adaptive()` is 0.5.

