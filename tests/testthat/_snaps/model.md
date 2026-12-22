# Letrémy's schedule trains batch and online maps (#76)

    Code
      model
    Output
      
      -- Self-organising map specification --
      
      * Grid: rectangular grid of 4 x 3 units (Letrémy's distance), diameter 4.
      * Training: batch algorithm, continuous annealing with 20 radii from 2 down to
      0 (Letrémy's schedule).
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.
      * Initialisation: principal component analysis.

# the building blocks describe themselves

    Code
      som_model(grid)
    Output
      
      -- Self-organising map specification --
      
      * Grid: hexagonal grid of 4 x 3 units, diameter 3.464.
      * Training: batch algorithm, continuous annealing with 20 radii from 2.309 down
      to 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.
      * Initialisation: principal component analysis.
    Code
      som_model(grid, neighbourhood = "zero_one", assignment = "heskes", steps = 4,
        algorithm = som_batch("stepwise", max_iter = 10), init = som_init_random(
          "partition"))
    Output
      
      -- Self-organising map specification --
      
      * Grid: hexagonal grid of 4 x 3 units, diameter 3.464.
      * Training: batch algorithm, stepwise annealing with radii 2.309, 1.221,
      0.4902, and 0.
      * Neighbourhood: zero_one kernel, normalised, heskes assignment rule.
      * Initialisation: random (partition).
    Code
      som_batch()
    Output
      Batch algorithm, continuous annealing (one epoch per radius).
    Code
      som_batch("stepwise")
    Output
      Batch algorithm, stepwise annealing (at most 75 epochs per radius).
    Code
      som_batch("stepwise", max_iter = 1)
    Output
      Batch algorithm, stepwise annealing (at most 1 epoch per radius).
    Code
      som_init_pca()
    Output
      Initialisation of the prototypes: principal component analysis.
    Code
      som_init_pca("exact")
    Output
      Initialisation of the prototypes: exact principal component analysis.
    Code
      som_init_pca("randomised")
    Output
      Initialisation of the prototypes: randomised principal component analysis.
    Code
      som_init_random()
    Output
      Initialisation of the prototypes: random (observations).
    Code
      som_init_given(matrix(0, 12, 4))
    Output
      Initialisation of the prototypes: given prototypes.

# validate_som_model() checks the components

    Code
      validate_som_model(list())
    Condition
      Error:
      ! `model` must be a SOM specification created by `som_model()`
      x `model` is an empty list.
    Code
      validate_som_model(reversed)
    Condition
      Error:
      ! `radii` must be `steps` finite radii in decreasing order
    Code
      validate_som_model(no_init)
    Condition
      Error:
      ! `init` must be an initialisation of the prototypes

# the randomised PCA does not check the kernel (#89)

    Code
      som_init_pca("lanczos")
    Condition
      Error in `som_init_pca()`:
      ! `method` must be one of "auto", "exact", or "randomised", not "lanczos".

# som_init_layout() starts the units from their nearest observations (#170)

    Code
      print(init)
    Output
      Initialisation of the prototypes: layout of the observations in the plane (5
      neighbours).

# som_init_layout() checks its arguments (#170)

    Code
      som_init_layout("layout")
    Condition
      Error in `som_init_layout()`:
      ! `layout` must be a numeric matrix or data frame
      x `layout` is a string.
    Code
      som_init_layout(layout[, 1, drop = FALSE])
    Condition
      Error in `som_init_layout()`:
      ! `layout` must have two columns, the coordinates in the plane
      x `layout` has 1 column, expected 2.
    Code
      som_init_layout(missing)
    Condition
      Error in `som_init_layout()`:
      ! `layout` must contain finite coordinates
      x `layout` contains 1 missing or infinite value.
    Code
      som_init_layout(layout, neighbours = 0)
    Condition
      Error in `som_init_layout()`:
      ! `neighbours` must be a positive integer
      x `neighbours` is 0.
    Code
      initial_prototypes(som_init_layout(layout[-1, ]), X, som_grid(3, 2))
    Condition
      Error in `initial_prototypes()`:
      ! `layout` must have one row per observation of `data`
      x `layout` has 49 rows, expected 50.
    Code
      initial_prototypes(som_init_layout(layout, 20), X, som_grid(3, 2), weights = c(
        rep(1, 10), rep(0, nrow(X) - 10)))
    Condition
      Error in `initial_prototypes()`:
      ! `neighbours` must be at most the number of observations of positive weight
      x `neighbours` is 20, but `data` has 10 observations of positive weight.
    Code
      fit(som_model(som_sphere(1), init = som_init_layout(layout)), X)
    Condition
      Error in `fit()`:
      ! A layout in the plane cannot start a map on a sphere
      i Use `som_init_pca()`, or give the initial prototypes.
    Code
      kmeans_model(3, init = som_init_layout(layout))
    Condition
      Error in `kmeans_model()`:
      ! The k-means cannot use the layout initialisation
      i It needs a prior structure: use `som_init_random()` or give the initial prototypes.

