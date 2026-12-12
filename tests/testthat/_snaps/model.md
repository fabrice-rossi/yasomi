# Letrémy's schedule trains batch and online maps (#76)

    Code
      model
    Output
      
      -- Self-organising map specification --
      
      * Grid: rectangular grid of 4 x 3 units (Letrémy's distance), diameter 4.
      * Training: batch algorithm, continuous annealing with 20 radii from 2 down to
      0 (Letrémy's schedule).
      * Neighbourhood: gaussian kernel, not normalised, single assignment rule.
      * Initialisation: principal component analysis.

# the building blocks describe themselves

    Code
      som_model(grid)
    Output
      
      -- Self-organising map specification --
      
      * Grid: hexagonal grid of 4 x 3 units, diameter 3.464.
      * Training: batch algorithm, continuous annealing with 20 radii from 2.309 down
      to 0.
      * Neighbourhood: gaussian kernel, not normalised, single assignment rule.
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

