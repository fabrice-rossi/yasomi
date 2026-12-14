# som_tune() checks its arguments

    Code
      som_tune(model, data$train, c(2, 3))
    Condition
      Error in `som_tune()`:
      ! The arguments to tune must be named
      i For instance, `som_tune(model, data, max_radius = c(2, 3))`.
    Code
      som_tune(model, data$train, radius = c(2, 3))
    Condition
      Error in `som_tune()`:
      ! The arguments to tune must be arguments of `som_model()`
      x Unknown argument: `radius`.
    Code
      som_tune(model, data$train, max_radius = c(2, 3), max_radius = 4)
    Condition
      Error in `som_tune()`:
      ! `max_radius` must be given only once.
    Code
      som_tune(model, data$train, max_radius = numeric())
    Condition
      Error in `som_tune()`:
      ! Every tuned argument needs at least one candidate value
      x No value for `max_radius`.
    Code
      som_tune(model, data$train, max_radius = c(2, -1))
    Condition
      Error in `som_tune()`:
      ! Configuration 2 of the tuning is invalid.
      Caused by error:
      ! `max_radius` must be a positive number
      x `max_radius` is -1.
    Code
      som_tune(model, data$train, criterion = "quantisation")
    Condition
      Error in `som_tune()`:
      ! `criterion` must be a function
      x `criterion` is a string.
      i Use for instance `quantisation_error()` or `kaski_lagus_error()`.
    Code
      som_tune(model, data$train, criterion = function(map) 1:2)
    Condition
      Error in `som_tune()`:
      ! `criterion` must return a single number
      x It returned an integer vector.
    Code
      som_tune(model, data$train, weights = 1:3)
    Condition
      Error in `som_tune()`:
      ! Fit 1 of the tuning failed.
      Caused by error in `fit()`:
      ! `weights` must have one value per observation of `data`
      x `weights` has length 3, but there are 50 observations.
    Code
      som_tune(reference_grids()$hex, data$train)
    Condition
      Error in `som_tune()`:
      ! `model` must be a SOM specification created by `som_model()`
      x `model` is a <som_grid> object.

---

    Code
      som_tune(model, data$train, n_init = 2)
    Condition
      Warning:
      The fit of every configuration is deterministic: `n_init` is ignored
      i Use `som_init_random()` for several random initialisations, or the online algorithm `som_online()`.
    Output
      
      -- Tuning of a self-organising map --
      
      * 1 fit.
      * Best fit: 1, with quantisation error 0.268764.
      Best map:
        * Grid: hexagonal grid of 4 x 3 units, diameter 3.464.
        * Training: batch algorithm, continuous annealing with radii 2.309, 1.454,
        0.8192, 0.3488, and 0.
        * Neighbourhood: gaussian kernel, normalised, single assignment rule.

# print() describes the tuning results

    Code
      print(res$tune)
    Output
      
      -- Tuning of a self-organising map --
      
      * 6 fits, tuning `max_radius` and `neighbourhood`.
      * Best fit: 3, with quantisation error 0.21539.
      * Best setting: `max_radius = 2.309401, neighbourhood = "gaussian"`.
      Best map:
        * Grid: hexagonal grid of 4 x 3 units, diameter 3.464.
        * Training: batch algorithm, continuous annealing with 10 radii from 1.309
        down to 0.
        * Neighbourhood: gaussian kernel, normalised, single assignment rule.

---

    Code
      print(kl$tune)
    Output
      
      -- Tuning of a self-organising map --
      
      * 3 fits, tuning `max_radius`.
      * Best fit: 3, with kaski_lagus_error 1.4009 and quantisation error 0.21539.
      * Best setting: `max_radius = 2.309401`.
      Best map:
        * Grid: hexagonal grid of 4 x 3 units, diameter 3.464.
        * Training: batch algorithm, continuous annealing with 10 radii from 1.309
        down to 0.
        * Neighbourhood: gaussian kernel, normalised, single assignment rule.

# som_tune() checks its measures (#110)

    Code
      som_tune(model, data$train, measures = 1)
    Condition
      Error in `som_tune()`:
      ! `measures` must be a character vector or a list
      x `measures` is a number.
      i For instance, `measures = "organisation"`.
    Code
      som_tune(model, data$train, measures = character())
    Condition
      Error in `som_tune()`:
      ! `measures` must be a character vector or a list
      x `measures` is an empty character vector.
      i For instance, `measures = "organisation"`.
    Code
      som_tune(model, data$train, measures = "trustworthiness")
    Condition
      Error in `som_tune()`:
      ! `measures` must contain names of known measures or functions
      x Element 1 is not one of them.
      i The known measures are "quantisation_error", "topographic_error", "kaski_lagus_error", "organisation", and "size".
    Code
      som_tune(model, data$train, measures = list(function(map) 1))
    Condition
      Error in `som_tune()`:
      ! The functions of `measures` must be named
      i For instance, `measures = list(spread = f)`.
    Code
      som_tune(model, data$train, measures = c("size", "size"))
    Condition
      Error in `som_tune()`:
      ! The names of the measures must be distinct and free
      x "size" is already used.
      i Tuned arguments, "run", "criterion", "quantisation_error", "front" and "pareto" name columns of the results.
    Code
      som_tune(model, data$train, min_radius = c(0, 1), measures = list(min_radius = function(
        map) 1, run = function(map) 2))
    Condition
      Error in `som_tune()`:
      ! The names of the measures must be distinct and free
      x "min_radius" and "run" are already used.
      i Tuned arguments, "run", "criterion", "quantisation_error", "front" and "pareto" name columns of the results.
    Code
      som_tune(model, data$train, measures = list(quantisation_error = function(map)
      1))
    Condition
      Error in `som_tune()`:
      ! The names of the measures must be distinct and free
      x "quantisation_error" is already used.
      i Tuned arguments, "run", "criterion", "quantisation_error", "front" and "pareto" name columns of the results.
    Code
      som_tune(model, data$train, measures = list(two = function(map) 1:2))
    Condition
      Error in `som_tune()`:
      ! The measure "two" must return a single number
      x It returned an integer vector.

# print() describes the Pareto front (#110)

    Code
      print(tune)
    Output
      
      -- Tuning of a self-organising map --
      
      * 4 fits, tuning `min_radius`.
      * Best fit: 1, with quantisation error 0.31654.
      * Best setting: `min_radius = 0`.
      * Pareto front of the quantisation error and organisation of the prototypes: 2
      of 4 fits (fits 1 and 2).
      Best map:
        * Grid: hexagonal grid of 4 x 3 units, diameter 3.464.
        * Training: batch algorithm, continuous annealing with 10 radii from 2.309
        down to 0.
        * Neighbourhood: gaussian kernel, normalised, single assignment rule.

