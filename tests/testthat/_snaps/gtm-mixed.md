# a generalised GTM holds means and probabilities

    Code
      print(map)
    Output
      
      -- Generative topographic mapping --
      
      * Grid: hexagonal grid of 6 x 5 units, diameter 6.083.
      * Basis: 4 Gaussian functions and a constant, on a hexagonal grid of 2 x 2
      units, diameter 1.732, standard deviation 3.818 (width 1).
      * Regularisation: 0.001.
      * Scaling: centred variables of unit variance.
      * Factors with multinomial distributions: colour and shape.

---

    Code
      map$model
    Output
      
      -- Generative topographic mapping specification --
      
      * Grid: hexagonal grid of 6 x 5 units, diameter 6.083.
      * Basis: 4 Gaussian functions and a constant, on a hexagonal grid of 2 x 2
      units, diameter 1.732, standard deviation 3.818 (width 1).
      * Regularisation: 0.001.
      * Scaling: centred variables of unit variance.
      * Factors: multinomial distributions.
      * Training: EM algorithm, at most 500 iterations, tolerance 1e-04.
      * Initialisation: principal component analysis.

# a generalised GTM of factors alone has no Gaussian noise

    Code
      print(map)
    Output
      
      -- Generative topographic mapping --
      
      * Grid: hexagonal grid of 6 x 5 units, diameter 6.083.
      * Basis: 4 Gaussian functions and a constant, on a hexagonal grid of 2 x 2
      units, diameter 1.732, standard deviation 3.818 (width 1).
      * Regularisation: 0.1.
      * Factors with multinomial distributions: colour, shape, sign, and side.

---

    Code
      again <- multinomial_gtm(factors, regularisation = 0.1, scaling = "none")
    Condition
      Warning:
      A GTM of factors alone is a latent trait model
      i It has no Gaussian noise: its beta is 1 by convention and measures nothing.
      This warning is displayed once every 8 hours.

# a generalised GTM refuses what its model does not define

    Code
      prototype_distances(map)
    Condition
      Error in `prototype_distances()`:
      ! `prototype_distances()` gives distances between distant prototypes
      x The model of a GTM with multinomial factors defines distances between neighbouring latent points only.
      i A GTM of coded factors compares its prototypes, e.g. `gtm_model(factors = "balanced")`.

---

    Code
      co_ranking(map)
    Condition
      Error in `co_ranking()`:
      ! `co_ranking()` needs distances between observations
      x The model of a GTM with multinomial factors defines no distance between two observations.
      i A GTM of coded factors compares the observations, e.g. `gtm_model(factors = "balanced")`.

# new data of a generalised GTM can lack levels and variables

    Code
      predicted <- predict(map, new)
    Condition
      Warning in `predict()`:
      `new_data` has levels absent from the training data, coded as missing values
      x colour: "purple".
      i The observations are assigned by their other variables.

