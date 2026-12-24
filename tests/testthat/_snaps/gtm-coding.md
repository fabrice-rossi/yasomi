# a GTM specification holds the coding of the factors

    Code
      coded
    Output
      
      -- Generative topographic mapping specification --
      
      * Grid: rectangular grid of 5 x 4 units, diameter 6.403.
      * Basis: 4 Gaussian functions and a constant, on a rectangular grid of 2 x 2
      units, diameter 2.828, standard deviation 3.5 (width 1).
      * Regularisation: 0.001.
      * Factors: indicators weighted as in FAMD, ordered factors by integer codes.
      * Training: EM algorithm, at most 500 iterations, tolerance 1e-04.
      * Initialisation: principal component analysis.

# a GTM is fitted to a formula

    Code
      print(gtm)
    Output
      
      -- Generative topographic mapping --
      
      * Grid: rectangular grid of 5 x 4 units, diameter 6.403.
      * Basis: 4 Gaussian functions and a constant, on a rectangular grid of 2 x 2
      units, diameter 2.828, standard deviation 3.5 (width 1).
      * Regularisation: 0.001.
      * Scaling: centred variables of unit variance.
      * Formula: `~log(2 + x) + y + colour`.
      * Factors coded by balanced indicators: colour.

---

    Code
      print(summary(gtm))
    Output
      * Formula: `~log(2 + x) + y + colour`.
      * Factors coded by balanced indicators: colour.

---

    Code
      fit(model, formula)
    Condition
      Error in `fit()`:
      ! The data of the formula are missing
      i Use `fit(model, ~ x + y, data = df)`.
    Code
      fit(model, dist(data[1:2]), formula = ~x)
    Condition
      Error in `fit()`:
      ! With a formula, `data` must be a data frame
      x `data` is a <dist> object.

# a GTM with factors takes new data as the training data

    Code
      unknown <- predict(gtm, novel)
    Condition
      Warning in `predict()`:
      `new_data` has levels absent from the training data, coded as missing values
      x colour: "purple".
      i The observations are assigned by their other variables.

