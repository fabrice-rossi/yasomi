# unknown levels of new data are coded as missing values

    Code
      predicted <- predict(map, new_data)
    Condition
      Warning in `predict()`:
      `new_data` has levels absent from the training data, coded as missing values
      x colour: "purple".
      x shape: "triangle".
      i The observations are assigned by their other variables.

# the coding is described

    Code
      model
    Output
      
      -- Self-organising map specification --
      
      * Grid: rectangular grid of 4 x 3 units, diameter 5.
      * Training: batch algorithm, continuous annealing with 6 radii from 3.333 down
      to 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.
      * Factors: balanced indicators, ordered factors by integer codes.
      * Initialisation: principal component analysis.
    Code
      update(model, ordered = NULL, factors = "famd")
    Output
      
      -- Self-organising map specification --
      
      * Grid: rectangular grid of 4 x 3 units, diameter 5.
      * Training: batch algorithm, continuous annealing with 6 radii from 3.333 down
      to 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.
      * Factors: indicators weighted as in FAMD.
      * Initialisation: principal component analysis.
    Code
      update(model, ordered = NULL, factors = "raw")
    Output
      
      -- Self-organising map specification --
      
      * Grid: rectangular grid of 4 x 3 units, diameter 5.
      * Training: batch algorithm, continuous annealing with 6 radii from 3.333 down
      to 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.
      * Factors: raw indicators.
      * Initialisation: principal component analysis.
    Code
      fit(model, ~ x + colour + size, data = data)
    Output
      
      -- Self-organising map --
      
      * Grid: rectangular grid of 4 x 3 units, diameter 5.
      * Training: batch algorithm, continuous annealing with 6 radii from 3.333 down
      to 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.
      * Formula: `~x + colour + size`.
      * Factors coded by balanced indicators: colour.
      * Ordered factors coded by their integer codes: size.
    Code
      summary(fit(update(model, factors = "standardised"), data[2:3]))
    Output
      
      -- Self-organising map --
      
      * Quantisation error: 0.219636.
      * 60 observations, 4 empty units.
      * Grid: rectangular grid of 4 x 3 units, diameter 5.
      * Training: batch algorithm, continuous annealing with radii 3.333, 2.232,
      1.41, 0.7977, 0.3408, and 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.
      * Factors coded by standardised indicators: colour.

# the formula and the variables of new data are checked

    Code
      fit(model, ~x, data = dist(data[1:2]))
    Condition
      Error in `fit()`:
      ! With a formula, `data` must be a data frame
      x `data` is a <dist> object.
    Code
      fit(model, ~x)
    Condition
      Error in `fit()`:
      ! The data of the formula are missing
      i Use `fit(model, ~ x + y, data = df)`.
    Code
      fit(model, data, formula = "x")
    Condition
      Error in `fit()`:
      ! `formula` must be a formula
      x `formula` is a string.
    Code
      fit(model, y ~ x, data = data)
    Condition
      Error in `fit()`:
      ! `formula` must be one-sided
      x The formula has a response: `y ~ x`.
      i Use `~ x + y`.
    Code
      fit(model, ~ x * y, data = data)
    Condition
      Error in `fit()`:
      ! `formula` must not contain interactions or offsets
      x `formula` is `~x * y`.
    Code
      fit(model, ~ x + offset(y), data = data)
    Condition
      Error in `fit()`:
      ! `formula` must not contain interactions or offsets
      x `formula` is `~x + offset(y)`.
    Code
      fit(model, ~1, data = data)
    Condition
      Error in `fit()`:
      ! `formula` must contain variables
      x `formula` is `~1`.
    Code
      fit(model, data.frame(x = 1:4, day = as.Date("2026-12-20") + 1:4))
    Condition
      Error in `fit()`:
      ! The variables of `data` must be numeric, factors, character or logical
      x Variable day is a <Date> object.
    Code
      fit(model, data.frame(x = 1:4, f = factor(rep(NA, 4), levels = "a")))
    Condition
      Error in `fit()`:
      ! Each variable of `data` must have an observed value
      x Variable f has only missing values.
    Code
      predict(map, data[c("colour")])
    Condition
      Error in `predict()`:
      ! The formula of the map cannot be evaluated on `new_data`
      Caused by error:
      ! object 'x' not found
    Code
      predict(frame_map, data[c("x", "y", "size", "shape", "flag")])
    Condition
      Error in `predict()`:
      ! `new_data` must contain the variables of the map
      x Variable colour is missing.
    Code
      predict(frame_map, as.list(data))
    Condition
      Error in `predict()`:
      ! `new_data` must be a data frame with the variables of the map
      x `new_data` is a list.
    Code
      predict(frame_map, new_data)
    Condition
      Error in `predict()`:
      ! Variable colour of `new_data` must be a factor, as in the training data
      x It is a double vector.
    Code
      predict(frame_map, numeric)
    Condition
      Error in `predict()`:
      ! Variable x of `new_data` must be numeric, as in the training data
      x It is a character vector.

