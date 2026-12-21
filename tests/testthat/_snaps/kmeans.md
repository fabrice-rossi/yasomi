# the k-means takes a formula

    Code
      fit(model, y ~ x, data)
    Condition
      Error in `fit()`:
      ! `formula` must be one-sided
      x The formula has a response: `y ~ x`.
      i Use `~ x + y`.

# the k-means refuses missing values and scaled kernels

    Code
      fit(kmeans_model(2), data)
    Condition
      Error in `fit()`:
      ! `data` must not contain missing values
      x `data` has missing values in 1 observation.

# the scaling and the coding of the k-means are described

    Code
      model
    Output
      
      -- Batch k-means specification --
      
      * 2 clusters, at most 75 iterations.
      * Initialisation: given prototypes.
      * Scaling: centred variables.
      * Factors: balanced indicators, ordered factors by integer codes.
    Code
      kmeans_model(2, factors = "famd")
    Output
      
      -- Batch k-means specification --
      
      * 2 clusters, at most 75 iterations.
      * Initialisation: random (observations).
      * Factors: indicators weighted as in FAMD.
    Code
      fit(model, ~ x + colour + size, data = data)
    Output
      
      -- Batch k-means clustering --
      
      * 2 clusters of 60 observations.
      * Quantisation error: 1.72905, after 7 iterations.
      * Scaling: centred variables.
      * Formula: `~x + colour + size`.
      * Factors coded by balanced indicators: colour.
      * Ordered factors coded by their integer codes: size.

