# a k-means selects its variables and refits (#231)

    Code
      model
    Output
      
      -- Batch k-means specification --
      
      * 3 clusters, at most 75 iterations.
      * Initialisation: given prototypes.
      * Weights: sparse adaptive weights of the variables at the chance level (margin
      2, refitted).
    Code
      km
    Output
      
      -- Batch k-means clustering --
      
      * 3 clusters of 150 observations.
      * Quantisation error: 2.74196, after 2 iterations.
      * Weights: sparse adaptive weights of the variables at the chance level (margin
      2, refitted).

# a sparse k-means warns about few random starts (#231)

    Code
      km <- withr::with_seed(5, fit(model, d$X))
    Condition
      Warning in `fit()`:
      The sparse weights of a k-means need several random starts
      x The best of 4 starts may keep noise variables.
      i Use at least 5 starts (`n_init`), 10 by default.
    Code
      km <- withr::with_seed(5, fit(update(model, n_init = 1), d$X))
    Condition
      Warning in `fit()`:
      The sparse weights of a k-means need several random starts
      x A single start may keep noise variables.
      i Use at least 5 starts (`n_init`), 10 by default.

