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

# the warning of a sparse k-means is shown once (#231)

    Code
      km <- withr::with_seed(5, fit(model, d$X))
    Condition
      Warning in `fit()`:
      The sparse weights of a k-means start from random prototypes
      i They may keep noise variables, or leave out variables that separate the clusters.
      i When noise variables are suspected, select the variables with a map first (`som_model()` with the same algorithm), then cluster the variables it keeps.
      This warning is displayed once every 8 hours.

