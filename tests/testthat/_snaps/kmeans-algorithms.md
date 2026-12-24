# fit() keeps the best of the starts of a k-means (#223)

    Code
      km <- withr::with_seed(2, fit(model, X, verbose = TRUE))
    Message
      i Batch k-means, 5 iterations (stable).
      i Best of 6 starts: start 4.
      * Iteration 1: error 0.88807
      * Iteration 2: error 0.624906
      * Iteration 3: error 0.60526
      * Iteration 4: error 0.601823
      * Iteration 5: error 0.601517
      v Final quantisation error: 0.601517.
    Code
      km
    Output
      
      -- Batch k-means clustering --
      
      * 5 clusters of 150 observations.
      * Quantisation error: 0.601517, after 5 iterations (best of 6 starts).
    Code
      given
    Output
      
      -- Batch k-means clustering --
      
      * 5 clusters of 150 observations.
      * Quantisation error: 0.601517, after 2 iterations.

# a k-means of approximated data is that of its coordinates (#223)

    Code
      withr::with_seed(1, fit(kmeans_model(3), reduced))
    Output
      
      -- Batch k-means clustering --
      
      * 3 clusters of 150 observations.
      * Quantisation error: 0.425466, after 6 iterations (best of 10 starts).
      * Principal coordinates of 4 variables: 2 coordinates, holding 97.8% of the
      variance.
    Code
      km
    Output
      
      -- Batch k-means clustering --
      
      * 3 clusters of 150 observations.
      * Quantisation error: 0.525676, after 5 iterations (best of 10 starts).
      * Nyström approximation of dissimilarities: 40 landmarks, 4 coordinates.

# the relational k-means is described and predicts (#223)

    Code
      augment(rkm)
    Condition
      Error in `augment()`:
      ! `data` is required for a relational k-means
      i Give the training observations, for instance the data frame from which the dissimilarities were computed.

---

    Code
      model
    Output
      
      -- Batch k-means specification --
      
      * 3 clusters, at most 75 iterations.
      * Initialisation: random (observations), best of 10 starts.
      * Robust updates: bisquare robust weights (tuning 7).
    Code
      rkm
    Output
      
      -- Relational batch k-means clustering --
      
      * 3 clusters of 75 observations.
      * Quantisation error: 0.854546, after 10 iterations (best of 10 starts).
      * Robust updates: bisquare robust weights (tuning 7).
    Code
      kmeans_model(3, algorithm = som_batch(adaptive = TRUE))
    Output
      
      -- Batch k-means specification --
      
      * 3 clusters, at most 75 iterations.
      * Initialisation: random (kmeans++), best of 10 starts.
      * Weights: adaptive weights of the variables.

