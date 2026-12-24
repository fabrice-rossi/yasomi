# the prototypes of a k-means are compared and grouped (#224)

    Code
      super_cluster(km, k = 2, contiguous = TRUE)
    Condition
      Error in `super_cluster()`:
      ! The clusters of a k-means have no neighbours
      i Use `contiguous = FALSE`.

# summary() measures the separation of the clusters (#224)

    Code
      described
    Output
      
      -- Batch k-means clustering --
      
      * 3 clusters, with 38, 38, and 37 observations.
      * Quantisation error: 0.993552, after 5 iterations (stable).
      * Explained variance: 75.9%.
      * Pseudo-F: 173.4.
      
      Analysis of variance of the variables:
                        F p.value    R2
      Sepal.Length 186.80  <2e-16 0.773
      Sepal.Width   52.05  <2e-16 0.486
      Petal.Length 600.70  <2e-16 0.916
      Petal.Width  381.80  <2e-16 0.874
    Code
      summary(relational)
    Output
      
      -- Relational batch k-means clustering --
      
      * 3 clusters, with 38, 38, and 37 observations.
      * Quantisation error: 0.993552, after 5 iterations (stable).
      * Explained variance: 75.9%.
      * Pseudo-F: 173.4.

