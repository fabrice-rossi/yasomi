# som_tune() chooses the number of clusters (#225)

    Code
      som_tune(kmeans_model(2), X, k = 2:3, measures = "topographic_error")
    Condition
      Error in `som_tune()`:
      ! `measures` must contain names of known measures or functions
      x Element 1 is not one of them.
      i The known measures are "quantisation_error", "silhouette", "explained_variance", "pseudo_f", and "size".
    Code
      som_tune(kmeans_model(2), X, max_radius = 2:3)
    Condition
      Error in `som_tune()`:
      ! The arguments to tune must be arguments of `kmeans_model()`
      x Unknown argument: `max_radius`.
    Code
      som_tune(kmeans_model(2), X, k = c(2, 0))
    Condition
      Error in `som_tune()`:
      ! Configuration 2 of the tuning is invalid.
      Caused by error:
      ! `k` must be a positive integer
      x `k` is 0.

# som_reliability() measures the stability of the clusters (#225)

    Code
      reliability
    Output
      
      -- Reliability of a k-means clustering --
      
      * 6 bootstrap samples.
      * Pairs of observations in the same cluster by chance: 34.1%; pairs that differ
        from chance: 32.9%.
      * Mean stability of the observations, which stay with those of their cluster:
        0.942.
      * Quantisation error: 0.9273 (whole data), 0.9688 in the bag and 0.9208 out of
        the bag (means).
      * Stability of the clusters (mean Jaccard similarity): 1.00, 0.91, and 0.90.

---

    Code
      som_reliability(kmeans_model(2), table(iris$Species, iris[[1]] > 5))
    Condition
      Error in `som_reliability()`:
      ! The k-means cannot cluster a contingency table
      i Map its rows and its columns with `som_model()` (KORRESP), or give the counts of its rows as vectors, with `unclass()`.

