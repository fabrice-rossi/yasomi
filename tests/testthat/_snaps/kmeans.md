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
      * Initialisation: random (kmeans++).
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

# k-means++ is the default initialisation of the k-means

    Code
      som_init_random("kmeans++")
    Output
      Initialisation of the prototypes: random (kmeans++).
    Code
      som_init_random("kmeans++", candidates = 3)
    Output
      Initialisation of the prototypes: random (kmeans++, 3 candidates).

---

    Code
      som_init_random("partition", candidates = 2)
    Condition
      Error in `som_init_random()`:
      ! `candidates` is only used by the "kmeans++" method
      x `method` is "partition".

# update() changes a k-means specification (#221)

    Code
      update(model, 4)
    Condition
      Error in `update()`:
      ! The arguments to change must be named
      i For instance, `update(model, k = 4)`.
    Code
      update(model, centers = 4)
    Condition
      Error in `update()`:
      ! The arguments to change must be arguments of `kmeans_model()`
      x Unknown argument: `centers`.
    Code
      update(model, k = 0)
    Condition
      Error:
      ! `k` must be a positive integer
      x `k` is 0.

# the k-means refuses a contingency table (#221)

    Code
      fit(kmeans_model(2), counts)
    Condition
      Error in `fit()`:
      ! The k-means cannot cluster a contingency table
      i Map its rows and its columns with `som_model()` (KORRESP), or give the counts of its rows as vectors, with `unclass()`.

