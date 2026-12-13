# som_reliability() computes the chosen measures

    Code
      print(result)
    Output
      
      -- Reliability of a self-organising map --
      
      * 4 bootstrap samples; neighbours: units at most 1 apart.
      * Pairs of observations neighbours by chance: 38.2%; pairs whose neighbourhood
        differs from chance: 20.5%.
      * Mean stability of the neighbourhoods of the observations: 0.849.
      * Topographic error: 0.04 (whole data), 0.03 in the bag and 0.05882 out of the
        bag (means).
      * Kaski-Lagus error: 1.502 (whole data), 1.309 in the bag and 1.656 out of the
        bag (means).

---

    Code
      som_reliability(d$model, d$X, measures = "energy")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "quantisation_error", "topographic_error", "kaski_lagus_error"

# som_reliability() checks its arguments

    Code
      som_reliability(d$model, d$X, n_boot = 0)
    Condition
      Error in `som_reliability()`:
      ! `n_boot` must be a positive integer
      x `n_boot` is 0.

---

    Code
      som_reliability(d$model, d$X, radius = "a")
    Condition
      Error in `som_reliability()`:
      ! `radius` must be a non-negative number
      x `radius` is "a".

---

    Code
      som_reliability(d$model, d$X, clusters = 3)
    Condition
      Error in `som_reliability()`:
      ! `clusters` must be a function
      x `clusters` is a number.
      i For instance `function(map) super_cluster(map, k = 4)`.

---

    Code
      som_reliability(d$model, d$X, n_boot = 2, clusters = function(map) 1:2)
    Condition
      Error in `som_reliability()`:
      ! `clusters` must return super-clusters of the units
      x It returned an integer vector.
      i Return a cut of `super_cluster()`, or a vector with one value per unit.

---

    Code
      som_reliability(d$model, d$X, n_boot = 2, weights = 1:3)
    Condition
      Error in `som_reliability()`:
      ! `weights` must have one value per observation of `data`
      x `weights` has length 3, but there are 50 observations.

# the reliability is printed and summarised

    Code
      print(result)
    Output
      
      -- Reliability of a self-organising map --
      
      * 10 bootstrap samples; neighbours: units at most 1 apart.
      * Pairs of observations neighbours by chance: 36.4%; pairs whose neighbourhood
        differs from chance: 66%.
      * Mean stability of the neighbourhoods of the observations: 0.826.
      * Quantisation error: 0.3031 (whole data), 0.2422 in the bag and 0.5193 out of
        the bag (means).
      * Topographic error: 0.04 (whole data), 0.038 in the bag and 0.05025 out of the
        bag (means).
      * Kaski-Lagus error: 1.502 (whole data), 1.405 in the bag and 1.732 out of the
        bag (means).
      * Stability of the super-clusters (mean Jaccard similarity): 1.00, 0.88, and
        0.71.

---

    Code
      print(plain)
    Output
      
      -- Reliability of a self-organising map --
      
      * 3 bootstrap samples; neighbours: units at most 1 apart.
      * Pairs of observations neighbours by chance: 37.2%; pairs whose neighbourhood
        differs from chance: 0%.
      * Mean stability of the neighbourhoods of the observations: 0.836.
      * Quantisation error: 0.3031 (whole data), 0.2069 in the bag and 0.5464 out of
        the bag (means).
      * Topographic error: 0.04 (whole data), 0.07333 in the bag and 0 out of the bag
        (means).
      * Kaski-Lagus error: 1.502 (whole data), 1.35 in the bag and 1.715 out of the
        bag (means).

# the displays of the reliability give their data

    Code
      ggplot2::autoplot(plain, type = "clusters")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The "clusters" display needs super-clusters
      i Give `clusters` to `som_reliability()`.

---

    Code
      ggplot2::fortify(plain, type = "map")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "stability", "errors", "clusters"

