# glance() summarises the curves of the co-ranking

    Code
      print(ranks)
    Output
      
      -- Co-ranking of the data and of a self-organising map --
      
      * 50 observations.
      * Area under R_NX(K) against log K: 0.4359.
      * Largest LCMC: 0.4766, for neighbourhoods of 6 observations.
      * Mean B_NX(K): 0.01129 (intrusive).

---

    Code
      print(co_ranking(map, level = "prototypes"))
    Output
      
      -- Co-ranking of the data and of a self-organising map --
      
      * 12 units.
      * Area under R_NX(K) against log K: 0.4417.
      * Largest LCMC: 0.4044, for neighbourhoods of 4 units.
      * Mean B_NX(K): -0.01162 (extrusive).

# co_ranking() checks its arguments

    Code
      co_ranking(lean)
    Condition
      Error in `co_ranking()`:
      ! `co_ranking()` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Fit the map with `keep_data = TRUE`, or use `level = "prototypes"`.

---

    Code
      co_ranking(lean, level = "units")
    Condition
      Error in `match.arg()`:
      ! 'arg' should be one of "observations", "prototypes"

---

    Code
      co_ranking(lean, keep_matrix = NA)
    Condition
      Error in `co_ranking()`:
      ! `keep_matrix` must be `TRUE` or `FALSE`
      x `keep_matrix` is NA.

---

    Code
      co_ranking(pair, level = "prototypes")
    Condition
      Error in `co_ranking()`:
      ! `co_ranking()` needs at least 3 units
      x The map has 2 units.

---

    Code
      trustworthiness(pair, level = "prototypes")
    Condition
      Error in `trustworthiness()`:
      ! `trustworthiness()` needs at least 3 units
      x The map has 2 units.

---

    Code
      co_ranking(list())
    Condition
      Error in `co_ranking()`:
      ! `object` must be a fitted map
      x `object` is an empty list.
      i Fit a map with `fit()`.

# fortify() gives the data of the co-ranking displays

    Code
      ggplot2::autoplot(co_ranking(map), type = "matrix")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The co-ranking matrix was not kept
      i Compute it with `co_ranking(keep_matrix = TRUE)`.

