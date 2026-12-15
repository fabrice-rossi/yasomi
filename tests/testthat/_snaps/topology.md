# the topology measures check their arguments

    Code
      connectivity(lean)
    Condition
      Error in `connectivity()`:
      ! The connectivity without `new_data` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Give new data, or fit the map with `keep_data = TRUE`.

---

    Code
      connectivity(map, weights = 1:2)
    Condition
      Error in `connectivity()`:
      ! `weights` must have one value per observation of `data`
      x `weights` has length 2, but there are 50 observations.

---

    Code
      topographic_function(map, data$test, weights = 1)
    Condition
      Error in `topographic_function()`:
      ! `weights` must have one value per observation of `new_data`
      x `weights` has length 1, but there are 25 observations.

---

    Code
      trustworthiness(lean)
    Condition
      Error in `trustworthiness()`:
      ! `trustworthiness()` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Fit the map with `keep_data = TRUE`, or use `level = "prototypes"`.

---

    Code
      trustworthiness(map, k = 0)
    Condition
      Error in `trustworthiness()`:
      ! `k` must contain whole numbers between 1 and 24
      i The sizes of the neighbourhoods must be at most half the number of other observations (49).

---

    Code
      trustworthiness(map, k = 100)
    Condition
      Error in `trustworthiness()`:
      ! `k` must contain whole numbers between 1 and 24
      i The sizes of the neighbourhoods must be at most half the number of other observations (49).

---

    Code
      trustworthiness(map, k = 1.5)
    Condition
      Error in `trustworthiness()`:
      ! `k` must contain whole numbers between 1 and 24
      i The sizes of the neighbourhoods must be at most half the number of other observations (49).

---

    Code
      trustworthiness(tiny)
    Condition
      Error in `trustworthiness()`:
      ! `trustworthiness()` needs at least 3 observations
      x The map has 2 observations.

---

    Code
      topographic_product(list())
    Condition
      Error in `topographic_product()`:
      ! `object` must be a fitted map
      x `object` is an empty list.
      i Fit a map with `fit()`.

# connectivity objects are printed

    Code
      connectivity(map)
    Output
      Connectivity of a self-organising map with 12 units
      * 14 pairs of connected units
      * 1 topology violation (connected units that are not neighbours), 4% of the
      strength of the connections

# fortify() gives the data of the topology displays

    Code
      ggplot2::autoplot(links, colour = "red")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `...` must be empty.
      x Problematic argument:
      * colour = "red"

