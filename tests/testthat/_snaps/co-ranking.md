# co_ranking() and trustworthiness() follow their definitions on a projection (#167)

    Code
      print(ranks)
    Output
      
      -- Co-ranking of the data and of a projection --
      
      * 40 observations.
      * Area under R_NX(K) against log K: -0.01517.
      * Largest LCMC: 0.01622, for neighbourhoods of 2 observations.
      * Mean B_NX(K): -0.01478 (extrusive).

# the measures of a projection check their arguments (#167)

    Code
      co_ranking(coordinates)
    Condition
      Error in `co_ranking()`:
      ! `data` is absent but must be supplied.

---

    Code
      co_ranking(coordinates[-1, ], X)
    Condition
      Error in `co_ranking()`:
      ! `object` must place the observations of `data`
      x `object` places 49 observations, `data` has 50 observations.

---

    Code
      trustworthiness(coordinates, X[-1, ])
    Condition
      Error in `trustworthiness()`:
      ! `object` must place the observations of `data`
      x `object` places 50 observations, `data` has 49 observations.

---

    Code
      co_ranking(coordinates[1:2, ], X[1:2, ])
    Condition
      Error in `co_ranking()`:
      ! `co_ranking()` needs at least 3 observations
      x `data` has 2 observations.

---

    Code
      co_ranking(coordinates, X, level = "prototypes")
    Condition
      Error in `co_ranking()`:
      ! `...` must be empty.
      x Problematic argument:
      * level = "prototypes"

---

    Code
      trustworthiness(coordinates, X, k = 100)
    Condition
      Error in `trustworthiness()`:
      ! `k` must contain whole numbers between 1 and 24
      i The sizes of the neighbourhoods must be at most half the number of other observations (49).

---

    Code
      co_ranking(coordinates, X, keep_matrix = NA)
    Condition
      Error in `co_ranking()`:
      ! `keep_matrix` must be `TRUE` or `FALSE`
      x `keep_matrix` is NA.

---

    Code
      co_ranking(missing, X)
    Condition
      Error in `co_ranking()`:
      ! `object` must not contain missing values
      x `object` has missing values in 1 observation.

---

    Code
      co_ranking(coordinates, letters)
    Condition
      Error in `co_ranking()`:
      ! `data` must be a numeric matrix or data frame, a <dist> object or a kernel matrix
      x `data` is a character vector.

---

    Code
      co_ranking("coordinates", X)
    Condition
      Error in `co_ranking()`:
      ! `object` must be a fitted map or a projection of the observations
      x `object` is a string.
      i Fit a map with `fit()`, or give the coordinates of the observations in the projection (a numeric matrix or data frame) or a <dist> object of their distances.

# co_ranking() ranks new observations among the training ones

    Code
      print(ranks)
    Output
      
      -- Co-ranking of the data and of a self-organising map --
      
      * 25 new observations among 50 training observations.
      * Area under R_NX(K) against log K: 0.3863.
      * Largest LCMC: 0.444, for neighbourhoods of 7 observations.
      * Mean B_NX(K): -0.003076 (extrusive).

# the co-ranking of new data checks its arguments

    Code
      co_ranking(map, level = "prototypes", new_data = data$test)
    Condition
      Error in `co_ranking()`:
      ! `new_data` needs `level = "observations"`
      i New observations are compared with the training observations, not with the prototypes.
    Code
      co_ranking(lean, new_data = data$test)
    Condition
      Error in `co_ranking()`:
      ! `co_ranking()` with `new_data` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Fit the map with `keep_data = TRUE`.
    Code
      trustworthiness(map, k = 26, new_data = data$test)
    Condition
      Error in `trustworthiness()`:
      ! `k` must contain whole numbers between 1 and 25
      i The sizes of the neighbourhoods must be at most half the number of training observations (50).
    Code
      co_ranking(map, new_data = data$test, new_data_norms = 1)
    Condition
      Error in `co_ranking()`:
      ! `...` must be empty.
      x Problematic argument:
      * new_data_norms = 1
    Code
      co_ranking(map, new_data_norms = 1)
    Condition
      Error in `co_ranking()`:
      ! `...` must be empty.
      x Problematic argument:
      * new_data_norms = 1
    Code
      co_ranking(kernel, new_data = tcrossprod(data$train, data$test))
    Condition
      Error in `co_ranking()`:
      ! `new_data_norms` is required with `new_data`
      i Give the squared norms of the new observations in the feature space, `K(y, y)` for each new observation `y`.
    Code
      co_ranking(korresp, new_data = matrix(1, 2, 2))
    Condition
      Error in `co_ranking()`:
      ! New data are not implemented for the maps of contingency tables
      i `augment()` gives the units of the rows and the columns of the table.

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
      ! `object` must be a fitted map or a projection of the observations
      x `object` is an empty list.
      i Fit a map with `fit()`, or give the coordinates of the observations in the projection (a numeric matrix or data frame) or a <dist> object of their distances.

# fortify() gives the data of the co-ranking displays

    Code
      ggplot2::autoplot(co_ranking(map), type = "matrix")
    Condition
      Error in `ggplot2::autoplot()`:
      ! The co-ranking matrix was not kept
      i Compute it with `co_ranking(keep_matrix = TRUE)`.

