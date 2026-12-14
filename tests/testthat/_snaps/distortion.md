# distortion_decomposition() checks its arguments

    Code
      distortion_decomposition(lean)
    Condition
      Error in `distortion_decomposition()`:
      ! The decomposition of the distortion without `new_data` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Give new data, or fit the map with `keep_data = TRUE`.

---

    Code
      distortion_decomposition(map, radius = -1)
    Condition
      Error in `distortion_decomposition()`:
      ! `radius` must be a non-negative number
      x `radius` is -1.

---

    Code
      distortion_decomposition(map, weights = 1:2)
    Condition
      Error in `distortion_decomposition()`:
      ! `weights` must have one value per observation of `data`
      x `weights` has length 2, but there are 50 observations.

---

    Code
      distortion_decomposition(map, data$test, weights = 1:2)
    Condition
      Error in `distortion_decomposition()`:
      ! `weights` must have one value per observation of `new_data`
      x `weights` has length 2, but there are 25 observations.

---

    Code
      distortion_decomposition(rmap, as.matrix(dist(data$train)))
    Condition
      Error in `distortion_decomposition()`:
      ! The decomposition of the distortion of a relational map does not support new data
      x The dissimilarities between the new observations are not given.
      i Decompose the distortion of the training data.

---

    Code
      distortion_decomposition(rlean)
    Condition
      Error in `distortion_decomposition()`:
      ! The decomposition of the distortion needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Fit the map with `keep_data = TRUE`.

# a decomposition of the distortion is printed

    Code
      print(distortion_decomposition(map))
    Output
      
      -- Decomposition of the distortion of a self-organising map --
      
      * 12 units, radius 1.
      * Neighbourhood: linear kernel, normalised.
      * Distortion: 1.882.
      * Local data variance (quantisation): 0.3543 (18.8%).
      * Neighbourhood variance (organisation): 0.8414 (44.7%).
      * Neighbourhood bias: 0.6864 (36.5%).

---

    Code
      print(distortion_decomposition(raw))
    Output
      
      -- Decomposition of the distortion of a self-organising map --
      
      * 12 units, radius 1.
      * Neighbourhood: gaussian kernel, not normalised.
      * Distortion: 2.741.
      * Local data variance (quantisation): 0.6872 (25.1%).
      * Neighbourhood variance (organisation): 1.201 (43.8%).
      * Neighbourhood bias: 0.8529 (31.1%).

# the decomposition of the distortion is drawn

    Code
      ggplot2::autoplot(decomposition, common_scale = NA)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `common_scale` must be `TRUE` or `FALSE`
      x `common_scale` is NA.

