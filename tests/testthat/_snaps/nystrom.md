# the negative eigenvalues are clipped or flipped

    Code
      clipped
    Output
      
      -- Nyström approximation of dissimilarities --
      
      * 21 observations, 21 landmarks.
      * 11 coordinates.
      * 9 negative eigenvalues, dropped.
    Code
      flipped
    Output
      
      -- Nyström approximation of dissimilarities --
      
      * 21 observations, 21 landmarks.
      * 20 coordinates.
      * 9 negative eigenvalues, flipped.

---

    Code
      default
    Output
      
      -- Nyström approximation of dissimilarities --
      
      * 21 observations, 21 landmarks.
      * 19 coordinates.
      * 8 negative eigenvalues, flipped.
      * 1 small eigenvalue, below 0.001 times the largest one, dropped.

# new observations are given by their dissimilarities to the landmarks

    Code
      predict(map, D[1:3, ])
    Condition
      Error in `predict()`:
      ! `new_data` must be a numeric matrix with one row per landmark
      i The map has 30 landmarks: give the dissimilarities between them (in rows) and the new observations (in columns).

---

    Code
      predict(map, replace(cross, 1, NA))
    Condition
      Error in `predict()`:
      ! `new_data` must not contain missing values

# the maps of a Nyström approximation are described

    Code
      map
    Output
      
      -- Self-organising map --
      
      * Nyström approximation of dissimilarities: 10 landmarks, 6 coordinates.
      * Grid: rectangular grid of 3 x 2 units, diameter 3.606.
      * Training: batch algorithm, continuous annealing with 20 radii from 2.404 down
      to 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.
    Code
      summary(map)
    Output
      
      -- Self-organising map --
      
      * Quantisation error: 370216.
      * 21 observations, 0 empty units.
      * Nyström approximation of dissimilarities: 10 landmarks, 6 coordinates.
      * Grid: rectangular grid of 3 x 2 units, diameter 3.606.
      * Training: batch algorithm, continuous annealing with radii 2.404, 2.191,
      1.992, 1.805, 1.63, 1.466, 1.312, 1.168, 1.032, 0.9053, 0.7864, 0.6749, 0.5703,
      0.4723, 0.3803, 0.2942, 0.2134, 0.1376, 0.06659, and 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.

---

    Code
      nystrom_data(as_kernel_matrix(eurodist), 21)
    Output
      
      -- Nyström approximation of a kernel --
      
      * 21 observations, 21 landmarks.
      * 11 coordinates.
      * 9 negative eigenvalues, dropped.

# nystrom_data() checks its arguments

    Code
      nystrom_data(D[1:5, ], 1:5)
    Condition
      Error in `nystrom_data()`:
      ! `type` is needed when `data` is a matrix of the landmarks
      i Use `type = "dissimilarities"` or `type = "kernel"`.
    Code
      nystrom_data(D[1:5, ], 1:4, type = "dissimilarities")
    Condition
      Error in `nystrom_data()`:
      ! `landmarks` must give the indices of the landmarks, the rows of `data`
      x `data` has 5 rows, `landmarks` has length 4.
    Code
      nystrom_data(dist(X), c(1, 1, 2))
    Condition
      Error in `nystrom_data()`:
      ! `landmarks` must be distinct indices of observations
      i They must be between 1 and 150.
    Code
      nystrom_data(dist(X), c(0, 2))
    Condition
      Error in `nystrom_data()`:
      ! `landmarks` must be distinct indices of observations
      i They must be between 1 and 150.
    Code
      nystrom_data(dist(X), 1)
    Condition
      Error in `nystrom_data()`:
      ! `landmarks` must be between 2 and the number of observations
      x `landmarks` is 1, for 150 observations.
    Code
      nystrom_data(dist(X), 200)
    Condition
      Error in `nystrom_data()`:
      ! `landmarks` must be between 2 and the number of observations
      x `landmarks` is 200, for 150 observations.
    Code
      nystrom_data(dist(X), 2.5)
    Condition
      Error in `nystrom_data()`:
      ! `landmarks` must be a positive integer
      x `landmarks` is 2.5.
    Code
      nystrom_data(list())
    Condition
      Error in `nystrom_data()`:
      ! `data` must be a <dist> object, a kernel matrix or a numeric matrix
      x `data` is an empty list.
    Code
      nystrom_data(D[1:5, 6:10], 1:5, type = "dissimilarities")
    Condition
      Error in `nystrom_data()`:
      ! The matrix of the landmarks must be symmetric
    Code
      nystrom_data(as_kernel_matrix(-diag(3)), 3)
    Condition
      Error in `nystrom_data()`:
      ! The matrix of the landmarks has no positive eigenvalue
      i Use `spectrum = "flip"` to keep the negative ones.
    Code
      nystrom_data(dist(c(1, NA, 3)), 2)
    Condition
      Error in `nystrom_data()`:
      ! `data` must not contain missing values
    Code
      nystrom_data(dist(X), 10, tolerance = 1)
    Condition
      Error in `nystrom_data()`:
      ! `tolerance` must be smaller than 1
      x `tolerance` is 1: no eigenvalue would be kept.
    Code
      nystrom_data(dist(X), 10, tolerance = -1)
    Condition
      Error in `nystrom_data()`:
      ! `tolerance` must be a non-negative number
      x `tolerance` is -1.

---

    Code
      fit(som_model(som_grid(3, 2), scaling = "unit_variance"), approximation)
    Condition
      Error in `fit()`:
      ! Only vector data can be scaled
      x `scaling` is "unit_variance", but the data are a Nyström approximation.
      i Use `scaling = "none"`.
    Code
      fit(som_model(som_grid(3, 2), algorithm = som_median()), approximation)
    Condition
      Error in `fit()`:
      ! The median algorithm needs dissimilarities
      x The data are a Nyström approximation.
      i Give a <dist> object, such as `dist(data)`.
    Code
      fit(som_model(som_grid(3, 2), algorithm = som_batch(adaptive = TRUE)),
      approximation)
    Condition
      Error in `fit()`:
      ! The adaptive weights are not implemented for a Nyström approximation
      i Its coordinates are principal coordinates, not variables.

