# the share of the variance chooses the coordinates

    Code
      reduced_data(X, rank = 2, share = 0.99)
    Condition
      Warning in `reduced_data()`:
      The coordinates hold less than `share` of the variance
      x The 2 coordinates computed hold 95.8% of the variance.
      i Raise `rank` to keep more of them.
    Output
      
      -- Principal coordinates of vector data --
      
      * 150 observations, 4 variables.
      * 2 coordinates, holding 95.8% of the variance.

---

    Code
      reduced_data(X, share = 0)
    Condition
      Error in `reduced_data()`:
      ! `share` must be a positive number
      x `share` is 0.
    Code
      reduced_data(X, share = 1.5)
    Condition
      Error in `reduced_data()`:
      ! `share` must be a share of the variance, at most 1
      x `share` is 1.5.
    Code
      reduced_data(X, method = "svd")
    Condition
      Error in `reduced_data()`:
      ! `method` must be one of "auto", "exact", or "randomised", not "svd".

# reduced_data() checks its arguments (#67)

    Code
      reduced_data(X, rank = 0)
    Condition
      Error in `reduced_data()`:
      ! `rank` must be a positive integer
      x `rank` is 0.
    Code
      reduced_data(constant)
    Condition
      Error in `reduced_data()`:
      ! `data` must vary
      x Its variables have no variance.
    Code
      reduced_data(X[1, , drop = FALSE])
    Condition
      Error in `reduced_data()`:
      ! `data` must have at least two observations
      x `data` has 1 observation.
    Code
      reduced_data(missing)
    Condition
      Error in `reduced_data()`:
      ! `data` must not contain missing values
      x `data` has missing values in 1 observation.
    Code
      reduced_data(iris)
    Condition
      Error in `reduced_data()`:
      ! The variables of `data` must be numeric
      x Variable Species is not numeric.
    Code
      reduced_data(dist(X))
    Condition
      Error in `reduced_data()`:
      ! `reduced_data()` reduces vector data
      x The data are dissimilarities.
      i Approximate dissimilarities and kernels with `nystrom_data()`.
    Code
      reduced_data(as_kernel_matrix(tcrossprod(X)))
    Condition
      Error in `reduced_data()`:
      ! `reduced_data()` reduces vector data
      x The data are a kernel matrix.
      i Approximate dissimilarities and kernels with `nystrom_data()`.

# reductions and their maps are described (#67)

    Code
      reduction
    Output
      
      -- Principal coordinates of vector data --
      
      * 150 observations, 4 variables.
      * 2 coordinates, holding 95.8% of the variance.
    Code
      map
    Output
      
      -- Self-organising map --
      
      * Principal coordinates of 4 variables: 2 coordinates, holding 95.8% of the
      variance.
      * Grid: rectangular grid of 4 x 3 units, diameter 5.
      * Training: batch algorithm, continuous annealing with 22 radii from 3.333 down
      to 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.
    Code
      summary(map)
    Output
      
      -- Self-organising map --
      
      * Quantisation error: 0.223321.
      * 150 observations, 2 empty units.
      * Principal coordinates of 4 variables: 2 coordinates, holding 95.8% of the
      variance.
      * Grid: rectangular grid of 4 x 3 units, diameter 5.
      * Training: batch algorithm, continuous annealing with radii 3.333, 3.041,
      2.769, 2.514, 2.277, 2.056, 1.85, 1.658, 1.479, 1.312, 1.156, 1.01, 0.8747,
      0.7482, 0.6303, 0.5204, 0.4178, 0.3222, ..., 0.07232, and 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.

# the GTM of all the axes is the GTM of the data

    Code
      small
    Output
      
      -- Generative topographic mapping --
      
      * Principal coordinates of 4 variables: 2 coordinates, holding 96.7% of the
      variance.
      * Grid: hexagonal grid of 8 x 6 units, diameter 8.66.
      * Basis: 4 Gaussian functions and a constant, on a hexagonal grid of 2 x 2
      units, diameter 1.732, standard deviation 5 (width 1).
      * Regularisation: 0.001.
      * Training: EM algorithm, 64 iterations, converged.
      * Variance of the Gaussians: 0.02996.
    Code
      summary(small)
    Output
      
      -- Generative topographic mapping --
      
      * Log-likelihood: -130.48, AIC 282.96, BIC 303.992.
      * Quantisation error: 0.0438826.
      * 50 observations, 23 empty units.
      * Principal coordinates of 4 variables: 2 coordinates, holding 96.7% of the
      variance.
      * Grid: hexagonal grid of 8 x 6 units, diameter 8.66.
      * Basis: 4 Gaussian functions and a constant, on a hexagonal grid of 2 x 2
      units, diameter 1.732, standard deviation 5 (width 1).
      * Regularisation: 0.001.
      * Training: EM algorithm, 64 iterations, converged.
      * Variance of the Gaussians: 0.02996.

# new data are reduced on the axes of the map (#67)

    Code
      predict(map, new_data[, 1:3])
    Condition
      Error in `predict()`:
      ! `new_data` must have the variables of the training data
      x `new_data` has 3 columns, the training data had 4.
    Code
      predict(map, missing)
    Condition
      Error in `predict()`:
      ! `new_data` must not contain missing values
      i The principal coordinates need every value.

# maps of principal coordinates refuse what needs variables (#67)

    Code
      fit(som_model(grid, algorithm = som_median()), reduction)
    Condition
      Error in `fit()`:
      ! The median algorithm needs dissimilarities
      x The data are a reduction of vector data.
      i Give a <dist> object, such as `dist(data)`.
    Code
      fit(som_model(grid, algorithm = som_batch(adaptive = TRUE)), reduction)
    Condition
      Error in `fit()`:
      ! The adaptive weights are not implemented for a reduction of vector data
      i Its coordinates are principal coordinates, not variables.
    Code
      fit(som_model(grid, scaling = "unit_variance"), reduction)
    Condition
      Error in `fit()`:
      ! Only vector data can be scaled
      x `scaling` is "unit_variance", but the data are a reduction of vector data.
      i Use `scaling = "none"`, and scale the data before `reduced_data()`.
    Code
      fit(gtm_model(grid, scaling = "unit_variance"), reduction)
    Condition
      Error in `fit()`:
      ! Only vector data can be scaled
      x `scaling` is "unit_variance", but the data are a reduction of vector data.
      i Use `scaling = "none"`, and scale the data before `reduced_data()`.
    Code
      fit(gtm_model(grid, dimension = 2), reduction)
    Condition
      Error in `fit()`:
      ! `dimension` is for dissimilarities and kernels only
      i The dimension of vector data, or of their principal coordinates, is their number of columns.

---

    Code
      fit(som_model(grid), sparse)
    Condition
      Error in `fit()`:
      ! `data` must be a numeric matrix or data frame, a <dist> object or a kernel matrix
      x `data` is a matrix of the Matrix package.
      i Reduce it to its principal coordinates with `reduced_data()`, which keeps a sparse matrix sparse.

