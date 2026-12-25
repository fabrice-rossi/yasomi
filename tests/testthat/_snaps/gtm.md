# the step of the prototypes measures the latent sampling (#157)

    Code
      coarse <- fit(gtm_model(som_grid(5, 4)), data)
    Condition
      Warning:
      The latent grid is too coarse for the fitted mapping
      x The prototypes of neighbouring units are 4.67 standard deviations of the noise apart (median).
      i Use a `grid` with more units, or fewer basis functions, in `gtm_model()`.

# fit() fits a GTM on every prior structure (#157)

    Code
      suppressWarnings(fit(gtm_model(som_grid(5, 4), max_iter = 2, tol = 0), data,
      verbose = TRUE))
    Message
      EM algorithm: 2 iterations, did not converge.
      i Log-likelihood from -294.018 to -177.974.
    Output
      
      -- Generative topographic mapping --
      
      * Grid: rectangular grid of 5 x 4 units, diameter 6.403.
      * Basis: 4 Gaussian functions and a constant, on a rectangular grid of 2 x 2
      units, diameter 2.828, standard deviation 3.5 (width 1).
      * Regularisation: 0.001.
      * Training: EM algorithm, 2 iterations, did not converge.
      * Variance of the Gaussians: 0.1935.

# a fitted GTM is described, measured and tidied (#157)

    Code
      model
    Output
      
      -- Generative topographic mapping specification --
      
      * Grid: hexagonal grid of 5 x 4 units, diameter 5.196.
      * Basis: 4 Gaussian functions and a constant, on a hexagonal grid of 2 x 2
      units, diameter 1.732, standard deviation 3 (width 1).
      * Regularisation: 0.001.
      * Training: EM algorithm, at most 500 iterations, tolerance 1e-04.
      * Initialisation: principal component analysis.
    Code
      update(model, basis = som_grid(3, 3), width = 2, scaling = "centre")
    Output
      
      -- Generative topographic mapping specification --
      
      * Grid: hexagonal grid of 5 x 4 units, diameter 5.196.
      * Basis: 9 Gaussian functions and a constant, on a rectangular grid of 3 x 3
      units, diameter 4.243, standard deviation 3.549 (width 2).
      * Regularisation: 0.001.
      * Scaling: centred variables.
      * Training: EM algorithm, at most 500 iterations, tolerance 1e-04.
      * Initialisation: principal component analysis.
    Code
      map
    Output
      
      -- Generative topographic mapping --
      
      * Grid: hexagonal grid of 5 x 4 units, diameter 5.196.
      * Basis: 4 Gaussian functions and a constant, on a hexagonal grid of 2 x 2
      units, diameter 1.732, standard deviation 3 (width 1).
      * Regularisation: 0.001.
      * Training: EM algorithm, 16 iterations, converged.
      * Variance of the Gaussians: 0.06675.
    Code
      summary(map)
    Output
      
      -- Generative topographic mapping --
      
      * Log-likelihood: -140.386, AIC 322.773, BIC 362.925.
      * Quantisation error: 0.235416.
      * 50 observations, 4 empty units.
      * Grid: hexagonal grid of 5 x 4 units, diameter 5.196.
      * Basis: 4 Gaussian functions and a constant, on a hexagonal grid of 2 x 2
      units, diameter 1.732, standard deviation 3 (width 1).
      * Regularisation: 0.001.
      * Training: EM algorithm, 16 iterations, converged.
      * Variance of the Gaussians: 0.06675.

---

    Code
      responsibilities(bare)
    Condition
      Error in `responsibilities()`:
      ! The posterior distribution of the observations needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Give the observations in `new_data`, or fit the map with `keep_data = TRUE`.
    Code
      posterior_means(bare)
    Condition
      Error in `posterior_means()`:
      ! The posterior distribution of the observations needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Give the observations in `new_data`, or fit the map with `keep_data = TRUE`.
    Code
      augment(bare)
    Condition
      Error in `augment()`:
      ! `augment()` without `data` needs the training data
      x The map was fitted with `keep_data = FALSE`.
      i Give the training observations in `data`, or fit the map with `keep_data = TRUE`.

# predict() places new observations on a GTM (#157)

    Code
      predict(map, new_data[, 1:3])
    Condition
      Error in `predict()`:
      ! `new_data` must have one column per variable of the map
      x `new_data` has 3 columns, expected 4.
    Code
      predict(map, new_data, extra = 1)
    Condition
      Error in `predict()`:
      ! `...` must be empty.
      x Problematic argument:
      * extra = 1

# the measures that need a neighbourhood refuse a GTM (#157)

    Code
      som_energy(map)
    Condition
      Error in `som_energy()`:
      ! Heskes' energy needs the neighbourhood of a self-organising map
      x A GTM has no neighbourhood.
      i Measure a GTM by its log-likelihood, with `logLik()`.
    Code
      distortion_decomposition(map)
    Condition
      Error in `distortion_decomposition()`:
      ! The distortion needs the neighbourhood of a self-organising map
      x A GTM has no neighbourhood.
      i Measure a GTM by its log-likelihood, with `logLik()`.

# a GTM has no u-matrix nor density of a self-organising map

    Code
      u_matrix(map)
    Condition
      Error in `u_matrix()`:
      ! A GTM has no u-matrix
      x The latent points of a GTM sample a continuous mapping, whose stretch is given by its magnification factors.
      i Use `magnification()`, or the "magnification" display of `autoplot()`.
    Code
      distance_surface(map)
    Condition
      Error in `distance_surface()`:
      ! A GTM has no u-matrix
      x The latent points of a GTM sample a continuous mapping, whose stretch is given by its magnification factors.
      i Use `magnification()`, or the "magnification" display of `autoplot()`.
    Code
      gradient_field(map)
    Condition
      Error in `gradient_field()`:
      ! A GTM has no gradient field
      x The latent points of a GTM sample a continuous mapping, whose stretch is given by its magnification factors.
      i Use `magnification()`, or the "magnification" display of `autoplot()`.
    Code
      smoothed_hits(map)
    Condition
      Error in `smoothed_hits()`:
      ! A GTM has no smoothed hits
      x A GTM shares each observation among its latent points by its responsibilities.
      i Use `responsibilities()`, or the "mass" display of `autoplot()`.
    Code
      p_matrix(map)
    Condition
      Error in `p_matrix()`:
      ! A GTM has no P-matrix
      x The model of a GTM is a density: its magnification factors and its posterior mass tell where the data are.
      i Use `magnification()`, or the "magnification" and "mass" displays of `autoplot()`.
    Code
      u_star_matrix(map)
    Condition
      Error in `u_star_matrix()`:
      ! A GTM has no U*-matrix
      x The model of a GTM is a density: its magnification factors and its posterior mass tell where the data are.
      i Use `magnification()`, or the "magnification" and "mass" displays of `autoplot()`.

---

    Code
      ggplot2::autoplot(distances)
    Condition
      Error in `ggplot2::autoplot()`:
      ! A GTM has no u-matrix
      x The latent points of a GTM sample a continuous mapping, whose stretch is given by its magnification factors.
      i Use `magnification()`, or the "magnification" display of `autoplot()`.

# training_quality() follows the EM algorithm of a GTM (#157)

    Code
      training_quality(map, "energy")
    Condition
      Error in `training_quality()`:
      ! Heskes' energy needs the neighbourhood of a self-organising map
      x A GTM has no neighbourhood.
      i Measure a GTM by its log-likelihood, with `logLik()`.
    Code
      training_quality(map, "local_variance")
    Condition
      Error in `training_quality()`:
      ! The distortion needs the neighbourhood of a self-organising map
      x A GTM has no neighbourhood.
      i Measure a GTM by its log-likelihood, with `logLik()`.

# gtm_model() and fit() check their arguments (#157)

    Code
      gtm_model("grid")
    Condition
      Error in `gtm_model()`:
      ! `grid` must be a prior structure created by `som_grid()`
      x `grid` is a string.
    Code
      gtm_model(som_grid(1, 1))
    Condition
      Error in `gtm_model()`:
      ! `grid` must have at least two units
      i Its units are the latent points of the GTM.
    Code
      gtm_model(grid, basis = som_sphere(1))
    Condition
      Error in `gtm_model()`:
      ! `basis` must be a sphere exactly when `grid` is one
      x `grid` is a rectangular grid of 5 x 4 units, diameter 6.403, `basis` a geodesic sphere of 12 units (1 subdivision), diameter 2.838.
    Code
      gtm_model(som_sphere(2), basis = som_grid(2, 2))
    Condition
      Error in `gtm_model()`:
      ! `basis` must be a sphere exactly when `grid` is one
      x `grid` is a geodesic sphere of 42 units (2 subdivisions), diameter 5.316, `basis` a rectangular grid of 2 x 2 units, diameter 2.828.
    Code
      gtm_model(grid, basis = som_grid(3, 3, wrap = "both"))
    Condition
      Error in `gtm_model()`:
      ! `basis` must wrap in the same directions as `grid`
      x `grid` is a rectangular grid of 5 x 4 units, diameter 6.403, `basis` a rectangular grid of 3 x 3 units, wrapped into a torus, diameter 2.121.
    Code
      gtm_model(grid, basis = som_grid(1, 1))
    Condition
      Error in `gtm_model()`:
      ! `basis` must have at least two units
      i The width of the basis functions is relative to the distance between neighbouring centres.
    Code
      gtm_model(grid, width = 0)
    Condition
      Error in `gtm_model()`:
      ! `width` must be a positive number
      x `width` is 0.
    Code
      gtm_model(grid, regularisation = -1)
    Condition
      Error in `gtm_model()`:
      ! `regularisation` must be a non-negative number
      x `regularisation` is -1.
    Code
      gtm_model(grid, max_iter = 0)
    Condition
      Error in `gtm_model()`:
      ! `max_iter` must be a positive integer
      x `max_iter` is 0.
    Code
      gtm_model(grid, tol = NA)
    Condition
      Error in `gtm_model()`:
      ! `tol` must be a non-negative number
      x `tol` is NA.
    Code
      gtm_model(grid, init = matrix(0, 3, 4))
    Condition
      Error in `gtm_model()`:
      ! `init` must have one row per unit of `grid`
      x `init` has 3 rows, expected 20.
    Code
      gtm_model(grid, scaling = "robust")
    Condition
      Error in `gtm_model()`:
      ! `scaling` must be one of "none", "centre", or "unit_variance", not "robust".
    Code
      gtm_model(grid, dimension = 0)
    Condition
      Error in `gtm_model()`:
      ! `dimension` must be a positive integer
      x `dimension` is 0.
    Code
      update(model, 2)
    Condition
      Error in `update()`:
      ! The arguments to change must be named
      i For instance, `update(model, width = 2)`.
    Code
      update(model, radius = 2)
    Condition
      Error in `update()`:
      ! The arguments to change must be arguments of `gtm_model()`
      x Unknown argument: `radius`.
    Code
      fit(model, data, keep_data = "yes")
    Condition
      Error in `fit()`:
      ! `keep_data` must be `TRUE` or `FALSE`
      x `keep_data` is "yes".
    Code
      fit(model, table(iris$Species, iris$Sepal.Length > 5.8))
    Condition
      Error in `fit()`:
      ! The GTM is implemented for vector data, their principal coordinates, dissimilarities, kernels and their Nyström approximations
      x `data` holds a contingency table.
      i Fit a self-organising map with `som_model()`.
    Code
      fit(update(model, dimension = 2), data)
    Condition
      Error in `fit()`:
      ! `dimension` is for dissimilarities and kernels only
      i The dimension of vector data, or of their principal coordinates, is their number of columns.
    Code
      fit(update(model, scaling = "centre"), dist(data))
    Condition
      Error in `fit()`:
      ! Dissimilarities and kernels cannot be centred
      x `data` holds dissimilarities, whose embedding is always centred.
      i Use `scaling = "none"` or `scaling = "unit_variance"` in `gtm_model()`.
    Code
      fit(model, data, weights = -1)
    Condition
      Error in `fit()`:
      ! `weights` must be a vector of finite non-negative numbers
      x `weights` contains missing, infinite or negative values.
    Code
      responsibilities(fit(som_model(grid), data))
    Condition
      Error in `responsibilities()`:
      ! `object` must be a fitted GTM
      x `object` is a <som_numeric> object.
      i Fit a GTM with `fit(gtm_model(...), data)`.
    Code
      logLik(map, new_data = data[, 1:2])
    Condition
      Error in `logLik()`:
      ! `new_data` must have one column per variable of the map
      x `new_data` has 2 columns, expected 4.

