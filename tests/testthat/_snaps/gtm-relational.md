# the fit warns that the mapping collapsed (#157)

    Code
      invisible(fit(gtm_model(som_grid(4, 3)), cbind(c(-1, 1), c(1, -1)) * 1e+05))
    Condition
      Warning in `fit()`:
      The fitted mapping is nearly constant
      x Its prototypes lie within <spread> standard deviations of the noise of their mean.
      i The prior of the mapping may be too strong for the scale of the data: scale them (`scaling = "unit_variance"`) or lower `regularisation` in `gtm_model()`.

# relational and kernel GTMs are described (#157)

    Code
      relational
    Output
      
      -- Generative topographic mapping --
      
      * Grid: rectangular grid of 6 x 5 units, diameter 7.81.
      * Data: dissimilarities, embedded in 4 dimensions.
      * Basis: 4 Gaussian functions and a constant, on a rectangular grid of 2 x 2
      units, diameter 2.828, standard deviation 4.5 (width 1).
      * Regularisation: 0.001.
      * Scaling: dissimilarities divided by 2 (unit mean variance along the axes of
      the embedding).
      * Training: EM algorithm, 33 iterations, converged.
      * Variance of the Gaussians: 0.2207.
    Code
      kernel_map
    Output
      
      -- Generative topographic mapping --
      
      * Grid: rectangular grid of 6 x 5 units, diameter 7.81.
      * Data: a kernel matrix, embedded in 3 dimensions.
      * Basis: 4 Gaussian functions and a constant, on a rectangular grid of 2 x 2
      units, diameter 2.828, standard deviation 4.5 (width 1).
      * Regularisation: 0.001.
      * Scaling: kernel divided by 5.306 (unit mean variance along the axes of the
      embedding).
      * Training: EM algorithm, 74 iterations, converged.
      * Variance of the Gaussians: 0.2785.
    Code
      summary(relational)
    Output
      
      -- Generative topographic mapping --
      
      * Log-likelihood: -283.098, AIC 608.197, BIC 648.349.
      * Quantisation error: 0.801664.
      * 50 observations, 13 empty units.
      * Grid: rectangular grid of 6 x 5 units, diameter 7.81.
      * Data: dissimilarities, embedded in 4 dimensions.
      * Basis: 4 Gaussian functions and a constant, on a rectangular grid of 2 x 2
      units, diameter 2.828, standard deviation 4.5 (width 1).
      * Regularisation: 0.001.
      * Scaling: dissimilarities divided by 2 (unit mean variance along the axes of
      the embedding).
      * Training: EM algorithm, 33 iterations, converged.
      * Variance of the Gaussians: 0.2207.
    Code
      update(model, dimension = 3)
    Output
      
      -- Generative topographic mapping specification --
      
      * Grid: rectangular grid of 6 x 5 units, diameter 7.81.
      * Dimension of dissimilarities and kernels: 3.
      * Basis: 4 Gaussian functions and a constant, on a rectangular grid of 2 x 2
      units, diameter 2.828, standard deviation 4.5 (width 1).
      * Regularisation: 0.001.
      * Scaling: centred variables of unit variance.
      * Training: EM algorithm, at most 500 iterations, tolerance 1e-04.
      * Initialisation: principal component analysis.

