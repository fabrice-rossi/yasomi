# only vector data can be scaled

    Code
      fit(model, eurodist)
    Condition
      Error in `fit()`:
      ! Only vector data can be scaled
      x The specification scales the data, which are dissimilarities.
      i Use `scaling = "none"`, or normalise a kernel with `as_kernel_matrix(cosine = TRUE)`.

---

    Code
      som_reliability(model, as_kernel_matrix(eurodist), n_boot = 2)
    Condition
      Error in `som_reliability()`:
      ! Only vector data can be scaled
      x The specification scales the data, which are a kernel matrix.
      i Use `scaling = "none"`, or normalise a kernel with `as_kernel_matrix(cosine = TRUE)`.

---

    Code
      model
    Output
      
      -- Self-organising map specification --
      
      * Grid: rectangular grid of 3 x 2 units, diameter 3.606.
      * Training: batch algorithm, continuous annealing with 20 radii from 2.404 down
      to 0.
      * Neighbourhood: gaussian kernel, not normalised, single assignment rule.
      * Scaling: centred variables.
      * Initialisation: principal component analysis.

---

    Code
      som_model(som_grid(3, 2), scaling = "unit_variance")
    Output
      
      -- Self-organising map specification --
      
      * Grid: rectangular grid of 3 x 2 units, diameter 3.606.
      * Training: batch algorithm, continuous annealing with 20 radii from 2.404 down
      to 0.
      * Neighbourhood: gaussian kernel, not normalised, single assignment rule.
      * Scaling: centred variables of unit variance.
      * Initialisation: principal component analysis.

---

    Code
      som_model(som_grid(3, 2), scaling = "unknown")
    Condition
      Error in `som_model()`:
      ! `scaling` must be one of "none", "centre", or "unit_variance", not "unknown".

