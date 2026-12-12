# the median SOM accepts non Euclidean dissimilarities

    Code
      print(cities)
    Output
      
      -- Relational self-organising map (dissimilarity data) --
      
      * Grid: rectangular grid of 3 x 2 units, diameter 3.606.
      * Training: median algorithm, continuous annealing with 20 radii from 2.404
      down to 0.
      * Neighbourhood: gaussian kernel, not normalised, single assignment rule.

# the median algorithm is described and checked

    Code
      som_median()
    Output
      Median algorithm, continuous annealing (one epoch per radius).
    Code
      som_median("stepwise", max_iter = 10)
    Output
      Median algorithm, stepwise annealing (at most 10 epochs per radius).
    Code
      som_model(som_grid(3, 2), algorithm = som_median())
    Output
      
      -- Self-organising map specification --
      
      * Grid: rectangular grid of 3 x 2 units, diameter 3.606.
      * Training: median algorithm, continuous annealing with 20 radii from 2.404
      down to 0.
      * Neighbourhood: gaussian kernel, not normalised, single assignment rule.
      * Initialisation: principal component analysis.

---

    Code
      fit(model, iris[1:4])
    Condition
      Error in `fit()`:
      ! The median algorithm needs dissimilarities
      x The data are vector data.
      i Give a <dist> object, such as `dist(data)`.

---

    Code
      fit(model, as_kernel_matrix(dist(iris[1:10, 1:4])))
    Condition
      Error in `fit()`:
      ! The median algorithm needs dissimilarities
      x The data are a kernel matrix.
      i Give a <dist> object, such as `dist(data)`.

---

    Code
      som_median(max_iter = 0)
    Condition
      Error in `som_median()`:
      ! `max_iter` must be a positive integer
      x `max_iter` is 0.

