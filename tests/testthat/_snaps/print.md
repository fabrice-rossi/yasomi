# print() and summary() describe a fitted map: numeric

    Code
      print(fit)
    Output
      
      -- Self-organising map --
      
      * Grid: hexagonal grid of 4 x 3 units, diameter 3.464.
      * Training: batch algorithm, stepwise annealing with 7 radii from 2.309 down to
      0.
      * Neighbourhood: gaussian kernel, not normalised, single assignment rule.

---

    Code
      summary(fit)
    Output
      
      -- Self-organising map --
      
      * Quantisation error: 0.306338.
      * 50 observations, 2 empty units.
      * Grid: hexagonal grid of 4 x 3 units, diameter 3.464.
      * Training: batch algorithm, stepwise annealing with radii 2.309, 1.711, 1.221,
      0.8192, 0.4902, 0.2207, and 0.
      * Neighbourhood: gaussian kernel, not normalised, single assignment rule.

# print() and summary() describe a fitted map: relational

    Code
      print(fit)
    Output
      
      -- Relational self-organising map (dissimilarity data) --
      
      * Grid: hexagonal grid of 4 x 3 units, diameter 3.464.
      * Training: batch algorithm, stepwise annealing with 7 radii from 2.309 down to
      0.
      * Neighbourhood: gaussian kernel, not normalised, single assignment rule.

---

    Code
      summary(fit)
    Output
      
      -- Relational self-organising map (dissimilarity data) --
      
      * Quantisation error: 0.306338.
      * 50 observations, 2 empty units.
      * Grid: hexagonal grid of 4 x 3 units, diameter 3.464.
      * Training: batch algorithm, stepwise annealing with radii 2.309, 1.711, 1.221,
      0.8192, 0.4902, 0.2207, and 0.
      * Neighbourhood: gaussian kernel, not normalised, single assignment rule.

# print() and summary() describe a fitted map: kernel

    Code
      print(fit)
    Output
      
      -- Kernel self-organising map --
      
      * Grid: hexagonal grid of 4 x 3 units, diameter 3.464.
      * Training: batch algorithm, stepwise annealing with 7 radii from 2.309 down to
      0.
      * Neighbourhood: gaussian kernel, not normalised, single assignment rule.

---

    Code
      summary(fit)
    Output
      
      -- Kernel self-organising map --
      
      * Quantisation error: 0.306338.
      * 50 observations, 2 empty units.
      * Grid: hexagonal grid of 4 x 3 units, diameter 3.464.
      * Training: batch algorithm, stepwise annealing with radii 2.309, 1.711, 1.221,
      0.8192, 0.4902, 0.2207, and 0.
      * Neighbourhood: gaussian kernel, not normalised, single assignment rule.

# print() describes a k-means specification and fit

    Code
      print(model)
    Output
      
      -- Batch k-means specification --
      
      * 3 clusters, at most 75 iterations.
      * Initialisation: given prototypes.

---

    Code
      print(kmeans_model(4, algorithm = som_batch(max_iter = 10)))
    Output
      
      -- Batch k-means specification --
      
      * 4 clusters, at most 10 iterations.
      * Initialisation: random (kmeans++), best of 10 starts.

---

    Code
      print(km)
    Output
      
      -- Batch k-means clustering --
      
      * 3 clusters of 50 observations.
      * Quantisation error: 0.922691, after 2 iterations.

---

    Code
      print(kkm)
    Output
      
      -- Kernel batch k-means clustering --
      
      * 3 clusters of 50 observations.
      * Quantisation error: 0.922691, after 2 iterations.

