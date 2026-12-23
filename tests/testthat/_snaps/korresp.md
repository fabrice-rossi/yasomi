# maps of tables have their own methods (#17)

    Code
      map
    Output
      
      -- Self-organising map of a contingency table (KORRESP) --
      
      * Grid: rectangular grid of 4 x 3 units, diameter 5.
      * Training: batch algorithm, continuous annealing with 22 radii from 3.333 down
      to 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.

---

    Code
      predict(map, unclass(table))
    Condition
      Error in `predict()`:
      ! New data are not implemented for the maps of contingency tables
      i `augment()` gives the units of the rows and the columns of the table.

---

    Code
      quantisation_error(map, new_data = unclass(table))
    Condition
      Error in `quantisation_error()`:
      ! New data are not implemented for the maps of contingency tables
      i `augment()` gives the units of the rows and the columns of the table.

# contingency tables are checked (#17)

    Code
      fit(model, table, weights = rep(1, 13))
    Condition
      Error in `fit()`:
      ! The rows and the columns of a contingency table are weighted by their margins
      i Give no `weights`: the counts weight the table.

---

    Code
      fit(model, as.table(array(1:8, c(2, 2, 2))))
    Condition
      Error in `fit()`:
      ! A contingency table must have two dimensions
      x It has 3 dimensions.

---

    Code
      fit(model, negative)
    Condition
      Error in `fit()`:
      ! A contingency table must hold finite non-negative counts

---

    Code
      fit(model, empty)
    Condition
      Error in `fit()`:
      ! The rows and the columns of a contingency table must not be empty
      x 1 row and 0 columns have no count.

---

    Code
      fit(update(model, assignment = "heskes"), table)
    Condition
      Error in `fit()`:
      ! The "heskes" assignment rule is not implemented for contingency tables
      i Use `assignment = "single"`.

---

    Code
      fit(update(model, algorithm = som_median()), table)
    Condition
      Error in `fit()`:
      ! The median algorithm needs dissimilarities
      x The data are a contingency table.
      i Give a <dist> object, such as `dist(data)`.

---

    Code
      fit(update(model, algorithm = som_batch(robust = som_robust("huber"))), table)
    Condition
      Error in `fit()`:
      ! The robust updates are not implemented for contingency tables
      i Use `som_batch(robust = FALSE)`.

---

    Code
      fit(update(model, scaling = "centre"), table)
    Condition
      Error in `fit()`:
      ! Only vector data can be scaled
      x `scaling` is "centre", but the data are a contingency table.
      i Use `scaling = "none"`.

