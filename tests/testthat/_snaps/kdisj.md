# a survey is described by its disjunctive table (#180)

    Code
      table
    Output
      
      -- Disjunctive table --
      
      * 40 individuals, 4 variables, 13 levels.
      * Variables: size, colour, shape, and flag.

# disjunctive tables are checked (#180)

    Code
      disjunctive_table(as.matrix(survey))
    Condition
      Error in `disjunctive_table()`:
      ! `data` must be a data frame
      x `data` is a character matrix.

---

    Code
      disjunctive_table(mtcars[1:3])
    Condition
      Error in `disjunctive_table()`:
      ! The variables of a disjunctive table must be factors
      x Variables mpg, cyl, and disp are not a factor, a character or a logical vector.
      i Cut numerical variables into classes first, e.g. with `cut()`.

---

    Code
      disjunctive_table(missing)
    Condition
      Error in `disjunctive_table()`:
      ! A disjunctive table must not contain missing values
      x Variable colour has missing values.
      i Every individual must have a level of every variable.

# maps of surveys have their own methods (#180)

    Code
      map
    Output
      
      -- Self-organising map of a disjunctive table (KDISJ) --
      
      * Grid: rectangular grid of 4 x 3 units, diameter 5.
      * Training: batch algorithm, continuous annealing with 22 radii from 3.333 down
      to 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.

# the settings KDISJ does not implement are refused (#180)

    Code
      fit(model, table, weights = rep(1, 53))
    Condition
      Error in `fit()`:
      ! The individuals and the levels of a disjunctive table have equal weights
      i Give no `weights`.

---

    Code
      fit(update(model, assignment = "heskes"), table)
    Condition
      Error in `fit()`:
      ! The "heskes" assignment rule is not implemented for disjunctive tables
      i Use `assignment = "single"`.

---

    Code
      fit(update(model, scaling = "centre"), table)
    Condition
      Error in `fit()`:
      ! Only vector data can be scaled
      x `scaling` is "centre", but the data are a disjunctive table.
      i Use `scaling = "none"`.

---

    Code
      fit(kmeans_model(2), table)
    Condition
      Error in `fit()`:
      ! The k-means cannot cluster a disjunctive table
      i Map its individuals and its levels with `som_model()` (KDISJ), or give the data frame of the factors, whose levels the k-means codes by their indicators.

# the deviations of the levels compare them with their units (#180)

    Code
      level_deviations(fit(som_model(som_grid(2, 2)), iris[1:4]))
    Condition
      Error in `level_deviations()`:
      ! `object` must be a map of a disjunctive table
      x `object` is a <som_numeric> object.
      i Fit the map to a `disjunctive_table()`.

