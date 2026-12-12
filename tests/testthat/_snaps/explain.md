# super-clusters and categorical variables are described (#66)

    Code
      describe_units(relational)
    Condition
      Error in `describe_units()`:
      ! `data` must be given for this map
      x The training variables describe maps of vector data only.
      i Give variables with one row per training observation.

---

    Code
      describe_units(d$map, iris[1:10, ])
    Condition
      Error in `describe_units()`:
      ! `data` must have one row per training observation
      x It has 10 rows, expected 150.

---

    Code
      describe_units(d$map, clusters = 1:3)
    Condition
      Error in `describe_units()`:
      ! `clusters` must give the cluster of each unit of the map
      x It gives 3 clusters, expected 12.

# the descriptions are drawn (#66)

    Code
      ggplot2::autoplot(stripped)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `object` must be a description given by `describe_units()`
      x It has lost the attributes of the description.

