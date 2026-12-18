# prototype_images() gives the pixels of the prototypes

    Code
      print(images)
    Output
      
      -- Prototypes of a self-organising map as images --
      
      * 6 units, images of 3 x 2 pixels.
      * Grid: rectangular grid of 3 x 2 units, diameter 3.606.

# prototype_images() and its display check their arguments

    Code
      prototype_images(list(), 3)
    Condition
      Error in `prototype_images()`:
      ! `x` must be a fitted map
      x `x` is an empty list.
      i Fit a map with `fit()`.
    Code
      prototype_images(map, 0)
    Condition
      Error in `prototype_images()`:
      ! `width` must be a positive integer
      x `width` is 0.
    Code
      prototype_images(map, 3, 2, byrow = NA)
    Condition
      Error in `prototype_images()`:
      ! `byrow` must be `TRUE` or `FALSE`
      x `byrow` is NA.
    Code
      prototype_images(map, 3)
    Condition
      Error in `prototype_images()`:
      ! `x$prototypes` must have one column per pixel (3 x 3)
      x `x$prototypes` has 6 columns, expected 9.
    Code
      prototype_images(sphere, 1, 3)
    Condition
      Error in `prototype_images()`:
      ! The prototypes of a map on a sphere cannot be drawn as images
      i The images are laid out on a flat grid.
    Code
      prototype_images(relational, 2)
    Condition
      Error in `prototype_images()`:
      ! The prototypes of a map of dissimilarities are not images
      i Give `rebuild`, a function that turns them into pixels, such as `function(p) p %*% pixels`.
    Code
      prototype_images(map, 3, 2, rebuild = "pixels")
    Condition
      Error in `prototype_images()`:
      ! `rebuild` must be a function
      x `rebuild` is a string.
    Code
      prototype_images(map, 3, 2, rebuild = function(p) "pixels")
    Condition
      Error in `prototype_images()`:
      ! `rebuild` must return a numeric matrix
      x It returned a string.
    Code
      prototype_images(map, 3, 2, rebuild = function(p) p[-1, ])
    Condition
      Error in `prototype_images()`:
      ! `rebuild(x$prototypes)` must have one row per unit
      x `rebuild(x$prototypes)` has 5 rows, expected 6.
    Code
      prototype_images(map, 3, 2, rebuild = function(p) p[, -1])
    Condition
      Error in `prototype_images()`:
      ! `rebuild(x$prototypes)` must have one column per pixel (3 x 2)
      x `rebuild(x$prototypes)` has 5 columns, expected 6.

---

    Code
      ggplot2::autoplot(images, range = 1)
    Condition
      Error in `ggplot2::autoplot()`:
      ! `range` must be two different finite numbers
      x `range` is a number.
    Code
      ggplot2::autoplot(images, colours = "black")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `colours` must be two colours
      x `colours` has 1 element.
    Code
      ggplot2::autoplot(images, columns = "a")
    Condition
      Error in `ggplot2::autoplot()`:
      ! `columns` must be whole numbers
      x `columns` is a string.
    Code
      ggplot2::autoplot(images, columns = 5:6)
    Condition
      Error in `ggplot2::autoplot()`:
      ! The window holds no unit
      i The grid has 3 columns and 2 rows.
    Code
      ggplot2::fortify(images, rows = 3)
    Condition
      Error in `ggplot2::fortify()`:
      ! The window holds no unit
      i The grid has 3 columns and 2 rows.

