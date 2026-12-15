# with_projection() changes the map of a sphere (#93)

    Code
      som_sphere(2, projection = "mollweide")
    Condition
      Error in `som_sphere()`:
      ! `projection` must be "equal_earth" or a PROJ string
      x `projection` is "mollweide".
      i A PROJ string starts with "+proj=", such as "+proj=moll".
    Code
      som_sphere(2, projection = 1)
    Condition
      Error in `som_sphere()`:
      ! `projection` must be "equal_earth" or a PROJ string
      x `projection` is a number.
      i A PROJ string starts with "+proj=", such as "+proj=moll".
    Code
      som_sphere(2, projection = "+proj=moll +lon_0=90")
    Condition
      Error in `som_sphere()`:
      ! `projection` must not give a central meridian
      x `projection` contains "+lon_0".
      i Give the centre of the map with `centre`.
    Code
      som_sphere(2, centre = c(0, 100))
    Condition
      Error in `som_sphere()`:
      ! The latitude of `centre` must be between -90 and 90
      x It is 100.
    Code
      with_projection(map, centre = 1)
    Condition
      Error in `with_projection()`:
      ! `centre` must be a longitude and a latitude, in degrees
      x `centre` is a number.
      i Give two finite numbers.

# a sphere is described (#93)

    Code
      som_sphere(1)
    Output
      Prior structure for a self-organising map: geodesic sphere of 12 units (1
      subdivision), diameter 2.838.
    Code
      som_sphere(3)
    Output
      Prior structure for a self-organising map: geodesic sphere of 92 units (3
      subdivisions), diameter 7.895.

