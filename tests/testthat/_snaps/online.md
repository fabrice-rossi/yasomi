# the online relational SOM keeps its history

    Code
      fit(update(model, assignment = "heskes"), stats::dist(d$X))
    Condition
      Error in `fit()`:
      ! The "heskes" assignment rule is not implemented for dissimilarity data
      i Use `assignment = "single"`.

# som_online() checks its arguments and is described

    Code
      som_online()
    Output
      Online algorithm, default number of presentations, learning rate 0.3 with
      inverse decay.

---

    Code
      som_online(iterations = 1000, learning_rate = 0.5)
    Output
      Online algorithm, 1,000 presentations, learning rate 0.5 with inverse decay.

---

    Code
      som_online(learning_rate = 2)
    Condition
      Error in `som_online()`:
      ! `learning_rate` must be at most 1
      x `learning_rate` is 2.

---

    Code
      som_online(iterations = 0)
    Condition
      Error in `som_online()`:
      ! `iterations` must be a positive integer
      x `iterations` is 0.

---

    Code
      som_online(half_life = -1)
    Condition
      Error in `som_online()`:
      ! `half_life` must be a positive number
      x `half_life` is -1.

---

    Code
      som_online(decay = "exponential")
    Condition
      Error in `som_online()`:
      ! `decay` must be one of "inverse" or "linear", not "exponential".

---

    Code
      print(model)
    Output
      
      -- Self-organising map specification --
      
      * Grid: rectangular grid of 5 x 4 units, diameter 6.403.
      * Training: online algorithm with 27 radii from 4.269 down to 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.
      * Initialisation: principal component analysis.

---

    Code
      map <- fit(update(model, steps = 3), d$X, verbose = TRUE)
    Message
      i Online training, 10,000 presentations, over 3 radii, gaussian (normalised) neighbourhood, single assignment rule.
      * Radius 4.269: error 0.925765
      * Radius 1.295: error 0.315161
      * Radius 0: error 0.132738
      v Final quantisation error: 0.132738.

---

    Code
      print(map)
    Output
      
      -- Self-organising map --
      
      * Grid: rectangular grid of 5 x 4 units, diameter 6.403.
      * Training: online algorithm with radii 4.269, 1.295, and 0.
      * Neighbourhood: gaussian kernel, normalised, single assignment rule.

