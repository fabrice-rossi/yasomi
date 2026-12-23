# The batch algorithm with the adaptive weights of groups of variables or
# dissimilarities.
grouped_batch <- function(groups, ...) {
  som_batch(adaptive = som_adaptive(groups = groups), ...)
}
