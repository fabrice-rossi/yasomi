#' Radii of the power annealing schedule
#'
#' @param min,max the final and initial radii.
#' @param steps the number of radii.
#' @returns The radii, decreasing geometrically from `max - 1` to `min` (see
#'   the section "Annealing and radii" of `som_model()`).
#' @noRd
radius.exp <- function(min,max,steps) {
    max*((min+1)/max)^(seq(0,1,length.out=steps))-1
}

#' Radii of the linear annealing schedule
#'
#' @inheritParams radius.exp
#' @returns The radii, evenly spaced from `max` to `min`.
#' @noRd
radius.lin <- function(min,max,steps) {
    seq(max,min,length.out=steps)
}
