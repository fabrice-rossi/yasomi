#' Radii of the power annealing schedule
#'
#' @param min,max the final and initial radii.
#' @param steps the number of radii.
#' @returns The radii, decreasing geometrically from `max - 1` to `min` (see
#'   the section "Annealing and radii" of `batchsom()`).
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

#' Training parameters of a self-organising map
#'
#' Checks the training parameters of `batchsom()` and gives them their
#' default values (see `batchsom()`).
#'
#' @inheritParams batchsom
#' @param ... not used.
#' @param error_call the environment of the call reported in the error
#'   messages (the `batchsom()` method).
#' @returns A list with components `mode`, `radii` (the radii of the
#'   annealing schedule, computed by `radius.exp()` or `radius.lin()`),
#'   `max.iter`, `kernel`, `normalised`, `assignment` and `cut`.
#' @noRd
#' @export
batchsom_control.default <- function(data,somgrid,
                                     mode = c("continuous","stepwise"),
                                     min.radius, max.radius, steps,
                                     decrease = c("power", "linear"), max.iter,
                                     kernel = c("gaussian", "linear", "zeroone"),
                                     normalised,
                                     assignment = c("single", "heskes"),
                                     cut = 1e-07,...,
                                     error_call = rlang::caller_env())
{
    mode <- match.arg(mode,c("continuous","stepwise"))
    decrease <- match.arg(decrease,c("power","linear"))
    kernel <- match.arg(kernel,c("gaussian","linear","zeroone"))
    assignment <- match.arg(assignment,c("single", "heskes"))
    if(missing(max.radius)) {
        max.radius <- 2/3*somgrid$diam+1
    }
    if(missing(min.radius)) {
        min.radius <- 0
    }
    check_number(min.radius, call = error_call)
    check_number(max.radius, positive = TRUE, call = error_call)
    if(max.radius<=min.radius) {
        cli::cli_abort(
            c("{.arg max.radius} must be larger than {.arg min.radius}",
              "x" = "{.arg max.radius} is {.val {max.radius}} and
                {.arg min.radius} is {.val {min.radius}}."),
            call = error_call)
    }
    if(missing(steps)) {
        steps <- switch(mode,
                        "stepwise"=max(2,ceiling(2*max.radius)),
                        "continuous"=max(20,ceiling(5*max.radius)))
    }
    check_count(steps, call = error_call)
    if(missing(max.iter)) {
        max.iter <- switch(mode,
                           "stepwise"=75,
                           "continuous"=1)
    }
    check_count(max.iter, call = error_call)
    if(missing(normalised)) {
        normalised <- assignment=="heskes"
    }
    check_flag(normalised, call = error_call)
    check_number(cut, call = error_call)
    radii <- switch(decrease,
                    "linear"=radius.lin(min.radius,max.radius,steps),
                    "power"=radius.exp(min.radius,max.radius,steps))
    list(mode=mode,radii=radii,max.iter=max.iter,kernel=kernel,
         normalised=normalised,assignment=assignment,
         cut=cut)
}
