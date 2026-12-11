.onLoad <- function(libname, pkgname) {
  if (tidyclust_installed()) {
    register_som_clust()
  }
}

#' Whether tidyclust is installed
#'
#' Checks the library paths without loading tidyclust, which `.onLoad()`
#' must not do.
#'
#' @returns `TRUE` or `FALSE`.
#' @noRd
tidyclust_installed <- function() {
  nzchar(system.file(package = "tidyclust"))
}
