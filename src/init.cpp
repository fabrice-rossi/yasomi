#include <Rcpp.h>
#include <R_ext/Rdynload.h>

// Called by R_init_yasomi() (RcppExports.cpp) after the registration of
// the routines: they can then be called only through their registered
// symbols (`.Call(`_yasomi_cpp_...`, ...)`, as RcppExports.R does), never
// by their names as strings. R CMD check of R-devel asks for it since
// December 2026 ("Please ensure forceSymbols = TRUE in dynlib").
// [[Rcpp::init]]
void yasomi_force_symbols(DllInfo* dll) {
  R_forceSymbols(dll, TRUE);
}
