// Allows .Call() to use the registered routines only through R objects, not
// through character strings (see "Registering native routines" in Writing R
// Extensions). The initialization function of the package in
// RcppExports.cpp calls this function.

#include <Rcpp.h>
#include <R_ext/Rdynload.h>

// [[Rcpp::init]]
void force_symbols(DllInfo *dll) {
  R_forceSymbols(dll, TRUE);
}
