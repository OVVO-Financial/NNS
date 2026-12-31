// example from: https://github.com/r-pkg-examples/rcpp-headers-src
// [[Rcpp::depends(RcppParallel)]]
#include <Rcpp.h>
#include <RcppParallel.h>

// Load directory header files
#include "partial_moments_rcpp.h"

// Called at the end of R_init_NNS, after the routines are registered. Allows
// .Call() only through the registered symbol objects, not character strings.
// Kept here because compileAttributes() rewrites R_init_NNS in RcppExports.cpp.
// [[Rcpp::init]]
void nns_force_symbols(DllInfo *dll) {
  R_forceSymbols(dll, TRUE);
}
