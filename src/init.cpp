#include <R_ext/Rdynload.h>

// [[Rcpp::init]]
void bayesDP_init(DllInfo *dll) {
  R_forceSymbols(dll, TRUE);
}
