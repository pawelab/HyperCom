// r_core.h: R's side of the shared C++ core (src/core, vendored from hypercom-core): the interrupt check the core's threads ask, the
// core's errors turned into R's, and R's vectors as the grid kernels' arguments
#ifndef HYPERCOM_R_CORE_H
#define HYPERCOM_R_CORE_H

#include <Rcpp.h>
#include <exception>
#include "core/grid_args.h"
#include "core/threads.h"

// What both grid kernels read (core/grid_args.h): A = F[cell, ligand genes], B = F[receptor genes, cell], the sample of each cell, and
// each grid's column of A and row of B
inline hc::GridArgs grid_args(const Rcpp::NumericMatrix &A, const Rcpp::NumericMatrix &B, const Rcpp::IntegerVector &sample,
                              const Rcpp::IntegerVector &lig, const Rcpp::IntegerVector &rec){
  return {REAL(A), (size_t) A.nrow(), (size_t) A.ncol(), REAL(B), (size_t) B.nrow(), (size_t) B.ncol(), INTEGER(sample),
          (size_t) sample.size(), INTEGER(lig), INTEGER(rec), (size_t) lig.size(), (size_t) rec.size()};
}

// Whether the user has interrupted R; main thread only. R_CheckUserInterrupt longjmps on an interrupt, so Rcpp runs it inside
// R_ToplevelExec, which turns the jump into an exception here
inline bool r_interrupted(){
  try {
    Rcpp::checkUserInterrupt();
  } catch(Rcpp::internal::InterruptedException &){
    return true;
  }
  return false;
}

// fn() with the core's errors as R errors of the same text, and its Interrupted as R's own interrupt (Rcpp's export wrapper signals
// it again); Rcpp's own exceptions pass through
template <class Fn> auto r_call(Fn fn) -> decltype(fn()){
  try {
    return fn();
  } catch(const hc::Interrupted &){
    throw Rcpp::internal::InterruptedException();
  } catch(const Rcpp::exception &){
    throw;
  } catch(const std::exception &e){
    Rcpp::stop(e.what());
  }
}

#endif
