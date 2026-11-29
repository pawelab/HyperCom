// r_core.h: R's side of the shared C++ core (src/core, vendored from hypercom-core): the interrupt check the core's threads ask, and
// the core's errors turned into R's
#ifndef HYPERCOM_R_CORE_H
#define HYPERCOM_R_CORE_H

#include <Rcpp.h>
#include <exception>
#include "core/threads.h"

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
