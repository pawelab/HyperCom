// memory.cpp: physical memory for prioritize_lr's memory budget (core/platform_impl.h asks the system, in priority.cpp)
#include <Rcpp.h>
#include "core/platform.h"

// Bytes of physical memory, NA when the system does not tell
// [[Rcpp::export(rng = false)]]
double physical_memory_cpp(){
  const double bytes = hc::physical_memory_bytes();

  return bytes > 0 ? bytes : NA_REAL;
}
