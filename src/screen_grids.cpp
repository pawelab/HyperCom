// screen_grids.cpp: R's exports of the grid screening kernel, bounds of the sender and receiver scores of cell x cell grids without
// ranking them, for the background pairs of prioritize_lr's p-values (R/screen.R). The kernel is the shared core's (core/screen.h,
// from hypercom-core, which describes it); this file passes R's vectors to it, allocates the results, keeps the bucket ids across
// calls (keep_ids, freed by screen_release_cpp) and turns its errors into R's.
#include <Rcpp.h>
#include "core/screen.h"
#include "r_alloc.h"
#include "r_core.h"

namespace {

hc::ScreenIds kept_ids;                 // bucket ids kept across calls (keep_ids), freed by screen_release_cpp

hc::GridArgs grid_args(const Rcpp::NumericMatrix &A, const Rcpp::NumericMatrix &B, const Rcpp::IntegerVector &sample,
                       const Rcpp::IntegerVector &lig, const Rcpp::IntegerVector &rec){
  return {REAL(A), (size_t) A.nrow(), (size_t) A.ncol(), REAL(B), (size_t) B.nrow(), (size_t) B.ncol(), INTEGER(sample),
          (size_t) sample.size(), INTEGER(lig), INTEGER(rec), (size_t) lig.size(), (size_t) rec.size()};
}

// The four bound matrices of the checked grids, sender_lo, sender_hi, receiver_lo, receiver_hi
Rcpp::List run_screen(const hc::GridScreen &gs, size_t G, int threads, double id_budget, bool keep_ids){
  const size_t n = gs.cells();
  Rcpp::NumericMatrix slo = alloc_numeric_matrix(n, G, false), shi = alloc_numeric_matrix(n, G, false),
    rlo = alloc_numeric_matrix(n, G, false), rhi = alloc_numeric_matrix(n, G, false);
  r_call([&]{ gs.run(threads, id_budget, keep_ids ? &kept_ids : nullptr, REAL(slo), REAL(shi), REAL(rlo), REAL(rhi), r_interrupted); });

  return Rcpp::List::create(Rcpp::Named("sender_lo") = slo, Rcpp::Named("sender_hi") = shi, Rcpp::Named("receiver_lo") = rlo,
                            Rcpp::Named("receiver_hi") = rhi);
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List screen_blocks_cpp(Rcpp::NumericVector blocks, Rcpp::NumericMatrix A, Rcpp::NumericMatrix B, Rcpp::IntegerVector sample,
                             Rcpp::IntegerVector lig, Rcpp::IntegerVector rec, int threads, double id_budget, bool keep_ids=false){
  const hc::GridScreen gs = r_call([&]{ return hc::GridScreen(grid_args(A, B, sample, lig, rec), REAL(blocks), blocks.size()); });

  return run_screen(gs, lig.size(), threads, id_budget, keep_ids);
}

// Memory mode: screen_blocks_cpp on the keys of core/f2.h, from Λ's tiles (bytes, base, toff as influence_lambda_cpp returns them, made
// at p fractional bits), D the adjacency's row sums of the cells in the order of sample; A and B positive and finite (else R screens
// the blocks). Bounds of the memory-mode scores; ids kept as screen_blocks_cpp keeps them, in the same buffers
// [[Rcpp::export]]
Rcpp::List screen_lambda_cpp(Rcpp::RawVector bytes, Rcpp::NumericVector base, Rcpp::NumericVector toff, Rcpp::NumericVector D,
                             Rcpp::NumericMatrix A, Rcpp::NumericMatrix B, Rcpp::IntegerVector sample, Rcpp::IntegerVector lig,
                             Rcpp::IntegerVector rec, int threads, double id_budget, bool keep_ids, int p){
  const hc::GridScreen gs = r_call([&]{
    return hc::GridScreen(grid_args(A, B, sample, lig, rec), reinterpret_cast<const char *>(RAW(bytes)), bytes.size(), REAL(base),
                          base.size(), REAL(toff), toff.size(), REAL(D), D.size(), p);
  });

  return run_screen(gs, lig.size(), threads, id_budget, keep_ids);
}

// Free the bucket ids that screen_blocks_cpp and screen_lambda_cpp kept (keep_ids)
// [[Rcpp::export]]
void screen_release_cpp(){
  kept_ids.release();
}
