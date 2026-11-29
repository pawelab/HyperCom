// score_grids.cpp: R's exports of the grid scoring kernel, sender and receiver scores of cell x cell grids within one ulp of those of
// HyperCom 0.0.0.9000. The kernel is the shared core's (core/score.h, from hypercom-core, which describes it); this file passes R's
// vectors to it, allocates the results and turns its errors into R's.
#include <Rcpp.h>
#include "core/score.h"
#include "r_alloc.h"
#include "r_core.h"

namespace {

hc::GridArgs grid_args(const Rcpp::NumericMatrix &A, const Rcpp::NumericMatrix &B, const Rcpp::IntegerVector &sample,
                       const Rcpp::IntegerVector &lig, const Rcpp::IntegerVector &rec){
  return {REAL(A), (size_t) A.nrow(), (size_t) A.ncol(), REAL(B), (size_t) B.nrow(), (size_t) B.ncol(), INTEGER(sample),
          (size_t) sample.size(), INTEGER(lig), INTEGER(rec), (size_t) lig.size(), (size_t) rec.size()};
}

// The scores of the checked grids, cell x pair
Rcpp::List run_score(const hc::GridScore &gs, size_t G, int threads){
  Rcpp::NumericMatrix sender = alloc_numeric_matrix(gs.cells(), G), receiver = alloc_numeric_matrix(gs.cells(), G);
  r_call([&]{ gs.run(threads, REAL(sender), REAL(receiver), r_interrupted); });

  return Rcpp::List::create(Rcpp::Named("sender") = sender, Rcpp::Named("receiver") = receiver);
}

}  // namespace

// The exact kernel on the within-sample blocks of F (influence_blocks_cpp or dense_blocks_cpp), A = F[cell, ligand genes] and
// B = F[receptor genes, cell]; lig and rec: each grid's column of A and row of B, both -1 for the network grid. passes > 1 ranks a big
// grid on several threads in that many ranges of buckets (the multi-pass path memory mode takes; the same scores at any passes, which
// the tests check)
// [[Rcpp::export]]
Rcpp::List score_blocks_cpp(Rcpp::NumericVector blocks, Rcpp::NumericMatrix A, Rcpp::NumericMatrix B, Rcpp::IntegerVector sample,
                            Rcpp::IntegerVector lig, Rcpp::IntegerVector rec, int threads, int passes = 1){
  const hc::GridScore gs = r_call([&]{ return hc::GridScore(grid_args(A, B, sample, lig, rec), REAL(blocks), blocks.size(), passes); });

  return run_score(gs, lig.size(), threads);
}

// Memory mode: score_blocks_cpp ranking by the keys A + B' + Λ (core/f2.h). bytes, base, toff: Λ from influence_lambda_cpp for the
// same cells and samples at the same p; D: the adjacency's row sums of the cells, in the order of sample; A and B as score_blocks_cpp's,
// every entry positive and finite (their logs are taken)
// [[Rcpp::export]]
Rcpp::List score_lambda_cpp(Rcpp::RawVector bytes, Rcpp::NumericVector base, Rcpp::NumericVector toff, Rcpp::NumericVector D,
                            Rcpp::NumericMatrix A, Rcpp::NumericMatrix B, Rcpp::IntegerVector sample, Rcpp::IntegerVector lig,
                            Rcpp::IntegerVector rec, int threads, int p, int passes){
  const hc::GridScore gs = r_call([&]{
    return hc::GridScore(grid_args(A, B, sample, lig, rec), reinterpret_cast<const char *>(RAW(bytes)), bytes.size(), REAL(base),
                         base.size(), REAL(toff), toff.size(), REAL(D), D.size(), p, passes);
  });

  return run_score(gs, lig.size(), threads);
}

// The kernel constants R's memory estimates and batch sizes use, so R reads them here instead of keeping copies: cache.budget (bytes
// of team buffers in flight at once), grid.entry.bytes (team buffer bytes per within-sample entry), pass.slack.div and pass.slack.max
// (passes > 1: a pass's key pool holds cap / passes entries plus cap / (passes x pass.slack.div), at most pass.slack.max, 6 B each),
// key.bits (memory mode: fractional bits of the keys at which R makes Λ)
// [[Rcpp::export]]
Rcpp::List kernel_constants_cpp(){
  const hc::KernelConstants k = hc::kernel_constants();

  return Rcpp::List::create(Rcpp::Named("cache.budget") = k.cache_budget, Rcpp::Named("grid.entry.bytes") = k.grid_entry_bytes,
                            Rcpp::Named("pass.slack.div") = k.pass_slack_div, Rcpp::Named("pass.slack.max") = k.pass_slack_max,
                            Rcpp::Named("key.bits") = k.key_bits);
}
