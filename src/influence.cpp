// influence.cpp: the influence matrix F = r (I - W)^-1 with W = (1 - r) A / rowSums(A), three ways
//
// lu (solve_influence_cpp): bit-identical to generate_infMat of the original HyperCom code, which forms W from the sparse
// adjacency, densifies it, forms M = I - W and calls solve(M), which solves M X = I with LAPACK's dgesv on a copy of M and a
// dense identity: four or five n x n matrices at once. Here M is written straight from the adjacency (a base matrix, or the
// slots of a dgCMatrix or dsCMatrix) and dgesv factors it in place into an identity that becomes the result: two n x n
// matrices. Same arithmetic element by element, the same dgesv call and the same singularity checks as R's solve.
//
// chol (solve_influence_chol_cpp): the earlier Cholesky variant (method="chol" of HyperCom 0.1.0) with its arithmetic, step by
// step. With D = diag(rowSums(A)) and s = D^-1/2, M = I - W is similar to the symmetric positive definite
// S = I - (1 - r) diag(s) A diag(s) (eigenvalues in [r, 2 - r]), so F = r D^-1/2 S^-1 D^1/2. S is written into one n x n
// matrix, inverted in place by LAPACK dpotrf + dpotri (upper triangle), mirrored and scaled: one n x n matrix, about 3/8 of
// the flops of lu. Not bit-identical to lu (~1e-15 relative). Inside woodbury (small data, at least as many hyperedges as nodes;
// core=true) S is inverted by the shared core instead (core/chol.h, no LAPACK), so that matrix is the Python package's to the bit.
//
// woodbury (influence_factors_cpp, then influence_block_cpp / influence_blocks_cpp, influence_lambda_cpp in memory mode): the factors
// H, Delta, Z of F = r Delta^-1 D + r (1 - r) Y Z, F never stored; any block made from them on demand. The shared core
// (core/influence.h and core/chol.h, from hypercom-core) does all of it, the inverse of the e x e hyperedge matrix included (no
// LAPACK), so the factors are the same to the bit on every computer and BLAS, at any thread count, and as the Python package's. Cost
// O(e^3 + n nnz(H)) for the factors instead of O(n^3). Not bit-identical to lu (~1e-15 relative).
//
// The grid kernels read the within-sample blocks of F (core/grid_common.h): influence_blocks_cpp makes them from the factors,
// dense_blocks_cpp copies them from a dense F.
//
// chol and woodbury stop as solve() does when the system is computationally singular (reciprocal condition number below the machine
// epsilon, or NaN; chol: LAPACK's dpocon estimate, woodbury: the exact one of core/chol.h), e.g. for r near 0.
//
// No contraction of a * b + c into one fused multiply-add: an FMA rounds once instead of twice, so F would differ in the last bits
// between CPUs that have one (arm64) and those whose default build does not use it (x86-64). Clang honours the standard pragma;
// GCC ignores it in C++ and contracts on arm64 (its default -ffp-contract=fast), so there F can differ in the last bits.
#ifdef __clang__
#pragma STDC FP_CONTRACT OFF
#endif

#define USE_FC_LEN_T
#include <Rcpp.h>
#include <R_ext/Lapack.h>
#include <algorithm>
#include <atomic>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include "core/influence.h"
#include "core/chol.h"
#include "r_alloc.h"
#include "r_core.h"

namespace {

const size_t SOLVE_TILE = 64;           // chol: tile edge of the loops over both triangles, so the mirrored entries stay in cache

// The calling thread's error for a reciprocal condition number below the machine epsilon, or NaN (a matrix with NaN), as solve()'s
void check_rcond(double rcond){
  if(!(rcond >= DBL_EPSILON)) Rcpp::stop("system is computationally singular: reciprocal condition number = %g", rcond);
}

// fn(i, j) for the entries i < j (i <= j with diagonal) of the upper triangle of an N x N matrix, tile by tile, so that the mirrored
// entries (j, i) of a tile stay in cache
template <class Fn> void upper_tiles(size_t N, bool diagonal, Fn fn){
  for(size_t jb = 0; jb < N; jb += SOLVE_TILE){
    for(size_t ib = 0; ib <= jb; ib += SOLVE_TILE){
      for(size_t j = jb; j < std::min(jb + SOLVE_TILE, N); ++j){
        for(size_t i = ib; i < std::min(ib + SOLVE_TILE, j + diagonal); ++i) fn(i, j);
      }
    }
  }
}

// order of a square adjacency given as a base matrix, dgCMatrix or dsCMatrix
int adjacency_order(SEXP adj){
  const bool dense = Rf_isMatrix(adj);
  if(!dense && !Rf_inherits(adj, "dgCMatrix") && !Rf_inherits(adj, "dsCMatrix")){
    Rcpp::stop("adj must be a base matrix, a dgCMatrix or a dsCMatrix");
  }
  int n = 0;
  if(dense){
    n = Rf_nrows(adj);
    if(Rf_ncols(adj) != n) Rcpp::stop("adj must be a square node x node matrix, not %d x %d", n, Rf_ncols(adj));
  } else {
    const Rcpp::IntegerVector dim = Rf_getAttrib(adj, Rf_install("Dim"));  // the Matrix slot, not R's dim (R_DimSymbol)
    n = dim[0];
    if(dim[1] != n) Rcpp::stop("adj must be a square node x node matrix, not %d x %d", n, dim[1]);
  }
  if(n == 0) Rcpp::stop("adj has no nodes");

  return n;
}

// The n x n adjacency as a dense matrix: a base matrix copied, a dgCMatrix written from its slots, a dsCMatrix (either
// triangle stored) into the upper triangle, and into the lower one too when mirror
Rcpp::NumericMatrix dense_adjacency(SEXP adj, int n, bool mirror){
  const size_t N = n;
  const bool dense = Rf_isMatrix(adj);
  Rcpp::NumericMatrix M = alloc_numeric_matrix(n, n, !dense);
  double *m = REAL(M);
  if(dense){
    const Rcpp::NumericVector a(adj);
    std::copy(a.begin(), a.end(), m);
  } else {
    const Rcpp::IntegerVector i = Rf_getAttrib(adj, Rf_install("i")), p = Rf_getAttrib(adj, Rf_install("p"));
    const Rcpp::NumericVector x = Rf_getAttrib(adj, Rf_install("x"));
    const bool sym = Rf_inherits(adj, "dsCMatrix");
    for(size_t j = 0; j < N; ++j){
      for(int k = p[j]; k < p[j + 1]; ++k){
        const size_t row = i[k];
        if(!sym){
          m[row + j * N] = x[k];
        } else {
          const size_t lo = std::min(row, j), hi = std::max(row, j);
          m[lo + hi * N] = x[k];
          if(mirror) m[hi + lo * N] = x[k];
        }
      }
    }
  }

  return M;
}

}

// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix solve_influence_cpp(SEXP adj, Rcpp::NumericVector rs, double r){
  int n = adjacency_order(adj);
  if(rs.size() != n) Rcpp::stop("influence matrix: one row sum per row");
  const size_t N = n;
  const double *rsp = REAL(rs);

  Rcpp::NumericMatrix M = dense_adjacency(adj, n, true);
  double *m = REAL(M);
  const double c = 1 - r;
  for(size_t j = 0; j < N; ++j){
    for(size_t i = 0; i < N; ++i){
      double w = m[i + j * N] / rsp[i];
      w = c * w;
      m[i + j * N] = (i == j ? 1.0 : 0.0) - w;
    }
  }

  const char one = '1';
  const double anorm = F77_CALL(dlange)(&one, &n, &n, m, &n, nullptr FCONE);
  Rcpp::NumericMatrix X = alloc_numeric_matrix(n, n);
  double *x = REAL(X);
  for(size_t k = 0; k < N; ++k) x[k * N + k] = 1.0;
  std::vector<int> ipiv(N), iwork(N);
  int info = 0;
  F77_CALL(dgesv)(&n, &n, m, &n, ipiv.data(), x, &n, &info);
  if(info < 0) Rcpp::stop("argument %d of Lapack routine %s had invalid value", -info, "dgesv");
  if(info > 0) Rcpp::stop("Lapack routine %s: system is exactly singular: U[%d,%d] = 0", "dgesv", info, info);
  double rcond = 0;
  std::vector<double> work(4 * N);
  F77_CALL(dgecon)(&one, &n, m, &n, &anorm, &rcond, work.data(), iwork.data(), &info FCONE);
  check_rcond(rcond);

  for(size_t k = 0; k < N * N; ++k) x[k] = r * x[k];

  return X;
}

// arg: the name of the method argument in messages ("method", or "infmat.method" through HyperCom)
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix solve_influence_chol_cpp(SEXP adj, Rcpp::NumericVector rs, double r, std::string arg = "method", bool core = false,
                                             int threads = 1){
  const bool sym = Rf_inherits(adj, "dsCMatrix");
  int n = adjacency_order(adj);
  if(rs.size() != n) Rcpp::stop("influence matrix: one row sum per row");
  const size_t N = n;

  Rcpp::NumericMatrix S = dense_adjacency(adj, n, false);
  double *m = REAL(S);
  if(!sym){
    upper_tiles(N, false, [&](size_t i, size_t j){
      if(!(m[i + j * N] == m[j + i * N])) Rcpp::stop("%s=\"chol\" needs a symmetric adjacency matrix: use %s=\"lu\"", arg, arg);
    });
  }

  std::vector<double> s(N), row(N), col(N);
  for(size_t i = 0; i < N; ++i){
    s[i] = 1 / std::sqrt(rs[i]);
    row[i] = r * s[i];
    col[i] = 1 / s[i];
  }
  const double alpha = -(1 - r);
  for(size_t j = 0; j < N; ++j){
    for(size_t i = 0; i <= j; ++i) m[i + j * N] = ((m[i + j * N] * s[i]) * s[j]) * alpha;
    m[j + j * N] = m[j + j * N] + 1.0;
  }

  if(core){
    for(size_t j = 0; j < N; ++j){
      for(size_t i = 0; i < j; ++i) m[j + i * N] = m[i + j * N];
    }
    const hc::SpdInverse inv = r_call([&]{ return hc::spd_inverse(m, N, threads, r_interrupted); });
    if(!inv.positive_definite){
      Rcpp::stop("the leading minor of order %d is not positive: the system is not positive definite; use %s=\"lu\"", (int) inv.column, arg);
    }
    check_rcond(inv.rcond);
  } else {
    const char uplo = 'U', one = '1';
    int info = 0;
    std::vector<double> work(3 * N);
    std::vector<int> iwork(N);
    const double anorm = F77_CALL(dlansy)(&one, &uplo, &n, m, &n, work.data() FCONE FCONE);
    F77_CALL(dpotrf)(&uplo, &n, m, &n, &info FCONE);
    if(info < 0) Rcpp::stop("argument %d of Lapack routine %s had invalid value", -info, "dpotrf");
    if(info > 0) Rcpp::stop("the leading minor of order %d is not positive: the system is not positive definite; use %s=\"lu\"", info, arg);
    double rcond = 0;
    F77_CALL(dpocon)(&uplo, &n, m, &n, &anorm, &rcond, work.data(), iwork.data(), &info FCONE);
    check_rcond(rcond);
    F77_CALL(dpotri)(&uplo, &n, m, &n, &info FCONE);
    if(info != 0) Rcpp::stop("Lapack routine %s failed with info %d", "dpotri", info);
  }

  upper_tiles(N, true, [&](size_t i, size_t j){
    const double u = m[i + j * N];
    m[i + j * N] = (u * row[i]) * col[j];
    if(i != j) m[j + i * N] = (u * row[j]) * col[i];
  });

  return S;
}

namespace {

// The incidence of H's slots (core/influence.h), with R's errors
hc::Incidence node_incidence(const Rcpp::IntegerVector &hp, const Rcpp::IntegerVector &hi, const Rcpp::NumericVector &hx, int n){
  return r_call([&]{ return hc::node_incidence(INTEGER(hp), hp.size(), INTEGER(hi), hi.size(), REAL(hx), hx.size(), n); });
}

// The factors' sizes, and the within-sample blocks of the cells as their nodes (what: the error's prefix)
std::vector<std::vector<int>> checked_blocks(const hc::Incidence &h, const Rcpp::NumericVector &rs, const Rcpp::NumericVector &delta,
                                             const Rcpp::NumericMatrix &Z, const Rcpp::IntegerVector &cell, const Rcpp::IntegerVector &sample,
                                             const char *what){
  return r_call([&]{
    hc::check_factors(h, rs.size(), delta.size(), Z.nrow(), Z.ncol());
    return hc::cell_blocks(INTEGER(cell), cell.size(), INTEGER(sample), sample.size(), h.N, what);
  });
}

}  // namespace

// [[Rcpp::export(rng = false)]]
Rcpp::List influence_factors_cpp(Rcpp::IntegerVector hp, Rcpp::IntegerVector hi, Rcpp::NumericVector hx, int n, Rcpp::NumericVector rs,
                                 double r, int threads, std::string arg = "method"){
  const hc::Incidence h = node_incidence(hp, hi, hx, n);
  const size_t N = h.N, E = h.E;

  // Delta = D + (1 - r) diag(H H') with D checked against the hyperedges; Y = H / Delta
  const std::vector<double> delta = r_call([&]{ return hc::woodbury_delta(h, REAL(rs), rs.size(), r); });
  const std::vector<double> ny = hc::scaled_incidence(h, delta.data());

  // C = I - (1 - r) H' Y, lower triangle by column, then C^-1 in place (core/chol.h)
  std::vector<double> C;
  try{
    C.assign(E * E, 0.0);
  } catch(std::bad_alloc &){
    Rcpp::stop("%s=\"woodbury\": not enough memory for the %d x %d hyperedge matrix (%.3g GB): close other programs to free memory, or "
               "run on a computer with more", arg, (int) E, (int) E, 8e-9 * E * E);
  }
  double *cm = C.data();
  r_call([&]{ hc::woodbury_c(h, INTEGER(hp), INTEGER(hi), REAL(hx), delta.data(), r, threads, cm, r_interrupted); });
  const hc::SpdInverse inv = r_call([&]{ return hc::spd_inverse(cm, E, threads, r_interrupted); });
  if(!inv.positive_definite){
    Rcpp::stop("%s=\"woodbury\": the hyperedge matrix is not positive definite (at column %d); use %s=\"lu\"", arg, (int) inv.column, arg);
  }
  check_rcond(inv.rcond);

  // Z = C^-1 Y' D, column j summed over the node's hyperedges in ascending order
  Rcpp::NumericMatrix Z = alloc_numeric_matrix(E, n);
  r_call([&]{ hc::woodbury_z(h, ny, cm, REAL(rs), threads, REAL(Z), r_interrupted); });

  Rcpp::NumericVector delta_out = alloc_vector<REALSXP>(N, false);
  std::copy(delta.begin(), delta.end(), delta_out.begin());

  return Rcpp::List::create(Rcpp::Named("Z") = Z, Rcpp::Named("delta") = delta_out);
}

// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix influence_block_cpp(Rcpp::IntegerVector hp, Rcpp::IntegerVector hi, Rcpp::NumericVector hx, int n, Rcpp::NumericVector rs,
                                        Rcpp::NumericVector delta, Rcpp::NumericMatrix Z, double r, Rcpp::IntegerVector rows,
                                        Rcpp::IntegerVector cols, int threads){
  const hc::Incidence h = node_incidence(hp, hi, hx, n);
  r_call([&]{
    hc::check_factors(h, rs.size(), delta.size(), Z.nrow(), Z.ncol());
    hc::check_nodes(INTEGER(rows), rows.size(), h.N);
    hc::check_nodes(INTEGER(cols), cols.size(), h.N);
  });
  const std::vector<double> ny = hc::scaled_incidence(h, REAL(delta));
  const size_t nr = rows.size(), nc = cols.size();

  Rcpp::NumericMatrix F = alloc_numeric_matrix(nr, nc, false);
  r_call([&]{
    hc::fill_block(h, ny, REAL(Z), REAL(rs), REAL(delta), r, INTEGER(rows), nr, INTEGER(cols), nc, REAL(F), nr, threads, r_interrupted);
  });

  return F;
}

// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector influence_blocks_cpp(Rcpp::IntegerVector hp, Rcpp::IntegerVector hi, Rcpp::NumericVector hx, int n, Rcpp::NumericVector rs,
                                         Rcpp::NumericVector delta, Rcpp::NumericMatrix Z, double r, Rcpp::IntegerVector cell,
                                         Rcpp::IntegerVector sample, int threads){
  const hc::Incidence h = node_incidence(hp, hi, hx, n);
  const std::vector<std::vector<int>> blocks = checked_blocks(h, rs, delta, Z, cell, sample, "influence blocks");
  const std::vector<double> ny = hc::scaled_incidence(h, REAL(delta));

  // each block column-major, one after the other
  Rcpp::NumericVector out = alloc_vector<REALSXP>((R_xlen_t) hc::blocks_total(blocks), false);
  r_call([&]{ hc::influence_blocks(h, ny, REAL(Z), REAL(rs), REAL(delta), r, blocks, threads, REAL(out), r_interrupted); });

  return out;
}

// influence_blocks_cpp for a dense influence matrix F: the blocks copied from it, without a temporary
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector dense_blocks_cpp(Rcpp::NumericMatrix F, Rcpp::IntegerVector cell, Rcpp::IntegerVector sample){
  const size_t N = F.nrow();
  if((size_t) F.ncol() != N) Rcpp::stop("dense blocks: the influence matrix must be square");
  const std::vector<std::vector<int>> blocks = r_call([&]{
    return hc::cell_blocks(INTEGER(cell), cell.size(), INTEGER(sample), sample.size(), N, "dense blocks");
  });

  Rcpp::NumericVector out = alloc_vector<REALSXP>((R_xlen_t) hc::blocks_total(blocks), false);
  hc::dense_blocks(REAL(F), N, blocks, REAL(out));

  return out;
}

// Memory mode: Λ of the within-sample blocks straight from the factors, no F block held (core/influence.h influence_lambda): bytes
// (6-byte offsets in tiles of core/f2.h), each block's int64 base (its bits in a double) and byte offset toff
// [[Rcpp::export(rng = false)]]
Rcpp::List influence_lambda_cpp(Rcpp::IntegerVector hp, Rcpp::IntegerVector hi, Rcpp::NumericVector hx, int n, Rcpp::NumericVector rs,
                                Rcpp::NumericVector delta, Rcpp::NumericMatrix Z, double r, Rcpp::IntegerVector cell,
                                Rcpp::IntegerVector sample, int p, int threads){
  const hc::Incidence h = node_incidence(hp, hi, hx, n);
  const std::vector<std::vector<int>> blocks = checked_blocks(h, rs, delta, Z, cell, sample, "memory mode");
  r_call([&]{ hc::check_key_bits(p); });
  const std::vector<double> ny = hc::scaled_incidence(h, REAL(delta));
  const size_t nblocks = blocks.size();
  Rcpp::NumericVector toff = alloc_vector<REALSXP>(nblocks), base = alloc_vector<REALSXP>(nblocks);
  const size_t total = hc::lambda_layout(blocks, REAL(toff));  // bytes
  Rcpp::RawVector bytes = alloc_vector<RAWSXP>((R_xlen_t) (total + f2::SLACK), true);  // zeroed: diagonal, padding, slack
  r_call([&]{
    hc::influence_lambda(h, ny, REAL(Z), REAL(rs), REAL(delta), r, blocks, p, threads, reinterpret_cast<char *>(RAW(bytes)), REAL(toff),
                         REAL(base), r_interrupted);
  });

  return Rcpp::List::create(Rcpp::Named("bytes") = bytes, Rcpp::Named("base") = base, Rcpp::Named("toff") = toff);
}
