# AGENTS.md: HyperCom

Read `inst/AGENTS.md`. It is installed with the package, so agents that use HyperCom read the same file.

This file is for agents working in the source repository: the C++ core and how to change the package. It is left out of the
package build (`.Rbuildignore`).

## The C++ core (`src/core/`)

The kernels (grid scoring, screening, the woodbury influence steps, memory mode's tiles) are headers vendored from
`pawelab/hypercom-core`, shared with the Python port. `src/core/CORE_REF` records the core commit and an MD5 per header.

- Never edit `src/core/` here. Change the header in hypercom-core (its test driver checks it against this package's outputs),
  commit it, then copy it in with `python tools/vendor.py <path to HyperCom>/src/core` from the hypercom-core clone.
- The rest of `src/` is R's glue: `score_grids.cpp`, `screen_grids.cpp`, `influence.cpp` (lu, chol and the LAPACK step stay here),
  `r_core.h` (the core's errors as R errors with the same text, and R's interrupt check), `priority.cpp` (the core's OS functions,
  away from R's headers).
- No CUDA and no new compiler flags: R CMD check, CRAN and r-universe build it like any Rcpp package.

## Change the package

- Outputs must match the original code (branch `handwritten`; fixture `tests/testthat/fixtures/handwritten.rds`). The tests compare
  with tolerances set per result (exact where the code is exact, e.g. 1e-12 for cell scores). Never loosen a tolerance to make a test
  pass.
- Tests use testthat. `NOT_CRAN=true` runs all of them. `HYPERCOM_REFERENCE=<golden output folder>` adds the full-data test (the folder
  is made by `tests/testthat/fixtures/make_reference.R` with branch `handwritten` installed), which is skipped otherwise;
  `HYPERCOM_TEST_WORKERS=<n>` sets its threads (default 4).
- Documentation is roxygen in `R/`. Regenerate `man/` and `NAMESPACE`; never edit them by hand. After a C++ signature change, run
  `Rcpp::compileAttributes()`.
- `R CMD check --as-cran` must end with Status OK.
- Add every user-visible change to `NEWS.md`.
