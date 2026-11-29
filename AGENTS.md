# AGENTS.md: HyperCom

Read `inst/AGENTS.md`. It is installed with the package, so agents that use HyperCom read the same file.

This file only points there, for agents working in the source repository. It is left out of the package build (`.Rbuildignore`).

## The C++ core (`src/core/`)

The kernels (grid scoring, screening, the woodbury influence steps, memory mode's tiles) are headers vendored from
`pawelab/hypercom-core`, shared with the Python port. `src/core/CORE_REF` records the core commit and an MD5 per header.

- Never edit `src/core/` here. Change the header in hypercom-core (its test driver checks it against this package's outputs),
  commit it, then copy it in with `python tools/vendor.py <path to HyperCom>/src/core` from the hypercom-core clone.
- The rest of `src/` is R's glue: `score_grids.cpp`, `screen_grids.cpp`, `influence.cpp` (lu, chol and the LAPACK step stay here),
  `r_core.h` (the core's errors as R errors with the same text, and R's interrupt check), `priority.cpp` (the core's OS functions,
  away from R's headers).
- No CUDA and no new compiler flags: R CMD check, CRAN and r-universe build it like any Rcpp package.
