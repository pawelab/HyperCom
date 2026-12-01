# Cell grids are scored by compiled code: the kernels of the shared C++ core in src/core/, with R's glue in src/*.cpp. Importing a
# Matrix class loads the Matrix namespace with HyperCom, so the bundled sparse counts can be subset right after library(HyperCom).

#' @useDynLib HyperCom, .registration=TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom dplyr .data
#' @importClassesFrom Matrix dgCMatrix dsCMatrix
#' @keywords internal
"_PACKAGE"
