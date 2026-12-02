# HyperCom and its wrappers for Seurat and SingleCellExperiment objects run the whole pipeline and reproduce handwritten.

test_that("HyperCom runs the whole pipeline with defaults, returns its results invisibly and keeps the working directory", {
  dir <- withr::local_tempdir()
  withr::local_dir(dir)

  expect_invisible(res <- quietly(HyperCom(fx$input$lrdb, fx$input$counts, fx$input$metadata, sample="sample", group="condition",
                                           outdir="run")))
  expect_run_result(res, "run")
  expect_identical(normalizePath(getwd()), normalizePath(dir))
})

test_that("HyperCom_seurat reproduces handwritten from a Seurat object", {
  skip_if_not_installed("SeuratObject")
  seurat <- suppressWarnings(SeuratObject::CreateSeuratObject(counts=fx$input$counts, meta.data=fx$input$metadata))
  rundir <- file.path(withr::local_tempdir(), "run")

  expect_run_result(quietly(HyperCom_seurat(seurat, fx$input$lrdb, sample="sample", group="condition", outdir=rundir)), rundir)
})

test_that("HyperCom_sce reproduces handwritten from a SingleCellExperiment", {
  skip_if_not_installed("SingleCellExperiment")
  sce <- SingleCellExperiment::SingleCellExperiment(assays=list(counts=fx$input$counts), colData=fx$input$metadata)
  rundir <- file.path(withr::local_tempdir(), "run")

  expect_run_result(quietly(HyperCom_sce(sce, fx$input$lrdb, sample="sample", group="condition", outdir=rundir)), rundir)
})

test_that("HyperCom_seurat stops on another object, an unknown assay, a layer it lacks and Ensembl IDs, and never reads scale.data", {
  skip_if_not_installed("SeuratObject")
  seurat <- suppressWarnings(SeuratObject::CreateSeuratObject(counts=fx$input$counts, meta.data=fx$input$metadata))
  scaled <- matrix(-1, 20, ncol(seurat), dimnames=list(rownames(seurat)[1:20], colnames(seurat)))
  scaled <- suppressWarnings(SeuratObject::SetAssayData(seurat, layer="scale.data", new.data=scaled))
  counts <- fx$input$counts
  rownames(counts) <- sprintf("ENSMUSG%011d", seq_len(nrow(counts)))
  ensembl <- suppressWarnings(SeuratObject::CreateSeuratObject(counts=counts))

  expect_error(HyperCom_seurat(fx$input$counts, fx$input$lrdb), "seurat must be a Seurat object")
  expect_error(HyperCom(fx$input$lrdb, seurat, outdir=NULL), "counts is a Seurat object: use HyperCom_seurat(", fixed=TRUE)
  expect_error(HyperCom_seurat(seurat, fx$input$lrdb, assay="SCT"), "no assay \"SCT\" in seurat; available: RNA", fixed=TRUE)
  expect_error(HyperCom_seurat(scaled, fx$input$lrdb, layer="data", outdir=NULL), "no layer \"data\"", fixed=TRUE)
  expect_error(HyperCom_seurat(ensembl, fx$input$lrdb, outdir=NULL), "not Ensembl IDs")
})

test_that("the wrappers pass their other arguments on to HyperCom, and unknown ones stop", {
  skip_if_not_installed("SingleCellExperiment")
  sce <- SingleCellExperiment::SingleCellExperiment(assays=list(counts=fx$input$counts), colData=fx$input$metadata)
  res <- quietly(HyperCom_sce(sce, fx$input$lrdb, sample="sample", group="condition", r=0.3, infmat.method="lu", outdir=NULL))

  expect_handwritten_infmat(res$infMat, r=0.3)
  expect_error(HyperCom_sce(sce, fx$input$lrdb, sample="sample", parallel=TRUE, outdir=NULL), "unused argument")
})

test_that("get_sce_assay reads delayed assays for the lrdb genes and stops on bad input", {
  skip_if_not_installed("SingleCellExperiment")
  skip_if_not_installed("DelayedArray")
  counts <- fx$input$counts
  sce <- SingleCellExperiment::SingleCellExperiment(assays=list(counts=DelayedArray::DelayedArray(as.matrix(counts))))
  delayed <- HyperCom:::get_sce_assay(sce, fx$input$lrdb, assay="counts")
  genes <- unique(unlist(lapply(fx$input$lrdb[, -1, drop=FALSE], as.character), use.names=FALSE))

  expect_s4_class(delayed, "dgCMatrix")
  expect_equal(colnames(delayed), colnames(counts))
  expect_true(all(rownames(delayed) %in% genes))
  expect_same_matrix(filter_counts(delayed, fx$input$lrdb, outfile=NULL), filter_counts(counts, fx$input$lrdb, outfile=NULL))
  expect_error(HyperCom:::get_sce_assay(sce, fx$input$lrdb, assay="logcounts"), "no assay \"logcounts\"")
  expect_error(HyperCom:::get_sce_assay(unname(sce), fx$input$lrdb), "no cell names")
  expect_error(HyperCom:::get_sce_assay(counts, fx$input$lrdb), "must be a SingleCellExperiment")
  expect_error(HyperCom(fx$input$lrdb, sce, outdir=NULL), "counts is a SingleCellExperiment (or SummarizedExperiment) object: use HyperCom_sce(",
               fixed=TRUE)
  if(requireNamespace("SeuratObject", quietly=TRUE)){
    seurat <- suppressWarnings(SeuratObject::CreateSeuratObject(counts=counts))
    expect_error(HyperCom_sce(seurat, fx$input$lrdb), "for a Seurat object use HyperCom_seurat()", fixed=TRUE)
  }
  ensembl <- sce
  rownames(ensembl) <- paste0("ENSMUSG", seq_len(nrow(ensembl)))
  expect_error(HyperCom:::get_sce_assay(ensembl, fx$input$lrdb), "must be gene symbols")
})

test_that("get_seurat_layer returns the counts of v3 and v5 assays and names the layers when one is missing", {
  skip_if_not_installed("SeuratObject")
  missing <- c(v3="is not a layer of assay \"RNA\"", v5="no layer \"spliced\" in assay \"RNA\"")
  for(version in c("v3", "v5")){
    withr::local_options(Seurat.object.assay.version=version)
    seurat <- suppressWarnings(SeuratObject::CreateSeuratObject(counts=fx$input$counts))

    expect_same_matrix(HyperCom:::get_seurat_layer(seurat, assay="RNA", layer="counts"), fx$input$counts)
    expect_error(HyperCom:::get_seurat_layer(seurat, assay="RNA", layer="spliced"), missing[[version]], fixed=TRUE)
  }
})
