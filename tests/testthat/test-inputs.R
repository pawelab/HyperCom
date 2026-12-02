# Input checks: the lrdb and lrs tables, counts (another species, transposed, scaled, data frames, held another way than a matrix),
# metadata made by generate_metadata, and the stops HyperCom makes before it writes a file.

test_that("lrdb blanks, spaces and factors are cleaned, giving the same interactions", {
  lrdb <- fx$input$lrdb
  blank <- lrdb
  blank[is.na(blank)] <- ""
  padded <- lrdb
  padded$ligand <- paste0(" ", padded$ligand, " ")
  factors <- lrdb
  factors[] <- lapply(factors, factor)
  expected <- generate_lrs_table(fx$output$counts, lrdb, outfile=NULL)

  for(x in list(blank, padded, factors)){
    expect_identical(generate_lrs_table(fx$output$counts, x, outfile=NULL), expected)
  }
  for(db in list(cellchat.mm.lrdb, cellchat.hs.lrdb)){
    expect_identical(expect_no_warning(HyperCom:::clean_lrdb(db)), db)
  }
})

test_that("lrdb with other columns, repeated or gene-like interaction names, or no interactions stops naming the problem", {
  lrdb <- fx$input$lrdb
  dup <- lrdb
  dup$interaction[1:2] <- "TGFb"
  gene <- lrdb
  gene$interaction[1] <- lrdb$r1[2]
  bad <- list("columns not expected: pathway"=cbind(lrdb, pathway="x"),
              "columns not expected: interaction"=lrdb[, c(2, 1, 3:6)],
              "CellChat's interaction table"=data.frame(interaction_name="TGFB1_TGFBR1", ligand="Tgfb1", receptor="TGFbR1_R2"),
              "used more than once: TGFb"=dup,
              "named like a gene"=gene,
              "lrdb has no interactions"=lrdb[0, ],
              "must be a data frame"=as.matrix(lrdb))

  for(msg in names(bad)){
    expect_error(filter_counts(fx$input$counts, bad[[msg]], outfile=NULL), msg, fixed=TRUE)
  }
  expect_error(run_priority(lrs=dup), "interaction names of lrs must be distinct")
})

test_that("interactions without a ligand or receptor are left out with a warning, and NA gene names never match", {
  lrdb <- fx$input$lrdb
  lrdb$ligand[1] <- NA
  lrdb[2, paste0("r", 1:4)] <- NA
  counts <- fx$input$counts
  rownames(counts)[1] <- NA

  expect_warning(lrs <- generate_lrs_table(fx$output$counts, lrdb, outfile=NULL), "2 interactions of lrdb have no ligand or no receptor")
  expect_false(any(fx$input$lrdb$interaction[1:2] %in% lrs$interaction))
  expect_false(anyNA(colnames(suppressWarnings(filter_counts(counts, lrdb, outfile=NULL)))))
})

test_that("metadata must come from generate_metadata, and needs its gene rows only for p-values", {
  cells <- fx$output$metadata[fx$output$metadata$sample != "gene", ]

  expect_handwritten(run_priority(metadata=cells), fx$output$priority["1"])
  expect_error(run_priority(metadata=cells, significance=TRUE, seed=1), "with its gene rows")
  expect_error(run_priority(metadata=fx$input$metadata), "metadata must come from generate_metadata")
  expect_error(score_hypercom(fx$output$infMat, fx$input$metadata, "Thbs1", "Sdc4"), "metadata must come from generate_metadata")
})

test_that("HyperCom stops before writing a file on bad labels of expressed cells and on memory that fits no kernel", {
  dir <- file.path(withr::local_tempdir(), "run")
  cell <- rownames(fx$output$counts)[Matrix::rowSums(fx$output$counts) > 0][1]
  na <- fx$input$metadata
  na[cell, "sample"] <- NA
  gene <- fx$input$metadata
  gene[cell, "condition"] <- "gene"

  expect_error(run_hypercom(dir, metadata=na), "1 cells miss a sample")
  expect_error(run_hypercom(dir, metadata=gene), "cannot name a sample or group")
  expect_error(run_hypercom(dir, memory.gb=0.5), "scoring needs about 1.07 GB of memory")
  expect_false(dir.exists(dir))
})

test_that("HyperCom with outdir=NULL writes no file and returns the results", {
  withr::local_dir(withr::local_tempdir())
  res <- run_hypercom(NULL)

  expect_length(list.files(".", recursive=TRUE, all.files=TRUE, include.dirs=TRUE), 0)
  expect_handwritten(res$priority["1"], fx$output$priority["1"])
})

test_that("HyperCom reads counts held as a DelayedArray", {
  skip_if_not_installed("DelayedArray")
  delayed <- DelayedArray::DelayedArray(as.matrix(fx$input$counts))

  expect_handwritten(run_hypercom(NULL, counts=delayed)$priority["1"], fx$output$priority["1"])
})

test_that("HyperCom stops before writing a file on a one-cell sample, a cell named like a gene and cell names used twice", {
  dir <- file.path(withr::local_tempdir(), "run")
  expressed <- rownames(fx$output$counts)[Matrix::rowSums(fx$output$counts) > 0]
  lonely <- fx$input$metadata
  lonely$sample <- as.character(lonely$sample)
  lonely[expressed[1], "sample"] <- "lonely"
  named <- function(names){
    counts <- fx$input$counts
    metadata <- fx$input$metadata
    cells <- match(expressed[1:2], colnames(counts))
    colnames(counts)[cells] <- names
    rownames(metadata)[match(expressed[1:2], rownames(metadata))] <- make.unique(names)
    return(run_hypercom(dir, counts=counts, metadata=metadata))
  }

  expect_error(run_hypercom(dir, metadata=lonely), "every sample needs at least 2 cells.*remove the cells of: lonely")
  expect_error(run_hypercom(dir, metadata=lonely, prioritize=FALSE), "remove the cells of: lonely")
  expect_error(named(c("Thbs1", "c2")), "cells named like a gene: Thbs1")
  expect_error(generate_hyperedges(`rownames<-`(fx$output$counts, replace(rownames(fx$output$counts), 3, "Sdc4")), fx$output$lrs,
                                   outfile=NULL), "cells named like a gene: Sdc4")
  expect_error(named(c("x", "x")), "cell names used by several cells of counts")
  expect_false(dir.exists(dir))
})

test_that("prioritize=FALSE needs no memory for scoring", {
  res <- run_hypercom(NULL, prioritize=FALSE, memory.gb=0.5)

  expect_null(res$priority)
  expect_identical(res$metadata$cell, fx$output$metadata$cell)
})

test_that("counts as a data frame, with numeric samples or a one-cell group give the results of a matrix", {
  counts <- as.data.frame(as.matrix(fx$input$counts))
  md <- fx$input$metadata
  md$sample <- as.numeric(md$sample)
  md$condition[md$condition == "TAC"][1] <- "solo"
  reference <- run_hypercom(NULL, metadata=md)

  expect_identical(run_hypercom(NULL, counts=counts, metadata=md)$priority, reference$priority)
  md$sample <- paste0("s", md$sample)
  expect_identical(run_hypercom(NULL, metadata=md)$priority, reference$priority)
  expect_true(all(is.finite(reference$priority[["1"]]$priority)))
})

test_that("counts with a text column, without gene names, transposed or with Ensembl IDs stop saying what to do", {
  counts <- as.matrix(fx$input$counts)
  text <- data.frame(gene=rownames(counts), counts, check.names=FALSE)
  ensembl <- counts
  rownames(ensembl) <- sprintf("ENSMUSG%011d", seq_len(nrow(counts)))

  expect_error(run_hypercom(NULL, counts=text), "rownames(counts) <- counts$gene; counts$gene <- NULL", fixed=TRUE)
  expect_error(run_hypercom(NULL, counts=unname(counts)), "counts has no row names")
  expect_error(run_hypercom(NULL, counts=data.frame(unname(counts))), "counts has no row names")
  expect_error(filter_counts(`rownames<-`(t(counts), NULL), fx$input$lrdb, outfile=NULL), "genes as column names")
  expect_error(run_hypercom(NULL, counts=t(counts)), "counts has cells as row names")
  expect_error(run_hypercom(NULL, counts=ensembl), "look like Ensembl IDs")
})

test_that("pairs need a receptor and metadata needs cells", {
  md <- fx$output$metadata

  expect_error(score_hypercom(fx$output$infMat, md, ligand="Thbs1", receptors=character(0)), "receptors")
  expect_error(score_hypercom(fx$output$infMat, md, ligand="Tgfb1", receptors=c("Tgfbr1", NA)), "receptors must be gene names without NA")
  md$sample <- factor(rep("gene", nrow(md)))
  expect_error(score_hypercom(fx$output$infMat, md, ligand="Thbs1", receptors="Sdc4"), "no cells")
})

test_that("metadata cells must be distinct nodes of the influence matrix", {
  md <- fx$output$metadata
  cell <- which(md$sample != "gene")[1]

  expect_error(score_hypercom(fx$output$infMat, rbind(md, md[cell, ]), ligand="Thbs1", receptors="Sdc4"), "distinct nodes")
  md$cell[cell] <- "NotACell"
  expect_error(score_hypercom(fx$output$infMat, md, ligand="Thbs1", receptors="Sdc4"), "distinct nodes")
})

test_that("an empty LR table keeps the lrdb columns, an empty lrdb stops, and counts without an expressed gene stop clearly", {
  counts <- fx$input$counts
  counts[rownames(counts) %in% unlist(fx$input$lrdb[, -1]), ] <- 0
  cc <- filter_counts(counts, fx$input$lrdb, outfile=NULL)
  lrs <- generate_lrs_table(cc, fx$input$lrdb, outfile=NULL)
  he <- generate_hyperedges(cc, lrs, outfile=NULL)
  adj <- generate_adjacency_matrix(he, outfile=NULL)

  expect_equal(nrow(lrs), 0)
  expect_identical(colnames(lrs), colnames(fx$input$lrdb))
  expect_error(generate_lrs_table(fx$output$counts, fx$input$lrdb[0, ], outfile=NULL), "lrdb has no interactions")
  expect_equal(nrow(adj), 0)
  expect_error(generate_infMat(adj, outfile=NULL), "no nodes")
})

test_that("counts of another species, transposed counts and scaled data stop clearly", {
  dir <- withr::local_tempdir()
  counts <- fx$input$counts
  upper <- counts
  rownames(upper) <- toupper(rownames(upper))

  expect_error(filter_counts(Matrix::t(counts), fx$input$lrdb, outfile=NULL), "genes as column names")
  expect_error(filter_counts(counts - 1, fx$input$lrdb, outfile=NULL), "negative values")
  expect_error(run_hypercom(dir, counts=upper), "species")
})

test_that("without sample every cell is in one sample, and without metadata every cell of counts is used", {
  md <- fx$input$metadata
  md$sample <- "all"
  infMat <- fx$output$infMat
  lrdb <- fx$input$lrdb[fx$input$lrdb$ligand %in% c("Thbs1", "Comp", "Tgfb1"), ]
  run <- function(...){
    return(quietly(HyperCom(lrdb, fx$input$counts, ..., threads=test_threads(2), outdir=NULL)))
  }
  one <- run(md, sample="sample")
  bare <- run()

  expect_identical(generate_metadata(infMat, fx$input$metadata, outfile=NULL),
                   generate_metadata(infMat, md, sample="sample", outfile=NULL))
  expect_identical(bare$metadata, one$metadata)
  expect_identical(bare$priority, one$priority)
  expect_error(run(sample="sample"), "metadata must be a data frame")
  counts <- fx$input$counts
  colnames(counts)[2] <- colnames(counts)[1]
  expect_error(quietly(HyperCom(lrdb, counts, outdir=NULL)), "distinct cell names")
})

test_that("a sample whose only expressing cell is not connected to the hypergraph runs, as that cell is left out", {
  lrdb <- rbind(fx$input$lrdb, data.frame(interaction="XLIG_XREC", ligand="Xlig", r1="Xrec", r2=NA, r3=NA, r4=NA))
  genes <- c(rownames(fx$input$counts), "Xlig", "Xrec")
  counts <- rbind(fx$input$counts, Matrix::Matrix(0, 2, ncol(fx$input$counts), dimnames=list(c("Xlig", "Xrec"), NULL), sparse=TRUE))
  counts <- cbind(counts, Matrix::Matrix(as.numeric(genes %in% c("Xlig", "Xrec")), ncol=1, dimnames=list(genes, "lone"), sparse=TRUE))
  md <- fx$input$metadata
  md$sample <- as.character(md$sample)
  md["lone", ] <- list("lonely", "SHAM", "x", 0, 0)
  run <- function(counts, md){
    return(quietly(HyperCom(lrdb, counts, md, sample="sample", group="condition", threads=test_threads(2), outdir=NULL)))
  }

  expect_warning(res <- run(counts, md), "1 cells and 2 genes are not connected to the rest of the hypergraph")
  expect_false("lone" %in% res$metadata$cell)
  expect_identical(res$priority, run(fx$input$counts, md[rownames(md) != "lone", ])$priority)
})

test_that("a cell that expresses no gene may be named like a gene, and a metadata row named like a gene never labels it", {
  empty <- Matrix::Matrix(0, nrow(fx$input$counts), 1, dimnames=list(rownames(fx$input$counts), "Thbs1"), sparse=TRUE)
  counts <- cbind(fx$input$counts, empty)
  well <- fx$input$metadata
  well["Thbs1", ] <- well[nrow(well), ]
  extra <- fx$input$metadata
  extra["Sdc4", ] <- extra[nrow(extra), ]
  reference <- run_hypercom(NULL, threads=test_threads(2))

  expect_identical(run_hypercom(NULL, counts=counts, metadata=well, threads=test_threads(2)), reference)
  expect_identical(run_hypercom(NULL, metadata=extra, threads=test_threads(2)), reference)
  expect_identical(generate_hyperedges(filter_counts(counts, fx$input$lrdb, outfile=NULL), fx$output$lrs, outfile=NULL),
                   generate_hyperedges(fx$output$counts, fx$output$lrs, outfile=NULL))
})

test_that("many gene names that look like Ensembl IDs warn, as those genes are left out", {
  counts <- fx$input$counts
  rownames(counts)[1:50] <- sprintf("ENSMUSG%011d", 1:50)

  expect_warning(filter_counts(counts, fx$input$lrdb, outfile=NULL),
                 paste0("50 of the first 1,000 gene names of counts look like Ensembl IDs (e.g. ENSMUSG00000000001): HyperCom matches genes ",
                        "by symbol, so these genes are left out; give gene symbols"), fixed=TRUE)
  rownames(counts)[50] <- "Gene50"
  expect_no_warning(filter_counts(counts, fx$input$lrdb, outfile=NULL))
})

test_that("messages list the first 10 names and count them all", {
  md <- fx$input$metadata
  md$sample <- seq_len(nrow(md))

  expect_identical(HyperCom:::name_list(1:3), "1, 2, 3")
  expect_identical(HyperCom:::name_list(1:12), "1, 2, 3, 4, 5, 6, 7, 8, 9, 10, ... (12 in all)")
  expect_error(run_hypercom(NULL, metadata=md), "remove the cells of: 1, 10, 100, 101, 102, 103, 104, 105, 106, 107, ... (160 in all)",
               fixed=TRUE)
})
