# Argument and input validation: what the steps and HyperCom accept, what they stop on (and with which message) and what they warn
# about.

test_that("threads must be one number of at least 1 and is capped at the available cores with a warning", {
  expect_error(run_priority(threads=NA), "threads")
  expect_error(run_priority(threads=c(2, 4)), "threads")
  expect_error(run_priority(threads="two"), "threads")
  expect_error(run_priority(threads=0), "at least 1")
  expect_error(run_priority(threads=-3), "at least 1")
  expect_warning(priority <- run_priority(threads=1e10), paste0("available cores: using ", parallelly::availableCores()))
  expect_handwritten(priority, fx$output$priority["1"])
})

test_that("a kept factor column, also listed twice, labels genes as gene without a warning (#16)", {
  md <- fx$input$metadata
  md$celltype <- factor(md$celltype)

  expect_no_warning(clean.df <- generate_metadata(fx$output$infMat, md, sample="sample", group="condition", keep=c("celltype", "celltype"),
                                                  outfile=NULL))
  is.gene <- !clean.df$cell %in% rownames(md)
  expect_true(all(as.character(clean.df$celltype[is.gene]) == "gene"))
  expect_true(all(as.character(clean.df$celltype.1[is.gene]) == "gene"))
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

test_that("an empty LR table keeps the lrdb columns, an empty lrdb stops, and counts without an expressed gene stop clearly (#14)", {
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

test_that("kept columns keep their names, and kept columns named cell or sample are renamed and keep their values (#1, #20)", {
  md <- fx$input$metadata
  md$cell <- paste0("x", seq_len(nrow(md)))
  md$orig <- md$sample
  one <- generate_metadata(fx$output$infMat, md, sample="sample", group="condition", keep="celltype", outfile=NULL)
  clean.df <- generate_metadata(fx$output$infMat, md, sample="orig", group="condition", keep=c("cell", "sample", "celltype"), outfile=NULL)
  is.cell <- clean.df$cell %in% rownames(md)

  expect_identical(colnames(one), c("cell", "sample", "group", "celltype"))
  expect_identical(colnames(clean.df), c("cell", "sample", "group", "cell.1", "sample.1", "celltype"))
  expect_identical(clean.df$cell.1[is.cell], md$cell[match(clean.df$cell[is.cell], rownames(md))])
  expect_identical(clean.df$cell, fx$output$metadata$cell)
  expect_identical(clean.df$sample, fx$output$metadata$sample)
})

test_that("numeric node names are ordered as numbers and hyperedges need node and edge columns", {
  he <- data.frame(edge=c("a", "a", "b", "b", "c", "c"), node=c(10, 2, 2, 100, 100, 10))
  adj <- generate_adjacency_matrix(he, outfile=NULL)

  expect_identical(rownames(adj), c("2", "10", "100"))
  expect_error(generate_adjacency_matrix(data.frame(Edge=he$edge, Node=he$node), outfile=NULL), "node and edge")
})

test_that("an adjacency with one-sided dimnames gives the same priorities", {
  adj <- fx$output$adj
  adj@Dimnames <- list(NULL, rownames(adj))

  expect_handwritten(run_priority(adj=adj), fx$output$priority["1"])
})

test_that("HyperCom checks its arguments before any step runs, and weights that print alike stop (#27)", {
  dir <- withr::local_tempdir()
  args <- list(lrdb=fx$input$lrdb, counts=fx$input$counts, metadata=fx$input$metadata, sample="sample", group="condition",
               outdir=file.path(dir, "run"), threads=test_threads(2), verbose=FALSE)
  run <- function(...){
    return(do.call(HyperCom, utils::modifyList(args, list(...))))
  }

  expect_error(run(lrdb=fx$input$counts, counts=fx$input$lrdb), "lrdb must be")
  expect_error(run(sample="smaple"), "not columns of metadata: smaple")
  expect_error(run(group="conditon", keep="celltyp"), "conditon, celltyp")
  expect_error(run(sample=fx$input$metadata$sample), "one column name")
  expect_error(run(metadata=as.matrix(fx$input$metadata)), "data frame")
  expect_error(run(weights=-1), "at least 0")
  expect_error(run(outdir=4), "outdir must be one string")
  expect_error(run(outdir=withr::local_tempfile(lines="a file")), "outdir names a file")
  expect_error(HyperCom(fx$input$lrdb, fx$input$counts, fx$input$metadata[0, ], sample="sample", outdir=file.path(dir, "run")),
               "no cell of counts is a row name of metadata")
  expect_error(run(weights="1"), "at least 0")
  expect_error(run(weights=c(0.3, 0.1 + 0.2)), "weights must differ")
  expect_error(run(infmat.method="qr"), "infmat.method must be one of")
  expect_error(run(r=2), "r must be one number")
  expect_false(dir.exists(file.path(dir, "run")))
  expect_error(run_priority(weights=c(0.3, 0.1 + 0.2)), "weights must differ")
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

test_that("samples need 2 cells in the graph, and metadata may be a tibble with row names", {
  md <- fx$input$metadata
  md$sample <- as.character(md$sample)
  md[intersect(rownames(md), rownames(fx$output$infMat))[1], "sample"] <- "lonely"

  expect_error(generate_metadata(fx$output$infMat, md, sample="sample", outfile=NULL), "at least 2 cells.*lonely")
  tb <- suppressWarnings({x <- dplyr::as_tibble(fx$input$metadata); rownames(x) <- rownames(fx$input$metadata); x})
  expect_identical(generate_metadata(fx$output$infMat, tb, sample="sample", group="condition", outfile=NULL),
                   generate_metadata(fx$output$infMat, fx$input$metadata, sample="sample", group="condition", outfile=NULL))
})

test_that("score_hypercom needs both or neither of ligand and receptors, and one ligand", {
  md <- fx$output$metadata

  expect_error(score_hypercom(fx$output$infMat, md, receptors="Sdc4"), "both ligand and receptors")
  expect_error(score_hypercom(fx$output$infMat, md, ligand="Thbs1"), "both ligand and receptors")
  expect_error(score_hypercom(fx$output$infMat, md, ligand=c("Thbs1", "Tgfb1"), receptors="Sdc4"), "one gene")
})

test_that("HyperCom warns about priority files of other weights already in outdir, not about those it writes", {
  dir <- withr::local_tempdir()
  dir.create(file.path(dir, "6.priority"))
  for(f in c("priority.0.5.csv", "priority.1.csv")){
    writeLines("interaction", file.path(dir, "6.priority", f))
  }

  res <- collect(run_hypercom(dir, weights=1, threads=test_threads(2)))

  expect_identical(res$warnings, "outdir already holds priorities of other weights, which are kept: priority.0.5.csv")
})

test_that("within-sample cell pairs may pass 2^32 and stop at 2^52, before any block is made", {
  expect_no_error(HyperCom:::check_cell_pairs(65537))
  expect_no_error(HyperCom:::check_cell_pairs(c(2^26 - 1, 2)))
  expect_error(HyperCom:::check_cell_pairs(c(2^26, 1)), "below 2^52", fixed=TRUE)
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

test_that("prioritize=FALSE stops before ranking, with the same objects and files of steps 0-5", {
  dir <- withr::local_tempdir()
  lrdb <- fx$input$lrdb[fx$input$lrdb$ligand %in% c("Thbs1", "Comp", "Tgfb1"), ]
  run <- function(outdir, ...){
    return(quietly(HyperCom(lrdb, fx$input$counts, fx$input$metadata, sample="sample", group="condition", ...,
                            threads=test_threads(2), outdir=outdir)))
  }
  full <- run(file.path(dir, "full"))
  part <- run(file.path(dir, "part"), prioritize=FALSE, weights=c(0.5, 2))

  expect_null(part$priority)
  expect_named(part, names(full))
  expect_identical(part[-1], full[-1])
  expect_identical(list.files(file.path(dir, "part")), setdiff(list.files(file.path(dir, "full")), "6.priority"))
  expect_warning(run(file.path(dir, "full"), prioritize=FALSE, weights=2), "priorities of an earlier run (prioritize=FALSE writes none), which are kept: priority.1.csv", fixed=TRUE)
  expect_error(run(NULL, prioritize=NA), "prioritize")
})

test_that("outdir must not be empty, r must be below 1, and threads one whole number, in HyperCom and the steps", {
  dir <- file.path(withr::local_tempdir(), "run")

  expect_error(run_hypercom(""), "outdir must be one string")
  expect_error(run_priority(outdir=""), "outdir must be one string")
  expect_error(run_hypercom(dir, r=1), "less than 1")
  expect_error(generate_infMat(fx$output$adj, r=1, outfile=NULL), "less than 1")
  for(threads in list(TRUE, 1.5, "1.5")){
    expect_error(run_hypercom(dir, threads=threads), "threads must be one whole number")
  }
  expect_error(run_priority(threads=FALSE), "threads must be one whole number")
  expect_false(dir.exists(dir))
  expect_identical(HyperCom:::get_threads("1"), 1L)
})

test_that("seed must be one number when significance is TRUE, and is not read without it", {
  dir <- file.path(withr::local_tempdir(), "run")

  for(seed in list("abc", c(1, 2), NA_real_, Inf, 1e10)){
    expect_error(run_priority(significance=TRUE, seed=seed), "seed must be one number")
    expect_error(run_hypercom(dir, significance=TRUE, seed=seed), "seed must be one number")
  }
  expect_handwritten(run_priority(seed="abc"), fx$output$priority["1"])
  expect_false(dir.exists(dir))
})

test_that("a wrong influence method names the argument of the function called, and abbreviations still match", {
  dense <- as.matrix(fx$output$adj)
  dense[1, 2] <- dense[1, 2] + 1

  expect_error(run_hypercom(NULL, infmat.method="Woodbury"), "infmat.method must be one of \"woodbury\", \"lu\" or \"chol\"", fixed=TRUE)
  expect_error(generate_infMat(fx$output$adj, method=c("lu", "chol"), outfile=NULL), "method must be one of")
  expect_identical(HyperCom:::match_method("wood"), "woodbury")
  expect_identical(HyperCom:::match_method(NULL), "woodbury")
  expect_error(generate_infMat(dense, method="chol", outfile=NULL), "use method=\"lu\"", fixed=TRUE)
  expect_error(HyperCom:::influence_matrix(dense, method="chol", arg="infmat.method"), "use infmat.method=\"lu\"", fixed=TRUE)
  expect_error(run_hypercom(NULL, infmat.method="chol", memory.gb=0.5), "made by infmat.method=\"woodbury\"", fixed=TRUE)
  expect_error(run_priority(memory.gb=memory_for(fx$output$metadata)), "made by generate_infMat(method=\"woodbury\")", fixed=TRUE)
})

test_that("the progress message names the method that made the influence matrix, chol when woodbury makes the full matrix", {
  lrdb <- fx$input$lrdb[fx$input$lrdb$ligand %in% c("Thbs1", "Comp", "Tgfb1"), ]
  run <- function(...){
    return(collect(HyperCom(lrdb, fx$input$counts, fx$input$metadata, sample="sample", ..., prioritize=FALSE, threads=1, outdir=NULL)))
  }

  expect_match(run()$messages, "influence matrix made (method \"woodbury\")", fixed=TRUE, all=FALSE)
  expect_match(run(infmat.method="lu")$messages, "influence matrix made (method \"lu\")", fixed=TRUE, all=FALSE)
  testthat::local_mocked_bindings(woodbury_factored=function(edges, nodes) FALSE, .package="HyperCom")
  res <- run()
  expect_match(res$messages, "influence matrix made (method \"chol\": the full matrix", fixed=TRUE, all=FALSE)
  expect_true(is.matrix(res$value$infMat))
})

test_that("score_hypercom stops on a missing ligand or receptor with a message", {
  md <- fx$output$metadata

  expect_error(score_hypercom(fx$output$infMat, md, ligand=NA, receptors=NA), "ligand must be one gene")
  expect_error(score_hypercom(fx$output$infMat, md, ligand=NA_character_, receptors="Sdc4"), "ligand must be one gene")
})

test_that("compiled code leaves the session's random numbers alone: no random state is created", {
  withr::local_preserve_seed()
  if(exists(".Random.seed", envir=globalenv(), inherits=FALSE)){
    rm(".Random.seed", envir=globalenv())
  }
  run_priority(adj=fx_factored()$adj, infMat=fx_factored()$infMat, weights=c(1, 0.5), significance=TRUE, seed=1)
  score_hypercom(fx_factored()$infMat, fx$output$metadata, "Thbs1", "Sdc4")

  expect_false(exists(".Random.seed", envir=globalenv(), inherits=FALSE))
})
