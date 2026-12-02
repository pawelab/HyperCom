# Inputs that the original code (branch handwritten) mishandled, one test each; other such fixes are tested with their topic
# (test-inputs.R, test-arguments.R, test-wrappers.R, test-prioritize_lr.R, and seeded p-values in test-exact.R).

test_that("a cell with a missing sample stops instead of becoming a gene", {
  md <- fx$input$metadata
  md$sample[1] <- NA

  expect_error(generate_metadata(fx$output$infMat, md, sample="sample", group="condition", outfile=NULL), "1 cells miss a sample")
})

test_that("a group named gene stops with a clear message", {
  md <- fx$input$metadata
  md$condition[md$condition == "TAC"] <- "gene"

  expect_error(generate_metadata(fx$output$infMat, md, sample="sample", group="condition", outfile=NULL), "cannot name a sample or group")
})

test_that("the documented lrdb format with an edges column works", {
  lrdb <- fx$input$lrdb
  colnames(lrdb)[1] <- "edges"
  lrs <- generate_lrs_table(fx$output$counts, lrdb, outfile=NULL)

  expect_equal(plain_df(generate_hyperedges(fx$output$counts, lrs, outfile=NULL)), plain_df(fx$output$hyperedges))
})

test_that("scoring a gene missing from the graph fails with a clear message", {
  expect_error(score_hypercom(fx$output$infMat, fx$output$metadata, ligand="NotAGene", receptors="Sdc4"), "NotAGene")
})

test_that("the bundled counts can be subset after library(HyperCom), and print and as.matrix dispatch without it", {
  skip_on_cran()
  script <- withr::local_tempfile(fileext=".R")
  writeLines(c("he <- data.frame(edge=c('e', 'e', 'f', 'f', 'g', 'g'), node=c('a', 'b', 'b', 'c', 'c', 'd'))",
               "adj <- HyperCom::generate_adjacency_matrix(he, outfile=NULL)",
               "infMat <- HyperCom::generate_infMat(adj, outfile=NULL, threads=1)",
               "print(adj)",
               "print(infMat)",
               "suppressMessages(library(Matrix))",
               "cat(is.matrix(as.matrix(adj)) && is.numeric(as.matrix(adj)), is.matrix(as.matrix(infMat)), '\\n')",
               "suppressMessages(library(HyperCom))",
               "cat(ncol(alexanian2021.counts[, 1:10]), '\\n')"), script)
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(script), stdout=TRUE, stderr=TRUE))

  expect_match(out, "HyperCom adjacency matrix of 4 nodes", all=FALSE)
  expect_match(out, "HyperCom influence matrix of 4 nodes", all=FALSE)
  expect_match(out, "^TRUE TRUE", all=FALSE)
  expect_identical(trimws(utils::tail(out, 1)), "10")
})

test_that("node order does not depend on the collation locale", {
  english <- c("en_US.UTF-8", "English_United States.utf8", "English_United States.1252", "en_US")
  usable <- vapply(english, function(loc) suppressWarnings(withr::with_collate(loc, Sys.getlocale("LC_COLLATE"))) != "C", logical(1))
  skip_if_not(any(usable), "no English collation locale on this system")
  adj.en <- withr::with_collate(english[usable][1], generate_adjacency_matrix(fx$output$hyperedges, outfile=NULL))
  adj.c <- withr::with_collate("C", generate_adjacency_matrix(fx$output$hyperedges, outfile=NULL))

  expect_identical(rownames(adj.en), rownames(adj.c))
})

test_that("ligand-receptor columns stored as factors give the same priorities as characters", {
  lrs <- fx$output$lrs
  lrs[] <- lapply(lrs, factor)
  priority <- run_priority(lrs=lrs)

  expect_equal(priority[["1"]]$priority, fx$output$priority[["1"]]$priority)
  expect_identical(as.character(priority[["1"]]$interaction), fx$output$priority[["1"]]$interaction)
})

test_that("an lrdb read back with stringsAsFactors keeps its interactions", {
  f <- withr::local_tempfile(fileext=".csv")
  utils::write.csv(fx$input$lrdb, f, row.names=FALSE)
  lrdb <- utils::read.csv(f, stringsAsFactors=TRUE)
  counts <- filter_counts(fx$input$counts, lrdb, outfile=NULL)
  lrs <- generate_lrs_table(counts, lrdb, outfile=NULL)

  expect_identical(counts, fx$output$counts)
  expect_equal(nrow(lrs), nrow(fx$output$lrs))
  expect_identical(rownames(generate_adjacency_matrix(generate_hyperedges(counts, lrs, outfile=NULL), outfile=NULL)), rownames(fx$output$adj))
})

test_that("two cells with one name stop instead of merging into one node", {
  counts <- fx$output$counts
  rownames(counts)[2] <- rownames(counts)[1]

  expect_error(generate_hyperedges(counts, fx$output$lrs, outfile=NULL), "cell names")
})

test_that("metadata whose row names are not the cell names stops", {
  md <- fx$input$metadata
  rownames(md) <- NULL

  expect_error(generate_metadata(fx$output$infMat, md, sample="sample", group="condition", outfile=NULL), "row names")
})

test_that("factor hyperedge columns give the node order of strings", {
  he <- as.data.frame(fx$output$hyperedges)
  he$node <- factor(he$node, levels=rev(unique(he$node)))
  he$edge <- factor(he$edge)
  adj <- generate_adjacency_matrix(he, outfile=NULL)

  expect_identical(rownames(adj), rownames(fx$output$adj))
})

test_that("metadata rows in another order give the same scores", {
  md <- fx$output$metadata[rev(seq_len(nrow(fx$output$metadata))), ]
  score <- score_hypercom(fx$output$infMat, md, ligand="Thbs1", receptors="Sdc4")

  expect_same_scores(score, fx$output$scores$single)
})

test_that("cells of the counts missing from the metadata are left out, with a warning, and never drawn as background genes", {
  dir <- withr::local_tempdir()
  missing <- rownames(fx$input$metadata)[1:5]
  expect_warning(res <- run_hypercom(file.path(dir, "run"), metadata=fx$input$metadata[-(1:5), ], significance=TRUE, seed=1),
                 "5 cells of counts are not in metadata and are left out")

  expect_false(any(missing %in% rownames(res$adj)))
  expect_false(any(missing %in% res$metadata$cell))
  expect_false(anyNA(res$priority[["1"]]$p))
})

test_that("a missing count does not stop filter_counts, and is treated as 0 with a warning", {
  counts <- fx$input$counts
  counts[which(rownames(counts) == "Thbs1"), 1] <- NA

  expect_warning(cc <- filter_counts(counts, fx$input$lrdb, outfile=NULL),
                 "counts has 1 missing values (NA); they are treated as 0 (gene not expressed in that cell)", fixed=TRUE)
  expect_true("Thbs1" %in% colnames(cc))
})

test_that("a date column can be kept, as strings", {
  md <- fx$input$metadata
  md$day <- as.Date("2026-01-01") + seq_len(nrow(md))
  clean.df <- generate_metadata(fx$output$infMat, md, sample="sample", group="condition", keep=c("day", "celltype"), outfile=NULL)
  is.gene <- !clean.df$cell %in% rownames(md)

  expect_true(all(clean.df$day[is.gene] == "gene"))
  expect_identical(clean.df$day[!is.gene], as.character(md[clean.df$cell[!is.gene], "day"]))
})

test_that("gene names used by several rows of the counts give a warning", {
  counts <- fx$input$counts
  counts <- rbind(counts, counts[rownames(counts) == "Tgfbr1", , drop=FALSE] * 2)

  expect_warning(filter_counts(counts, fx$input$lrdb, outfile=NULL), "Tgfbr1")
})
