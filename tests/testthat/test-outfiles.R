test_that("each step writes what it returns to outfile", {
  dir <- withr::local_tempdir()
  out <- function(name){
    file.path(dir, name)
  }
  counts <- filter_counts(fx$input$counts, fx$input$lrdb, outfile=out("0.counts.rds"))
  lrs <- generate_lrs_table(counts, fx$input$lrdb, outfile=out("1.lrs.csv"))
  hyperedges <- generate_hyperedges(counts, lrs, outfile=out("2.hyperedges.csv"))
  adj <- generate_adjacency_matrix(hyperedges, outfile=out("3.adj.rds"))
  infMat <- generate_infMat(adj, outfile=out("4.infMat.rds"))
  md <- generate_metadata(infMat, fx$input$metadata, sample="sample", group="condition", outfile=out("5.metadata.csv"))
  read_csv <- function(name){
    plain_df(utils::read.csv(out(name), check.names=FALSE))
  }

  expect_identical(readRDS(out("0.counts.rds")), counts)
  expect_equal(read_csv("1.lrs.csv"), plain_df(lrs))
  expect_equal(read_csv("2.hyperedges.csv"), plain_df(hyperedges))
  expect_identical(readRDS(out("3.adj.rds")), adj)
  expect_identical(readRDS(out("4.infMat.rds")), infMat)
  expect_equal(read_csv("5.metadata.csv"), plain_df(data.frame(lapply(md, as.character), check.names=FALSE)))
})

test_that("outfile=NULL writes nothing", {
  dir <- withr::local_tempdir()
  withr::local_dir(dir)
  counts <- filter_counts(fx$input$counts, fx$input$lrdb, outfile=NULL)
  lrs <- generate_lrs_table(counts, fx$input$lrdb, outfile=NULL)
  hyperedges <- generate_hyperedges(counts, lrs, outfile=NULL)
  adj <- generate_adjacency_matrix(hyperedges, outfile=NULL)
  infMat <- generate_infMat(adj, outfile=NULL)
  md <- generate_metadata(infMat, fx$input$metadata, sample="sample", group="condition", outfile=NULL)
  priority <- quietly(prioritize_lr(lrs, adj, infMat, md, outdir=NULL))

  expect_identical(list.files(dir, recursive=TRUE, all.files=TRUE), character(0))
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
  expect_warning(run(file.path(dir, "full"), prioritize=FALSE, weights=2),
                 "priorities of an earlier run (prioritize=FALSE writes none), which are kept: priority.1.csv", fixed=TRUE)
  expect_error(run(NULL, prioritize=NA), "prioritize")
})
