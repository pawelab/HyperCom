# Argument checks: what HyperCom, its steps and score_hypercom accept, what they stop on (and with which message) and what they
# warn about.

test_that("threads must be one whole number of at least 1 and is capped at the available cores with a warning", {
  expect_error(run_priority(threads=NA), "threads")
  expect_error(run_priority(threads=c(2, 4)), "threads")
  expect_error(run_priority(threads="two"), "threads")
  expect_error(run_priority(threads=0), "at least 1")
  expect_error(run_priority(threads=-3), "at least 1")
  expect_warning(priority <- run_priority(threads=1e10), paste0("available cores: using ", parallelly::availableCores()))
  expect_handwritten(priority, fx$output$priority["1"])
})

test_that("HyperCom checks its arguments before any step runs, and weights that print alike stop", {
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
  expect_error(run(weights=numeric(0)), "weights is empty: give at least one weight of at least 0, e.g. weights=1 or c(1, 0.5)", fixed=TRUE)
  expect_error(run(weights=c(0.3, 0.1 + 0.2)), "weights must differ")
  expect_error(run(infmat.method="qr"), "infmat.method must be one of")
  expect_error(run(r=2), "r must be one number")
  expect_false(dir.exists(file.path(dir, "run")))
  expect_error(run_priority(weights=c(0.3, 0.1 + 0.2)), "weights must differ")
})

test_that("score_hypercom needs both or neither of ligand and receptors, and one ligand", {
  md <- fx$output$metadata

  expect_error(score_hypercom(fx$output$infMat, md, receptors="Sdc4"), "both ligand and receptors")
  expect_error(score_hypercom(fx$output$infMat, md, ligand="Thbs1"), "both ligand and receptors")
  expect_error(score_hypercom(fx$output$infMat, md, ligand=c("Thbs1", "Tgfb1"), receptors="Sdc4"), "one gene")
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

test_that("threads=NULL uses one thread per physical core, never more than the available cores", {
  threads <- HyperCom:::get_threads()

  expect_gte(threads, 1)
  expect_lte(threads, parallelly::availableCores())
  expect_equal(HyperCom:::get_threads(1), 1)
  expect_lte(HyperCom:::physical_cores(), parallel::detectCores())
})
