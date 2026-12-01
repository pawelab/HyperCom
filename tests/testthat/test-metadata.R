test_that("generate_metadata matches handwritten, except that kept numeric and logical columns keep their type (NA for genes)", {
  infMat <- fx$output$infMat
  md <- fx$input$metadata
  md$flag <- md$UMAP_2 > 0
  keep <- fx$output$metadata.keep
  is.gene <- keep$sample == "gene"
  keep$UMAP_1 <- ifelse(is.gene, NA, suppressWarnings(as.numeric(keep$UMAP_1)))
  keep$flag <- md$flag[match(keep$cell, rownames(md))]
  kept <- generate_metadata(infMat, md, sample="sample", group="condition", keep=c("celltype", "UMAP_1", "flag"), outfile=NULL)

  expect_equal(plain_df(generate_metadata(infMat, md, sample="sample", group="condition", outfile=NULL)),
               plain_df(fx$output$metadata))
  expect_equal(plain_df(generate_metadata(infMat, md, sample="sample", outfile=NULL)),
               plain_df(fx$output$metadata.none))
  expect_equal(plain_df(kept), plain_df(keep))
  expect_type(kept$flag, "logical")
})

test_that("metadata rows follow the influence matrix and label gene nodes", {
  infMat <- fx$output$infMat
  md <- fx$input$metadata
  clean.df <- generate_metadata(infMat, md, sample="sample", group="condition", outfile=NULL)
  none.df <- generate_metadata(infMat, md, sample="sample", outfile=NULL)
  is.gene <- !clean.df$cell %in% rownames(md)
  cells <- clean.df$cell[!is.gene]

  expect_identical(colnames(clean.df), c("cell", "sample", "group"))
  expect_identical(clean.df$cell, rownames(infMat))
  expect_true(all(clean.df$sample[is.gene] == "gene" & clean.df$group[is.gene] == "gene"))
  expect_identical(as.character(clean.df$sample[!is.gene]), as.character(md[cells, "sample"]))
  expect_identical(as.character(clean.df$group[!is.gene]), md[cells, "condition"])
  expect_true(all(none.df$group[!is.gene] == "none"))
})

test_that("metadata rows outside the graph may have missing values", {
  md <- fx$input$metadata
  extra <- md[1, ]
  extra$sample <- NA
  extra$condition <- NA
  rownames(extra) <- "NOT_IN_GRAPH"
  clean.df <- generate_metadata(fx$output$infMat, rbind(md, extra), sample="sample", group="condition", outfile=NULL)

  expect_equal(plain_df(clean.df), plain_df(fx$output$metadata))
})

test_that("a kept factor column, also listed twice, labels genes as gene without a warning", {
  md <- fx$input$metadata
  md$celltype <- factor(md$celltype)

  expect_no_warning(clean.df <- generate_metadata(fx$output$infMat, md, sample="sample", group="condition", keep=c("celltype", "celltype"),
                                                  outfile=NULL))
  is.gene <- !clean.df$cell %in% rownames(md)
  expect_true(all(as.character(clean.df$celltype[is.gene]) == "gene"))
  expect_true(all(as.character(clean.df$celltype.1[is.gene]) == "gene"))
})

test_that("kept columns keep their names, and kept columns named cell or sample are renamed and keep their values", {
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

test_that("samples need 2 cells in the graph, and metadata may be a tibble with row names", {
  md <- fx$input$metadata
  md$sample <- as.character(md$sample)
  md[intersect(rownames(md), rownames(fx$output$infMat))[1], "sample"] <- "lonely"

  expect_error(generate_metadata(fx$output$infMat, md, sample="sample", outfile=NULL), "at least 2 cells.*lonely")
  tb <- suppressWarnings({x <- dplyr::as_tibble(fx$input$metadata); rownames(x) <- rownames(fx$input$metadata); x})
  expect_identical(generate_metadata(fx$output$infMat, tb, sample="sample", group="condition", outfile=NULL),
                   generate_metadata(fx$output$infMat, fx$input$metadata, sample="sample", group="condition", outfile=NULL))
})
