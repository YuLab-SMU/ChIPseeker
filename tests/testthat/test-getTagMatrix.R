library(ChIPseeker)
library(TxDb.Hsapiens.UCSC.hg19.knownGene)

context("test getTagMatrix() and related functions")

test_that("getBioRegion function", {
  
  # test three kinds of regions derived from getBioRegion()
  txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
  
  gene_start <- getBioRegion(TxDb = txdb,
                             upstream = 1000,
                             downstream = 1000,
                             by = 'gene',
                             type = "start_site")
  expect_is(gene_start,"GRanges")
  
  gene_end <- getBioRegion(TxDb = txdb,
                           upstream = 1000,
                           downstream = 1000,
                           by = 'gene',
                           type = "end_site")
  expect_is(gene_end,"GRanges")
  
  gene_body <- getBioRegion(TxDb = txdb,
                            upstream = 1000,
                            downstream = 1000,
                            by = 'gene',
                            type = "body")
  expect_is(gene_body,"GRanges")
  
  })

test_that("getPromoters functions",{
  
  # test two kinds of regions derived from getPromoters
  txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
  
  gene <- getPromoters(TxDb=txdb,
                       upstream=1000,
                       downstream=1000,
                       by = "gene")
  
  transcript <- getPromoters(TxDb=txdb,
                             upstream=1000,
                             downstream=1000,
                             by = "transcript")
  
  expect_is(gene,"GRanges")
  expect_is(transcript,"GRanges")
  
})

test_that("makeBioRegionFromGranges function",{
  
  # we consider transcript region as enhancer region
  # and make self-made granges object
  # they can be the same in the form of granges object
  txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
  enhancer <- transcripts(txdb)[1:5000,]
  
  ## we test three kinds of region, start_site, end_site and body
  enhancer_body <- makeBioRegionFromGranges(gr = enhancer,
                                            by = "enhancer",
                                            type = "body")
  
  enhancer_start <- makeBioRegionFromGranges(gr = enhancer,
                                             by = "enhancer",
                                             type = "start_site",
                                             upstream = 1000,
                                             downstream = 1000)
  
  enhancer_end <- makeBioRegionFromGranges(gr = enhancer,
                                           by = "enhancer",
                                           type = "end_site",
                                           upstream = 1000,
                                           downstream = 1000)
  
  expect_is(enhancer_body,"GRanges")
  expect_is(enhancer_start,"GRanges")
  expect_is(enhancer_end,"GRanges")
  
  ## test the label
  expect_equal(attr(enhancer_body,'label'),c("enhancer_SS","enhancer_TS"))
  expect_equal(attr(enhancer_start,'label'),"enhancer_SS")
  expect_equal(attr(enhancer_end,'label'),"enhancer_TS")
  
})

test_that("getTagMatrix function for single peak file",{
  
  peak <- getSampleFiles()[[4]]
  txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
  
  # make the window by getBioRegion()
  gene_start <- getBioRegion(TxDb = txdb,
                             upstream = 1000,
                             downstream = 1000,
                             by = 'gene',
                             type = "start_site")
  
  # make the window by makeBioRegionFromGranges()
  enhancer <- transcripts(txdb)[1:5000,]
  
  enhancer_body <- makeBioRegionFromGranges(gr = enhancer,
                                            by = "enhancer",
                                            type = "body")
  
  # test input window parameter
  mt1 <- getTagMatrix(peak = peak,
                      windows = gene_start,
                      weightCol = "V5")
  
  expect_is(mt1, "matrix")
  
  # without extending flank
  mt2_1 <- getTagMatrix(peak = peak,
                        windows = enhancer_body,
                        weightCol = "V5",
                        nbin = 800)
  
  expect_is(mt2_1, "matrix")
  
  # extend flank by rel object
  mt2_2 <- getTagMatrix(peak = peak,
                        windows = enhancer_body,
                        weightCol = "V5",
                        upstream = rel(0.2),
                        downstream = rel(0.2),
                        nbin = 800)
  
  expect_is(mt2_2, "matrix")
  
  # extend flank by actual number
  mt2_3 <- getTagMatrix(peak = peak,
                        windows = enhancer_body,
                        weightCol = "V5",
                        upstream = 1000,
                        downstream = 1000,
                        nbin = 800)
  
  expect_is(mt2_3, "matrix")
  
  # test input without window parameter 
  
  # make window through txdb object
  mt3 <- getTagMatrix(peak = peak,
                      weightCol = "V5",
                      TxDb = txdb,
                      by = "gene",
                      type = "start_site",
                      upstream = 3000,
                      downstream = 3000)
  
  expect_is(mt3, "matrix")
  
  # make window through self-made grange object
  mt4 <- getTagMatrix(peak = peak,
                      weightCol = "V5",
                      TxDb = enhancer,
                      by = "gene",
                      type = "start_site",
                      upstream = 1000,
                      downstream = 1000)
  
  expect_is(mt4, "matrix")
  
  # without extending flank
  mt5_1 <- getTagMatrix(peak = peak,
                        weightCol = "V5",
                        TxDb = txdb,
                        by = "gene",
                        type = "body",
                        nbin = 800)
  
  expect_is(mt5_1, "matrix")
  
  # extend flank by rel object
  mt5_2 <- getTagMatrix(peak = peak,
                        TxDb = enhancer,
                        weightCol = "V5",
                        by = "enhancer",
                        type = "body",
                        upstream = rel(0.2),
                        downstream = rel(0.2),
                        nbin = 800)
  
  expect_is(mt5_2, "matrix")
  
  # extend flank by actual number
  mt5_3 <- getTagMatrix(peak = peak,
                        TxDb = txdb,
                        weightCol = "V5",
                        by = "gene",
                        type = "body",
                        upstream = 1000,
                        downstream = 1000,
                        nbin = 800)
  
  expect_is(mt5_3, "matrix")
  
})

make_issue236_case <- function(type = c("site", "body")) {
  type <- match.arg(type)
  peak_seqlevels <- c("chr1", "chr2", "chr10")
  peak_starts <- c(101L, 201L, 301L)

  if (type == "site") {
    peak <- GenomicRanges::GRanges(
      seqnames = S4Vectors::Rle(factor(peak_seqlevels,
                                      levels = peak_seqlevels)),
      ranges = IRanges::IRanges(peak_starts, width = 5L),
      strand = "*"
    )
    S4Vectors::mcols(peak)$weight <- c(1, 2, 10)

    window_index <- c(1L, 3L, 2L)
    window_seqlevels <- peak_seqlevels[window_index]
    windows <- GenomicRanges::GRanges(
      seqnames = S4Vectors::Rle(factor(window_seqlevels,
                                      levels = window_seqlevels)),
      ranges = IRanges::IRanges(peak_starts[window_index], width = 5L),
      strand = "+"
    )
    attr(windows, "type") <- "start_site"
    attr(windows, "upstream") <- 2
    attr(windows, "downstream") <- 2
    attr(windows, "label") <- "center"
  } else {
    peak <- GenomicRanges::GRanges(
      seqnames = S4Vectors::Rle(factor(peak_seqlevels,
                                      levels = peak_seqlevels)),
      ranges = IRanges::IRanges(peak_starts, width = 20L),
      strand = "*"
    )
    S4Vectors::mcols(peak)$weight <- c(1, 2, 10)

    window_index <- rep(c(1L, 3L, 2L), each = 2L)
    window_seqlevels <- peak_seqlevels[window_index]
    windows <- GenomicRanges::GRanges(
      seqnames = S4Vectors::Rle(factor(window_seqlevels,
                                      levels = unique(window_seqlevels))),
      ranges = IRanges::IRanges(
        peak_starts[window_index] + rep(c(0L, 10L), 3L),
        width = 10L
      ),
      strand = "+"
    )
    attr(windows, "type") <- "body"
    attr(windows, "upstream") <- 0
    attr(windows, "downstream") <- 0
    attr(windows, "label") <- c("SS", "TS")
  }

  attr(windows, "by") <- "issue236_demo"
  list(peak = peak, windows = windows)
}

test_that("getTagMatrix keeps site windows aligned across seqlevel orders", {
  case <- make_issue236_case("site")

  tag_matrix <- getTagMatrix(
    peak = case$peak,
    windows = case$windows,
    weightCol = "weight",
    verbose = FALSE,
    ignore_strand = TRUE
  )

  expect_equal(unname(rowSums(tag_matrix)), c(5, 50, 10))
})

test_that("getTagMatrix keeps body windows aligned across seqlevel orders", {
  case <- make_issue236_case("body")

  tag_matrix <- getTagMatrix(
    peak = case$peak,
    windows = case$windows,
    weightCol = "weight",
    nbin = 5,
    verbose = FALSE,
    ignore_strand = TRUE
  )

  expect_equal(
    unname(rowSums(tag_matrix)),
    c(5, 5, 50, 50, 10, 10)
  )
})

test_that("flankBinLayout keeps sub-1kb flanks and the body non-empty", {
  ## issue #250: a flank shorter than 1kb used to get zero columns, which
  ## made the binning code divide by zero
  expect_true(all(flankBinLayout(50, 500, 500) > 0))
  expect_equal(sum(flankBinLayout(50, 500, 500)), 50)

  ## 1kb of extension adds 10% bins
  expect_equal(unname(flankBinLayout(1200, 1000, 1000)), c(100, 1000, 100))

  ## without flank extension all columns belong to the body
  expect_equal(unname(flankBinLayout(50, 0, 0)), c(0, 50, 0))
})

test_that("body binning works with a sub-1kb flank extension", {
  ## issue #250: upstream = downstream = 500 crashed with
  ## "Error in cursor:(cursor + seq - 1) : result would be too long a vector"
  txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
  peak <- getSampleFiles()[[4]]

  mt <- getTagMatrix(peak = peak, TxDb = txdb, by = "gene", type = "body",
                     nbin = 50, upstream = 500, downstream = 500,
                     ignore_strand = TRUE, verbose = FALSE)

  expect_is(mt, "matrix")
  expect_equal(ncol(mt), 55)
  expect_false(anyNA(mt))

  layout <- flankBinLayout(ncol(mt), 500, 500)
  expect_equal(unname(layout), c(2, 51, 2))
})

test_that("x-axis breaks follow the tag matrix layout", {
  scale <- flankScale(55, 500, 500, c("TSS", "TTS"))

  expect_equal(scale$tss, 2)
  expect_equal(scale$tts, 53)
  expect_equal(length(scale$breaks), length(scale$labels))
  expect_true(all(scale$breaks >= 1 & scale$breaks <= 55))
})

test_that("plotAvgProf tells which xlim matches the tag matrix", {
  ## issue #240: xlim defines the x-axis coordinates, so its width has to match
  ## the number of columns of the tag matrix; the old message
  ## ("please specify appropreate xcoordinations...") gave no hint
  m <- matrix(seq_len(21), nrow = 1)
  attr(m, "type") <- "start_site"

  expect_error(plotAvgProf(m, xlim = c(-2000, 2000)),
               "has to match the 21 columns")
  expect_error(plotAvgProf(m, xlim = c(-2000, 2000)), "x-axis coordinates")

  ## both coordinate systems are accepted for a matrix with one column per bp
  expect_s3_class(plotAvgProf(m, xlim = c(1, 21)), "ggplot")
  expect_s3_class(plotAvgProf(m, xlim = c(-10, 10)), "ggplot")
})

test_that("plotPeakProf2 works with a sub-1kb flank extension", {
  ## issue #250 was reported for plotPeakProf2(): the x-axis breaks have to
  ## match the columns of the tag matrix
  txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
  peak <- getSampleFiles()[[4]]

  p <- plotPeakProf2(peak, TxDb = txdb, type = "body", by = "gene",
                     nbin = 50, upstream = 500, downstream = 500,
                     verbose = FALSE)

  expect_s3_class(p, "ggplot")
  expect_silent(b <- ggplot2::ggplot_build(p))

  x <- b$layout$panel_params[[1]]$x
  expect_equal(x$get_limits(), c(1, 55))
  expect_equal(x$get_breaks(), c(1, 2, 14, 27, 40, 53, 55))
  expect_equal(x$get_labels(),
               c("-500bp", "TSS", "25%", "50%", "75%", "TTS", "500bp"))
})

test_that("unbinned tag matrices report unusable windows", {
    peak <- GRanges("chr1", IRanges(c(1, 8), c(5, 10)))
    windows <- GRanges("chr1", IRanges(c(1, 7), c(4, 10)))
    mismatched <- GRanges("1", IRanges(c(1, 7), c(4, 10)))

    expect_error(
        suppressWarnings(ChIPseeker:::getTagMatrix.internal(peak, windows = mismatched)),
        "Check chromosome names"
    )
    expect_error(
        ChIPseeker:::getTagMatrix.internal(peak, windows = windows[0]),
        "No windows"
    )
    expect_equal(
        unname(ChIPseeker:::getTagMatrix.internal(peak, windows = windows)),
        rbind(c(1, 1, 1, 1), c(0, 1, 1, 1))
    )
})
