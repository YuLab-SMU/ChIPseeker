library(GenomicFeatures)
library(GenomicRanges)
library(GenomeInfoDb)
library(IRanges)

make_test_txdb <- function(transcripts, splicings, genes, chrominfo = NULL) {
    fn <- if (requireNamespace("txdbmaker", quietly = TRUE) &&
              exists("makeTxDb", envir = asNamespace("txdbmaker"), inherits = FALSE)) {
        get("makeTxDb", envir = asNamespace("txdbmaker"))
    } else {
        GenomicFeatures::makeTxDb
    }
    suppressWarnings(suppressMessages(fn(
        transcripts = transcripts,
        splicings = splicings,
        genes = genes,
        chrominfo = chrominfo,
        metadata = data.frame(name = "Genome", value = "test_genome")
    )))
}

build_multilocus_fixture_txdb <- function() {
    ## Covers:
    ## 1. Alt-scaffold duplicate gene G_ALT (chr22 & chr22_KI270875v1_alt, - strand)
    ##    plus distant single-locus distractor G_FAR (+85kb away on chr22, - strand)
    ## 2. Pseudoautosomal gene G_PAR (chrX & chrY, + strand)
    ## 3. Same-chromosome overlapping sense/antisense gene G_DUAL on chr1:
    ##    - tx_plus (+ strand, 10000-50000, TSS=10000), exon 2 at 35000-35600
    ##    - tx_minus (- strand, 20000-40000, TSS=40000), 35000-35600 is in intron
    tx <- data.frame(
        tx_id = 1:7,
        tx_name = c("tx_alt_main", "tx_alt_hap", "tx_far",
                    "tx_par_x", "tx_par_y", "tx_dual_plus", "tx_dual_minus"),
        tx_chrom = c("chr22", "chr22_KI270875v1_alt", "chr22",
                     "chrX", "chrY", "chr1", "chr1"),
        tx_strand = c("-", "-", "-", "+", "+", "+", "-"),
        tx_start = c(22547701L, 183358L, 22630546L,
                     500000L, 500000L, 10000L, 20000L),
        tx_end = c(22559361L, 195018L, 22644473L,
                   535000L, 535000L, 50000L, 40000L)
    )
    sp <- data.frame(
        tx_id = c(1L, 1L, 2L, 2L, 3L, 4L, 4L, 5L, 5L, 6L, 6L, 6L, 7L, 7L),
        exon_rank = c(1L, 2L, 1L, 2L, 1L, 1L, 2L, 1L, 2L, 1L, 2L, 3L, 1L, 2L),
        exon_start = c(
            22559000L, 22547701L,
            194500L,   183358L,
            22630546L,
            500000L,   534000L,
            500000L,   534000L,
            10000L,    35000L, 49500L,
            39500L,    20000L
        ),
        exon_end = c(
            22559361L, 22548200L,
            195018L,   184200L,
            22644473L,
            500500L,   535000L,
            500500L,   535000L,
            10500L,    35600L, 50000L,
            40000L,    20500L
        )
    )
    gn <- data.frame(
        tx_id = 1:7,
        gene_id = c("G_ALT", "G_ALT", "G_FAR", "G_PAR", "G_PAR", "G_DUAL", "G_DUAL")
    )
    ci <- data.frame(
        chrom = c("chr1", "chr22", "chr22_KI270875v1_alt", "chrX", "chrY"),
        length = c(1000000L, 51000000L, 300000L, 2000000L, 2000000L),
        is_circular = FALSE
    )
    make_test_txdb(tx, sp, gn, ci)
}

test_that("multi-scaffold, PAR, and overlapping dual-strand genes annotate accurately without message leak", {
    txdb <- build_multilocus_fixture_txdb()

    peaks <- GRanges(
        seqnames = c("chr22", "chr22_KI270875v1_alt", "chrY", "chr1"),
        ranges = IRanges(
            start = c(22558895L, 183800L, 534200L, 35100L),
            end   = c(22559507L, 184000L, 534400L, 35200L)
        )
    )

    ## verbose = FALSE must emit zero messages
    msgs <- character()
    pa <- withCallingHandlers(
        annotatePeak(peaks, TxDb = txdb, tssRegion = c(-3000, 3000),
                     level = "gene", addFlankGeneInfo = TRUE, verbose = FALSE),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    expect_length(msgs, 0L)

    df <- as.data.frame(pa)

    ## 1. chr22 promoter peak matches G_ALT (not 85kb-away G_FAR)
    expect_equal(as.character(df$geneId[1]), "G_ALT")
    expect_equal(as.character(df$geneChr[1]), "chr22")
    expect_equal(df$distanceToTSS[1], 0)
    expect_match(df$annotation[1], "^Promoter")
    expect_match(df$flank_geneIds[1], "G_ALT")

    ## 2. Alt-scaffold exon peak aligns to alt-scaffold coordinates (not chr22)
    expect_equal(as.character(df$geneId[2]), "G_ALT")
    expect_equal(as.character(df$geneChr[2]), "chr22_KI270875v1_alt")
    expect_equal(df$geneStart[2], 183358L)
    expect_equal(df$geneEnd[2], 195018L)
    expect_equal(df$distanceToTSS[2], 195018 - 184000)

    ## 3. chrY PAR exon peak aligns to chrY locus (not chrX)
    expect_equal(as.character(df$geneId[3]), "G_PAR")
    expect_equal(as.character(df$geneChr[3]), "chrY")
    expect_equal(df$distanceToTSS[3], 534200 - 500000)

    ## 4. Overlapping dual-strand gene on chr1: peak hits exon 2 of tx_dual_plus (+)
    ##    even though it is 5x closer to tx_dual_minus (-) TSS (4800 vs 25100).
    ##    Reported locus MUST match the + strand exon that supplied `annotation`.
    expect_match(df$annotation[4], "^Exon \\(tx_dual_plus/G_DUAL,")
    expect_equal(as.character(df$geneId[4]), "G_DUAL")
    expect_equal(as.character(df$geneStrand[4]), "+")
    expect_equal(df$geneStart[4], 10000L)
    expect_equal(df$geneEnd[4], 50000L)
    expect_equal(df$distanceToTSS[4], 35100 - 10000)

    ## Downstream callers recall multi-locus genes cleanly
    s2g <- seq2gene(peaks[1], tssRegion = c(-3000, 3000), flankDistance = 5000, TxDb = txdb)
    expect_true("G_ALT" %in% s2g)
    bio <- getBioRegion(TxDb = txdb, by = "gene", type = "start_site")
    expect_equal(length(bio), 7L)
})

test_that(".alignAnnotationFeature respects sameStrand contract on dual-strand loci", {
    features <- GRanges(
        seqnames = c("chr1", "chr1", "chr1"),
        ranges = IRanges(start = c(10000, 80000, 80000), end = c(20000, 90000, 90000)),
        strand = c("+", "-", "-"),
        gene_id = c("DUAL_SEP", "DUAL_SEP", "ONLY_NEG")
    )
    plus_peak <- GRanges("chr1", IRanges(82000, 82200), strand = "+")

    ## sameStrand = FALSE (default): ignore peak strand and match overlapping - locus
    al_ignore <- ChIPseeker:::.alignAnnotationFeature(
        plus_peak, features, index = 1L, distance = 999999,
        annotationFeatureId = "DUAL_SEP", idColumn = "gene_id",
        sameStrand = FALSE
    )
    expect_equal(al_ignore$index, 2L)
    expect_equal(al_ignore$distance, 90000 - 82200)

    ## sameStrand = TRUE on dual-strand gene: skips - locus (row 2) and aligns to + locus (row 1)
    al_strict_dual <- ChIPseeker:::.alignAnnotationFeature(
        plus_peak, features, index = 2L, distance = 999999,
        annotationFeatureId = "DUAL_SEP", idColumn = "gene_id",
        sameStrand = TRUE
    )
    expect_equal(al_strict_dual$index, 1L)
    expect_equal(al_strict_dual$distance, 82000 - 10000)

    ## sameStrand = TRUE when target gene exists ONLY on opposite (-) strand: leaves index untouched
    al_strict_neg <- ChIPseeker:::.alignAnnotationFeature(
        plus_peak, features, index = 1L, distance = 999999,
        annotationFeatureId = "ONLY_NEG", idColumn = "gene_id",
        sameStrand = TRUE
    )
    expect_equal(al_strict_neg$index, 1L)
    expect_equal(al_strict_neg$distance, 999999)
})

test_that(".ChIPseekerEnv prevents same-second TxDb collisions and refreshes on seqlevels/isActiveSeq", {
    ## 1. Two distinct in-memory TxDbs created in the same second with identical seqlevels & metadata
    tx1 <- make_test_txdb(
        transcripts = data.frame(tx_id = 1L, tx_name = "t1", tx_chrom = "chr1",
                                 tx_strand = "+", tx_start = 100L, tx_end = 500L),
        splicings = data.frame(tx_id = 1L, exon_rank = 1L, exon_start = 100L, exon_end = 500L),
        genes = data.frame(tx_id = 1L, gene_id = "GENE_ONE")
    )
    tx2 <- make_test_txdb(
        transcripts = data.frame(tx_id = 1L, tx_name = "t2", tx_chrom = "chr1",
                                 tx_strand = "+", tx_start = 9000L, tx_end = 9500L),
        splicings = data.frame(tx_id = 1L, exon_rank = 1L, exon_start = 9000L, exon_end = 9500L),
        genes = data.frame(tx_id = 1L, gene_id = "GENE_TWO")
    )

    g1 <- ChIPseeker:::getGene(tx1, by = "gene")
    g2 <- ChIPseeker:::getGene(tx2, by = "gene")
    expect_equal(as.character(mcols(g1)$gene_id), "GENE_ONE")
    expect_equal(as.character(mcols(g2)$gene_id), "GENE_TWO")

    ## 2. In-place seqlevels(txdb) <- ... invalidates cache without restarting R
    txm <- build_multilocus_fixture_txdb()
    gm_full <- ChIPseeker:::getGene(txm, by = "gene")
    expect_true("chr22_KI270875v1_alt" %in% as.character(seqnames(gm_full)))

    GenomeInfoDb::seqlevels(txm) <- c("chr1", "chr22", "chrX", "chrY")
    gm_canon <- ChIPseeker:::getGene(txm, by = "gene")
    expect_false("chr22_KI270875v1_alt" %in% as.character(seqnames(gm_canon)))
    expect_true(all(c("chrX", "chrY") %in% as.character(seqnames(gm_canon))))

    ## 3. In-place isActiveSeq(txdb)[...] <- FALSE invalidates cache even though seqlevels() is unchanged
    suppressWarnings(GenomicFeatures::isActiveSeq(txm)["chrY"] <- FALSE)
    gm_noy <- ChIPseeker:::getGene(txm, by = "gene")
    expect_false("chrY" %in% as.character(seqnames(gm_noy)))
})

test_that("issue #271 PRAME (23532) and PAR SHOX (6473) are retained and matched in hg38", {
    skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
    txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
    g_hg38 <- ChIPseeker:::getGene(txdb, by = "gene")
    expect_true(all(c("23532", "6473") %in% as.character(mcols(g_hg38)$gene_id)))

    prame_peak <- GRanges("chr22", IRanges(22558895, 22559507))
    pa <- annotatePeak(prame_peak, TxDb = txdb, level = "gene",
                       assignGenomicAnnotation = FALSE, verbose = FALSE)
    df <- as.data.frame(pa)

    expect_equal(as.character(df$geneId), "23532")
    expect_equal(as.character(df$geneChr), "chr22")
    expect_equal(df$distanceToTSS, 0)
})
