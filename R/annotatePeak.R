##' Annotate peaks with genomic features
##'
##' @description
##' This function annotates ChIP-seq peaks with genomic features including
##' nearest genes, genomic annotation (promoter, exon, intron, etc.),
##' distance to TSS, and optional gene annotation from annotation databases.
##' It can also identify flanking genes within a specified distance from peaks.
##'
##' @details
##' The function performs comprehensive peak annotation through several steps:
##'
##' 1. **Feature extraction**: Extracts gene or transcript features from the
##'    provided TxDb or EnsDb annotation object, or uses user-defined GRanges.
##'
##' 2. **Nearest feature identification**: Finds the nearest gene/transcript to
##'    each peak using \code{getNearestFeatureIndicesAndDistances}, considering
##'    strand specificity and overlap options. The \code{overlap} parameter
##'    controls whether to consider overlaps with the entire gene body ("all")
##'    or only TSS regions ("TSS").
##'
##' 3. **Distance calculation**: Computes the distance from each peak to the
##'    transcription start site (TSS) of the nearest feature, with positive
##'    values indicating downstream and negative values indicating upstream.
##'
##' 4. **Genomic annotation**: Assigns genomic feature categories (Promoter-TSS,
##'    5' UTR, 3' UTR, Exon, Intron, Downstream, Intergenic) based on the peak's
##'    location relative to gene structure. The priority order can be customized
##'    via \code{genomicAnnotationPriority}.
##'
##' 5. **Gene annotation**: Optionally adds gene identifiers (ENSEMBL, SYMBOL,
##'    GENENAME, ENTREZID) from annotation databases using the \code{annoDb}
##'    parameter.
##'
##' 6. **Flanking gene information**: Optionally identifies all genes within a
##'    specified flanking distance from each peak, providing comprehensive
##'    information about nearby genes.
##'
##' The function returns a \code{csAnno} object containing the annotated peaks
##' with all metadata columns. When \code{TxDb} is provided as a GRanges object,
##' some features (genomic annotation, gene annotation, flanking genes) are
##' disabled, and the function works with user-defined genomic features.
##'
##' @param peak peak file (BED, narrowPeak, broadPeak, etc.) or GRanges object
##'   containing genomic ranges of peaks to be annotated
##' @param tssRegion numeric vector of length 2 specifying the range of TSS region
##'   for promoter annotation. Default is c(-3000, 3000), meaning 3kb upstream and
##'   3kb downstream of TSS. Negative values indicate upstream, positive values
##'   indicate downstream
##' @param TxDb TxDb or EnsDb annotation object, or a GRanges object containing
##'   user-defined genomic features. If a GRanges object is provided, some
##'   annotation features (genomic annotation, gene annotation, flanking genes)
##'   will be disabled
##' @param level character, one of "transcript" or "gene". Determines whether to
##'   annotate peaks at the transcript level or gene level. Default is "transcript"
##' @param assignGenomicAnnotation logical, whether to assign genomic feature
##'   categories (Promoter, Exon, UTR, Intron, etc.) to peaks. Default is TRUE
##' @param genomicAnnotationPriority character vector specifying the priority order
##'   of genomic annotations when a peak overlaps multiple features. Must be a
##'   permutation of c("Promoter", "5UTR", "3UTR", "Exon", "Intron", "Downstream",
##'   "Intergenic"). Default prioritizes Promoter > 5UTR > 3UTR > Exon > Intron >
##'   Downstream > Intergenic
##' @param annoDb character, name of annotation database package (e.g., "org.Hs.eg.db")
##'   to add gene identifiers (ENSEMBL, SYMBOL, GENENAME, ENTREZID). If NULL,
##'   only gene IDs from TxDb will be included. Default is NULL
##' @param addFlankGeneInfo logical, whether to identify and include all flanking
##'   genes within the specified distance from each peak. If TRUE, adds
##'   flank_geneIds and flank_gene_distances columns. Default is FALSE
##' @param flankDistance numeric, distance (in base pairs) to extend on both sides
##'   of each peak when searching for flanking genes. Only used when
##'   addFlankGeneInfo=TRUE. Default is 5000
##' @param sameStrand logical, whether to only consider genes/transcripts on the
##'   same strand as the peak when finding nearest features. If FALSE, searches
##'   both strands. Default is FALSE
##' @param ignoreOverlap logical, whether to ignore overlaps between peaks and
##'   TSS/features when finding the nearest gene. If FALSE, overlapping features
##'   will be prioritized. Default is FALSE
##' @param ignoreUpstream logical, if TRUE, only annotate genes at the 3' end
##'   (downstream) of the peak. This restricts annotation to genes that come
##'   after the peak. Default is FALSE
##' @param ignoreDownstream logical, if TRUE, only annotate genes at the 5' end
##'   (upstream) of the peak. This restricts annotation to genes that come before
##'   the peak. Default is FALSE
##' @param overlap character, one of "TSS" or "all". Determines how overlaps are
##'   detected: "TSS" only considers overlaps with the TSS point (transcription
##'   start site), while "all" considers overlaps with any part of the gene/transcript
##'   body. When overlap="all", any gene overlapping the peak will be reported as
##'   the nearest gene, regardless of whether the overlap is at the TSS region.
##'   Default is "TSS"
##' @param verbose logical, whether to print progress messages during annotation.
##'   Default is TRUE
##' @param columns character vector, names of columns to retrieve from the annotation
##'   database specified by annoDb. Common values include "ENTREZID", "ENSEMBL",
##'   "SYMBOL", "GENENAME". Default is c("ENTREZID", "ENSEMBL", "SYMBOL", "GENENAME")
##' @return A \code{csAnno} object containing the annotated peaks. The main
##'   annotation data is stored in the \code{anno} slot (a GRanges object) with
##'   the following metadata columns:
##'
##'   \itemize{
##'     \item All original columns from the input peak file/GRanges object
##'     \item \code{annotation}: Genomic feature category of the peak. Possible
##'       values are Promoter-TSS, 5' UTR, 3' UTR, Exon, Intron, Downstream, and
##'       Intergenic. Only present if \code{assignGenomicAnnotation=TRUE}
##'     \item \code{geneChr}: Chromosome of the nearest gene/transcript
##'     \item \code{geneStart}: Start position of the nearest gene/transcript
##'     \item \code{geneEnd}: End position of the nearest gene/transcript
##'     \item \code{geneLength}: Length of the nearest gene/transcript
##'     \item \code{geneStrand}: Strand of the nearest gene/transcript ("+" or "-")
##'     \item \code{geneId}: Gene identifier (Entrez ID for TxDb, or gene_id for EnsDb)
##'     \item \code{transcriptId}: Transcript identifier (only when \code{level="transcript"})
##'     \item \code{distanceToTSS}: Distance from peak to the transcription start site
##'       (TSS) of the nearest gene. Positive values indicate downstream, negative
##'       values indicate upstream. Distance is 0 for overlapping peaks
##'     \item \code{ENSEMBL}: Ensembl gene ID (only if \code{annoDb} is provided)
##'     \item \code{SYMBOL}: Gene symbol (only if \code{annoDb} is provided)
##'     \item \code{GENENAME}: Full gene name (only if \code{annoDb} is provided)
##'     \item \code{ENTREZID}: Entrez gene ID (only if \code{annoDb} is provided and
##'       requested in \code{columns})
##'     \item \code{flank_geneIds}: Semicolon-separated list of all flanking gene IDs
##'       within the specified distance (only if \code{addFlankGeneInfo=TRUE})
##'     \item \code{flank_gene_distances}: Semicolon-separated list of distances
##'       from the peak to each flanking gene. A distance of 0 means that the
##'       peak overlaps the feature range; at \code{level="transcript"} the
##'       feature is the whole transcript, so peaks inside a transcript body
##'       get 0 even when their distance to the TSS is not 0. For
##'       non-overlapping peaks the signed distance to the feature's TSS is
##'       reported (positive = downstream, negative = upstream)
##'     \item \code{flank_txIds}: Semicolon-separated list of all flanking transcript
##'       IDs (only if \code{addFlankGeneInfo=TRUE} and \code{level="transcript"})
##'   }
##'
##'   The \code{csAnno} object also contains slots for:
##'   \itemize{
##'     \item \code{tssRegion}: The TSS region used for annotation
##'     \item \code{level}: The annotation level ("transcript" or "gene")
##'     \item \code{hasGenomicAnnotation}: Whether genomic annotation was assigned
##'     \item \code{detailGenomicAnnotation}: Detailed annotation matrix (if available)
##'     \item \code{annoStat}: Annotation statistics
##'     \item \code{peakNum}: Total number of peaks
##'   }
##' @import BiocGenerics S4Vectors GenomeInfoDb
##' @examples
##' \dontrun{
##' require(TxDb.Hsapiens.UCSC.hg19.knownGene)
##' txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
##' peakfile <- system.file("extdata", "sample_peaks.txt", package="ChIPseeker")
##' peakAnno <- annotatePeak(peakfile, tssRegion=c(-3000, 3000), TxDb=txdb)
##' peakAnno
##' }
##' @seealso \code{\link{plotAnnoBar}} \code{\link{plotAnnoPie}} \code{\link{plotDistToTSS}}
##' @export
##' @author G Yu
annotatePeak <- function(peak,
                         tssRegion=c(-3000, 3000),
                         TxDb=NULL,
                         level = "transcript",
                         assignGenomicAnnotation=TRUE,
                         genomicAnnotationPriority = c("Promoter", "5UTR", "3UTR", "Exon", "Intron", "Downstream", "Intergenic"),
                         annoDb=NULL,
                         addFlankGeneInfo=FALSE,
                         flankDistance=5000,
                         sameStrand = FALSE,
                         ignoreOverlap=FALSE,
                         ignoreUpstream=FALSE,
                         ignoreDownstream=FALSE,
                         overlap = "TSS",
                         verbose=TRUE,
                         columns=c("ENTREZID", "ENSEMBL", "SYMBOL", "GENENAME")) {

    is_GRanges_of_TxDb <- FALSE
    if (is(TxDb, "GRanges")) {
        is_GRanges_of_TxDb <- TRUE
        assignGenomicAnnotation <- FALSE
        annoDb <- NULL
        addFlankGeneInfo <- FALSE
        message("#\n#.. 'TxDb' is a self-defined 'GRanges' object...\n#")
        message("#.. Some parameters of 'annotatePeak' will be disable,")
        message("#.. including:")
        message("#..\tlevel, assignGenomicAnnotation, genomicAnnotationPriority,")
        message("#..\tannoDb, addFlankGeneInfo and flankDistance.")
        message("#\n#.. Some plotting functions are designed for visualizing genomic annotation")
        message("#.. and will not be available for the output object.\n#")
    }

    if (is_GRanges_of_TxDb) {
        level <- "USER_DEFINED"
    } else {
        level <- match.arg(level, c("transcript", "gene"))
    }

    if (assignGenomicAnnotation && all(genomicAnnotationPriority %in% c("Promoter", "5UTR", "3UTR", "Exon", "Intron", "Downstream", "Intergenic")) == FALSE) {
        stop('genomicAnnotationPriority should be any order of c("Promoter", "5UTR", "3UTR", "Exon", "Intron", "Downstream", "Intergenic")')
    }

    if ( is(peak, "GRanges") ){
        ## this test will be TRUE
        ## when peak is an instance of class/subclass of "GRanges"
        input <- "gr"
        peak.gr <- peak
    } else {
        input <- "file"
        peak.gr <- loadPeak(peak, verbose)
    }

    peakNum <- length(peak.gr)

    if (verbose)
        cat(">> preparing features information...\t\t",
            format(Sys.time(), "%Y-%m-%d %X"), "\n")

    if (is_GRanges_of_TxDb) {
        features <- TxDb
    } else {
        TxDb <- loadTxDb(TxDb)

        if (level=="transcript") {
            features <- getGene(TxDb, by="transcript", verbose=verbose)
        } else {
            features <- getGene(TxDb, by="gene", verbose=verbose)
        }
    }
    ## An empty input returns an empty annotation. The nearest feature lookup
    ## below and the flank/annotation steps after it are not defined for zero
    ## peaks and used to fail with unrelated errors ("Error: invalid
    ## subscript", "replacement has 1 row, data has 0").
    if (peakNum == 0) {
        anno <- peak.gr
        anno@seqinfo <- seqinfo(TxDb)[seqlevels(anno)]

        detail <- data.frame(genic = logical(0), Intergenic = logical(0),
                             Promoter = logical(0), fiveUTR = logical(0),
                             threeUTR = logical(0), Exon = logical(0),
                             Intron = logical(0), downstream = logical(0),
                             distal_intergenic = logical(0))
        annoStat <- data.frame(Feature = factor(character(0)),
                               Frequency = numeric(0))

        return(new("csAnno", anno = anno,
                    tssRegion = tssRegion,
                    level = level,
                    hasGenomicAnnotation = assignGenomicAnnotation,
                    detailGenomicAnnotation = detail,
                    annoStat = annoStat,
                    peakNum = peakNum))
    }

    if (verbose)
        cat(">> identifying nearest features...\t\t",
            format(Sys.time(), "%Y-%m-%d %X"), "\n")

    ## nearest features
    idx.dist <- getNearestFeatureIndicesAndDistances(peak.gr, features,
                                                     sameStrand, ignoreOverlap,
                                                     ignoreUpstream,ignoreDownstream,
                                                     overlap=overlap)

    if (verbose)
        cat(">> calculating distance from peak to TSS...\t",
            format(Sys.time(), "%Y-%m-%d %X"), "\n")
    ## distance
    distance <- idx.dist$distance

    ## update peak, remove un-map peak if exists.
    peak.gr <- idx.dist$peak

    n.dropped <- peakNum - length(peak.gr)
    if (n.dropped > 0) {
        warning(n.dropped, " of ", peakNum, " peaks were dropped, ",
                "since no feature of 'TxDb' can be found for them. ",
                "This usually happens for peaks located on contigs/scaffolds ",
                "that carry no gene, or when the seqlevels style of the peaks ",
                "does not match the one of 'TxDb'.",
                call. = FALSE)
    }

    ## nothing left to annotate: report the most common cause instead of
    ## failing later on with an unrelated error (issue #238)
    if (peakNum > 0 && length(peak.gr) == 0) {
        stop("all ", peakNum, " peaks were dropped, so there is nothing to ",
             "annotate. None of the seqlevels of 'peak' matches the seqlevels ",
             "of 'TxDb' (e.g. 'chr1' versus 'NC_000001.11'). Check the style ",
             "of both with GenomeInfoDb::seqlevelsStyle(seqlevels(x)) and align ",
             "them with GenomeInfoDb::seqlevelsStyle(peak) <- 'UCSC' when one ",
             "side uses '1' and the other 'chr1'; names such as ",
             "'NC_000001.11' are not mapped automatically and have to be ",
             "renamed explicitly, for example seqlevels(peak) <- ",
             "sub('^NC_0*(\\\\d+)\\\\..*$', 'chr\\\\1', seqlevels(peak)).",
             call. = FALSE)
    }

    ## annotation
    if (assignGenomicAnnotation == TRUE) {
        if (verbose)
            cat(">> assigning genomic annotation...\t\t",
                format(Sys.time(), "%Y-%m-%d %X"), "\n")

        anno <- getGenomicAnnotation(peak.gr, distance, tssRegion, TxDb, level, genomicAnnotationPriority, sameStrand=sameStrand)
        annotation <- anno[["annotation"]]
        detailGenomicAnnotation <- anno[["detailGenomicAnnotation"]]

        ## The genomic annotation comes from the overlapping
        ## exon/intron/UTR feature, while nearestFeatures is obtained
        ## independently from the TSS distance.  Overlapping genes or isoforms
        ## can therefore make the annotation text and the gene/transcript
        ## columns refer to different features (issue #252).  Reuse the feature
        ## that supplied the annotation whenever its id is available and
        ## recalculate its TSS distance, so that all feature level fields stay
        ## consistent.
        if (level == "transcript") {
            aligned <- .alignTranscriptAnnotation(
                peak.gr, features, idx.dist$index, distance,
                anno[["annotationFeatureId"]],
                annotationFeatureChr = anno[["annotationFeatureChr"]],
                annotationFeatureStrand = anno[["annotationFeatureStrand"]],
                sameStrand = sameStrand
            )
        } else if (level == "gene") {
            aligned <- .alignAnnotationFeature(
                peak.gr, features, idx.dist$index, distance,
                anno[["annotationFeatureGene"]], idColumn = "gene_id",
                annotationFeatureChr = anno[["annotationFeatureChr"]],
                annotationFeatureStrand = anno[["annotationFeatureStrand"]],
                sameStrand = sameStrand
            )
        } else {
            aligned <- NULL
        }

        if (!is.null(aligned)) {
            idx.dist$index <- aligned$index
            distance <- aligned$distance
        }
    } else {
        annotation <- NULL
        detailGenomicAnnotation <- NULL
    }

    ## append annotation to peak.gr
    if (!is.null(annotation))
        mcols(peak.gr)[["annotation"]] <- annotation


    has_nearest_idx <- which(idx.dist$index <= length(features))
    nearestFeatures <- features[idx.dist$index[has_nearest_idx]]

    ## duplicated names since more than 1 peak may annotated by only 1 gene
    names(nearestFeatures) <- NULL
    nearestFeatures.df <- as.data.frame(nearestFeatures)
    if (is_GRanges_of_TxDb) {
        colnames(nearestFeatures.df)[1:5] <- c("geneChr", "geneStart", "geneEnd",
                                          "geneLength", "geneStrand")
    } else if (level == "transcript") {
        if (is(TxDb, "EnsDb")) {
            nearestFeatures.df <- nearestFeatures.df[, c("seqnames", "start",
                                                         "end", "width",
                                                         "strand", "gene_id",
                                                         "tx_id", "tx_biotype"),
                                                     drop = FALSE]
            colnames(nearestFeatures.df) <- c(
                "geneChr", "geneStart", "geneEnd", "geneLength", "geneStrand",
                "geneId", "transcriptId", "transcriptBiotype")
        } else {
            colnames(nearestFeatures.df) <- c("geneChr", "geneStart", "geneEnd",
                                              "geneLength", "geneStrand",
                                              "geneId", "transcriptId")
            nearestFeatures.df$geneId <- TXID2EG(
                as.character(nearestFeatures.df$geneId), geneIdOnly=TRUE)
        }
    } else {
        if (is(TxDb, "EnsDb")) {
            nearestFeatures.df <- nearestFeatures.df[, c("seqnames", "start",
                                                         "end", "width",
                                                         "strand", "gene_id",
                                                         "gene_biotype"),
                                                     drop = FALSE]
            colnames(nearestFeatures.df) <- c("geneChr", "geneStart", "geneEnd",
                                              "geneLength", "geneStrand",
                                              "geneId", "geneBiotype")
        } else
            colnames(nearestFeatures.df) <- c("geneChr", "geneStart", "geneEnd",
                                              "geneLength", "geneStrand",
                                              "geneId")
    }

    for(cn in colnames(nearestFeatures.df)) {
        v <- nearestFeatures.df[[cn]]
        ## as.data.frame() returns 'seqnames' and 'strand' as factors; assigning
        ## a factor into mcols() drops the class and keeps only the integer
        ## codes, so that geneChr/geneStrand were reported as integers
        ## (e.g. 1/2 instead of +/−). Turn factors into characters first.
        ## see issues #233, #247, #252
        if (is.factor(v)) v <- as.character(v)
        mcols(peak.gr)[[cn]][has_nearest_idx] <- unlist(v)
    }

    mcols(peak.gr)[["distanceToTSS"]] <- distance

    if (!is.null(annoDb)) {
        if (verbose)
            cat(">> adding gene annotation...\t\t\t",
                format(Sys.time(), "%Y-%m-%d %X"), "\n")
        .idtype <- IDType(TxDb)
        if (length(.idtype) == 0 || is.na(.idtype) || is.null(.idtype)) {
            n <- length(peak.gr)
            if (n > 100)
                n <- 100
            sampleID <- peak.gr$geneId[1:n]

            if (all(grepl('^ENS', sampleID))) {
                .idtype <- "Ensembl Gene ID"
            } else if (all(grepl('^\\d+$', sampleID))) {
                .idtype <- "Entrez Gene ID"
            } else {
                warning("Unknown ID type, gene annotation will not be added...")
                .idtype <- NA
            }
        }

        if (!is.na(.idtype)) {
            peak.gr %<>% addGeneAnno(annoDb, .idtype, columns)
        }
    }

    if (addFlankGeneInfo == TRUE) {
        if (verbose)
            cat(">> adding flank feature information from peaks...\t",
                format(Sys.time(), "%Y-%m-%d %X"), "\n")

        flankInfo <- getAllFlankingGene(peak.gr, features, level, flankDistance)

        if (level == "transcript") {
            mcols(peak.gr)[["flank_txIds"]] <- NA
            mcols(peak.gr)[["flank_txIds"]][flankInfo$peakIdx] <- flankInfo$flank_txIds
        }

        mcols(peak.gr)[["flank_geneIds"]] <- NA
        mcols(peak.gr)[["flank_gene_distances"]] <- NA

        mcols(peak.gr)[["flank_geneIds"]][flankInfo$peakIdx] <- flankInfo$flank_geneIds
        mcols(peak.gr)[["flank_gene_distances"]][flankInfo$peakIdx] <- flankInfo$flank_gene_distances

    }

    if (!is_GRanges_of_TxDb) {
        if(verbose)
            cat(">> assigning chromosome lengths\t\t\t",
                format(Sys.time(), "%Y-%m-%d %X"), "\n")

        peak.gr@seqinfo <- seqinfo(TxDb)[names(seqlengths(peak.gr))]
    }

    if(verbose)
        cat(">> done...\t\t\t\t\t",
            format(Sys.time(), "%Y-%m-%d %X"), "\n")

    if (assignGenomicAnnotation) {
        res <- new("csAnno",
                   anno = peak.gr,
                   tssRegion = tssRegion,
                   level=level,
                   hasGenomicAnnotation = TRUE,
                   detailGenomicAnnotation=detailGenomicAnnotation,
                   annoStat=getGenomicAnnoStat(peak.gr),
                   peakNum=peakNum
                   )
    } else {
        res <- new("csAnno",
                   anno = peak.gr,
                   tssRegion = tssRegion,
                   level=level,
                   hasGenomicAnnotation = FALSE,
                   peakNum=peakNum
                   )
    }

    return(res)
}


##' dropAnno
##'
##' drop annotation exceeding distanceToTSS_cutoff
##' @title dropAnno
##' @param csAnno output of annotatePeak
##' @param distanceToTSS_cutoff distance to TSS cutoff
##' @return csAnno object
##' @export
##' @author Guangchuang Yu
dropAnno <- function(csAnno, distanceToTSS_cutoff=10000) {
    idx <- which(abs(mcols(csAnno@anno)[["distanceToTSS"]]) < distanceToTSS_cutoff)
    csAnno@anno <- csAnno@anno[idx]
    csAnno@peakNum <- length(idx)
    if (csAnno@hasGenomicAnnotation) {
        csAnno@annoStat <- getGenomicAnnoStat(csAnno@anno)
        csAnno@detailGenomicAnnotation = csAnno@detailGenomicAnnotation[idx,]
    }
    csAnno
}
