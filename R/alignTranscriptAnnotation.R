##' Align the reported feature with the feature that supplied the annotation
##'
##' `annotationFeatureId` holds the id (transcript or gene, depending on
##' `idColumn`) of the region that produced the exon/intron/UTR annotation, see
##' `getGenomicAnnotation.internal()`.  The index and the distance of those
##' entries are moved to that feature and the distance to its TSS is
##' recalculated, so that annotation and the reported feature columns describe
##' the same feature (issue #252).
##'
##' @param peak.gr GRanges of the annotated peaks
##' @param features GRanges of the features reported by annotatePeak()
##' @param index integer vector of nearest feature indices
##' @param distance numeric vector of distances to the nearest TSS
##' @param annotationFeatureId character vector of feature ids, `NA` where the
##'   annotation does not come from an exon/intron/UTR hit
##' @param idColumn character, name of the mcols column of `features` holding
##'   the feature ids (`"tx_id"` or `"gene_id"`)
##' @param annotationFeatureChr optional character vector of hit chromosome names
##' @param annotationFeatureStrand optional character vector of hit strands
##' @param sameStrand logical, whether strand matching is enforced
##' @return list with the aligned `index` and `distance`
##' @noRd
##' @author G Yu
.alignAnnotationFeature <- function(peak.gr, features, index, distance,
                                    annotationFeatureId, idColumn,
                                    annotationFeatureChr = NULL,
                                    annotationFeatureStrand = NULL,
                                    sameStrand = FALSE) {
    if (is.null(annotationFeatureId) ||
        !idColumn %in% colnames(mcols(features))) {
        return(list(index = index, distance = distance))
    }

    feat_ids <- as.character(mcols(features)[[idColumn]])
    target_ids <- as.character(annotationFeatureId)
    has_target <- which(!is.na(target_ids))
    if (length(has_target) == 0L) {
        return(list(index = index, distance = distance))
    }

    feat_chr <- as.character(seqnames(features))
    feat_strand <- as.character(strand(features))
    featureIdx <- rep(NA_integer_, length(target_ids))

    ## 1. Exact primary-key match on (id, chr, strand) of the hit feature
    ##    (issues #252, #271). In `genes(TxDb, single.strand.genes.only=FALSE)`,
    ##    `(gene_id, seqnames, strand)` uniquely identifies each locus.
    if (!is.null(annotationFeatureChr) && !is.null(annotationFeatureStrand)) {
        key3_feat <- paste(feat_ids, feat_chr, feat_strand, sep = "\r")
        key3_targ <- paste(
            target_ids[has_target],
            as.character(annotationFeatureChr[has_target]),
            as.character(annotationFeatureStrand[has_target]),
            sep = "\r"
        )
        featureIdx[has_target] <- match(key3_targ, key3_feat)
    }

    ## 2. Vectorized fallback for direct callers omitting hit chr/strand:
    ##    first match overlapping features with the same id (respecting
    ##    `sameStrand`), then fall back to same-(id, seqnames) matching.
    rem <- has_target[is.na(featureIdx[has_target])]
    if (length(rem) > 0L) {
        ov <- if (isTRUE(sameStrand)) {
            findOverlaps(peak.gr[rem], features)
        } else {
            findOverlaps(unstrand(peak.gr[rem]), unstrand(features))
        }
        if (length(ov) > 0L) {
            qh <- queryHits(ov)
            sh <- subjectHits(ov)
            keep <- target_ids[rem[qh]] == feat_ids[sh]
            if (any(keep)) {
                qh <- qh[keep]
                sh <- sh[keep]
                first_hit <- getFirstHitIndex(qh)
                featureIdx[rem[qh[first_hit]]] <- sh[first_hit]
            }
        }
        rem <- has_target[is.na(featureIdx[has_target])]
        if (length(rem) > 0L) {
            peak_chr <- as.character(seqnames(peak.gr))
            if (isTRUE(sameStrand)) {
                peak_st <- as.character(strand(peak.gr))
                st_rem <- rem[peak_st[rem] != "*"]
                if (length(st_rem) > 0L) {
                    key3_feat <- paste(feat_ids, feat_chr, feat_strand, sep = "\r")
                    key3_pk <- paste(
                        target_ids[st_rem], peak_chr[st_rem], peak_st[st_rem],
                        sep = "\r"
                    )
                    featureIdx[st_rem] <- match(key3_pk, key3_feat)
                }
                rem <- rem[is.na(featureIdx[rem]) & peak_st[rem] == "*"]
            }
            if (length(rem) > 0L) {
                key2_feat <- paste(feat_ids, feat_chr, sep = "\r")
                key2_pk <- paste(target_ids[rem], peak_chr[rem], sep = "\r")
                featureIdx[rem] <- match(key2_pk, key2_feat)
            }
        }
    }

    align_idx <- which(!is.na(featureIdx))
    if (length(align_idx) == 0L) {
        return(list(index = index, distance = distance))
    }

    index[align_idx] <- featureIdx[align_idx]

    ## recompute the distance to the TSS of the aligned feature, using the
    ## same strand-aware convention as
    ## getNearestFeatureIndicesAndDistances(): positive values are downstream.
    sel_idx <- featureIdx[align_idx]
    sel_strand <- feat_strand[sel_idx]
    sel_tss <- ifelse(
        sel_strand == "+",
        start(features)[sel_idx],
        end(features)[sel_idx]
    )
    pk_start <- start(peak.gr)[align_idx]
    pk_end <- end(peak.gr)[align_idx]
    d_start <- ifelse(sel_strand == "+", pk_start - sel_tss, sel_tss - pk_start)
    d_end   <- ifelse(sel_strand == "+", pk_end - sel_tss,   sel_tss - pk_end)
    distance[align_idx] <- ifelse(abs(d_start) <= abs(d_end), d_start, d_end)

    list(index = index, distance = distance)
}

##' Align the reported transcript with the annotated transcript
##'
##' Transcript level wrapper of [`.alignAnnotationFeature()`] (`idColumn =
##' "tx_id"`).
##'
##' @inheritParams .alignAnnotationFeature
##' @return list with the aligned `index` and `distance`
##' @noRd
##' @author G Yu
.alignTranscriptAnnotation <- function(peak.gr, features, index, distance,
                                    annotationFeatureId,
                                    annotationFeatureChr = NULL,
                                    annotationFeatureStrand = NULL,
                                    sameStrand = FALSE) {
    .alignAnnotationFeature(peak.gr, features, index, distance,
                            annotationFeatureId, idColumn = "tx_id",
                            annotationFeatureChr = annotationFeatureChr,
                            annotationFeatureStrand = annotationFeatureStrand,
                            sameStrand = sameStrand)
}
