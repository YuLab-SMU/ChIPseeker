# Issue 271 reproduction, root-cause code comparison, and verification

This directory documents the root causes of
[`YuLab-SMU/ChIPseeker#271`](https://github.com/YuLab-SMU/ChIPseeker/issues/271),
compares the original and updated implementation, and provides reproducible
benchmarks and before/after plots on `hg38` and all five human GEO ChIP-seq
datasets bundled with `ChIPseeker`.

---

## 1. Original vs. Updated Code and Design Rationale

### 1.1 Per-locus `TxDb` gene extraction in `getGene()` (`R/utilities.R`)

**Before (silently drops 2,135 multi-locus genes in `hg38` and 403 in `hg19`):**

```r
features <- suppressMessages(genes(TxDb))
```

**After (retains per-locus ranges while preserving single-locus `genes(TxDb)` order and `EnsDb` compatibility):**

```r
if (inherits(TxDb, "TxDb")) {
    grl <- suppressMessages(
        genes(TxDb, single.strand.genes.only = FALSE)
    )
    lens <- S4Vectors::elementNROWS(grl)
    n_multi <- sum(lens > 1L)
    if (isTRUE(verbose) && n_multi > 0L) {
        cat(sprintf(
            ">> %d genes span multiple chromosomes/scaffolds or both strands; retaining per-locus ranges...\n",
            n_multi
        ))
    }
    gene_ids <- as.character(rep(names(grl), lens))
    features <- unlist(grl, use.names = FALSE)
    S4Vectors::mcols(features) <- S4Vectors::DataFrame(gene_id = gene_ids)
    names(features) <- gene_ids
} else {
    features <- suppressMessages(genes(TxDb))
}
```

**Why this change is needed:**
- `GenomicFeatures::genes(TxDb)` defaults to `single.strand.genes.only = TRUE`, dropping any gene present on multiple chromosomes/alt-scaffolds (e.g. `PRAME` on `chr22` and `chr22_KI270875v1_alt`, MHC genes on `chr6` haplotypes), **27 canonical `chrX`/`chrY` pseudoautosomal (PAR) genes in `hg38`** (`SHOX`, `IL3RA`, `CSF2RA`, `CRLF2`, `CD99`, etc., which remain dropped even if `seqlevels(txdb)` is restricted to canonical chromosomes), and **128 same-chromosome `+/-` dual-strand genes in `hg19`**.
- Meanwhile, `fiveUTRsByTranscript()`, `exonsBy()`, and `intronsByTranscript()` retain all loci. When a peak overlaps a dropped gene's UTR/exon/intron, `annotatePeak(..., level = "gene")` pairs that genic `annotation` string with an unrelated neighboring `geneId` tens of kb to >1 Mb away (chimeric rows), or drops the peak altogether on alt-scaffolds that have zero surviving single-locus genes.
- Unlisting `grl` without re-sorting preserves Bioconductor's native `gene_id` order and exact `start`/`end` coordinates for all single-locus genes.

---

### 1.2 Vectorized `(id, seqnames, strand)` alignment in `.alignAnnotationFeature()` (`R/getGenomicAnnotation.R`, `R/alignTranscriptAnnotation.R`)

**Before (first-hit `match()` collides across chromosomes/scaffolds and opposite strands):**

```r
featureIdx <- match(as.character(annotationFeatureId),
                    as.character(mcols(features)[[idColumn]]))
```

**After (exact composite-key match using `(featureChr, featureStrand)` propagated from `getGenomicAnnotation.internal()`):**

```r
key3_feat <- paste(feat_ids, feat_chr, feat_strand, sep = "\r")
key3_targ <- paste(
    target_ids[has_target],
    as.character(annotationFeatureChr[has_target]),
    as.character(annotationFeatureStrand[has_target]),
    sep = "\r"
)
featureIdx[has_target] <- match(key3_targ, key3_feat)
```

**Why this change is needed:**
- Once multi-locus genes are retained, `features$gene_id` is no longer globally unique. Plain `match()` always selects the first row, collapsing `_alt` or `chrY` PAR hits onto `chr22` or `chrX` and computing invalid cross-chromosome `distanceToTSS` values.
- Distance-based heuristics also fail when overlapping sense/antisense loci of the same `gene_id` exist on the same chromosome or when `sameStrand = TRUE` is requested.
- In `genes(TxDb, single.strand.genes.only = FALSE)`, `(gene_id, seqnames, strand)` uniquely identifies each locus, allowing exact $O(N)$ vectorized alignment.

---

### 1.3 In-session `RefDb` / SQLite cache signature validation in `.ChIPseekerEnv()` (`R/utilities.R`)

**Before (`RefDb` in-place `seqlevels<-` / `isActiveSeq<-` mutations bypass `all.equal()`):**

```r
flag <- is.character(all.equal(TXDB, TxDb))
if (is.null(m1) || length(m1) != length(m2) || any(m1 != m2) || flag) { ... }
```

**After (snapshot SQLite connection pointer, `seqlevels`, `isActiveSeq`, and `metadata`):**

```r
.txdb_cache_signature <- function(TxDb) {
    md <- tryCatch(unlist(metadata(TxDb)), error = function(e) NULL)
    if (!is.null(md)) md <- md[!is.na(md)]
    list(
        class = class(TxDb),
        conn = tryCatch(AnnotationDbi::dbconn(TxDb), error = function(e) NULL),
        dbfile = tryCatch(AnnotationDbi::dbfile(TxDb), error = function(e) NULL),
        seqlevels = tryCatch(as.character(GenomeInfoDb::seqlevels(TxDb)), error = function(e) NULL),
        active_seq = if (inherits(TxDb, "TxDb")) tryCatch(GenomicFeatures::isActiveSeq(TxDb), error = function(e) NULL) else NULL,
        metadata = md
    )
}
```

**Why this change is needed:**
- `TxDb` inherits from reference class `RefDb`; modifying `seqlevels(txdb) <- ...` or `isActiveSeq(txdb) <- ...` mutates the cached `TXDB` reference in place, so `all.equal(TXDB, TxDb)` stays `TRUE` and stale features remain cached.
- Including `AnnotationDbi::dbconn(TxDb)` also prevents cache collisions between distinct in-memory `TxDb` objects created within the same second.

---

## 2. Before vs. After Visual & Quantitative Verification

### 2.1 Issue #271 `chr22` `PRAME` Promoter Locus (`chr22:22558895-22559507`)

![Issue #271 PRAME locus before and after](prame-locus-before-after.png)

- [Verified `hg38` fixture table (`PRAME`, `_alt` scaffold, `SHOX` PAR, `HLA-DRB1`)](issue271-fixture-comparison.csv)

### 2.2 Five Bundled Human GEO ChIP-seq Datasets (`getSampleFiles()`, 7,461 Peaks)

Across `ARmo_0M`, `ARmo_1nM`, `ARmo_100nM`, `CBX6_BF`, and `CBX7_BF` (`TxDb.Hsapiens.UCSC.hg19.knownGene`):
- **7,367 single-locus peaks (98.74%)**: 100% identical before and after.
- **94 multi-locus neighborhood peaks (1.26%)**: all 20 chimeric `Exon`/`Intron` gene-ID mismatches eliminated (`20 -> 0`), median `|distanceToTSS|` reduced from `246,403 bp` to `19,890 bp`, recovering direct androgen-receptor promoter peaks at `UGT2B10` (`0 bp`) and `UGT2B15` (`0 bp`) and resolving megabase-scale MHC mis-assignments at `HCG9` (`+1,019 bp`), `HLA-DPB2` (`0 bp`), `MOG` (`-2,940 bp`), `HLA-H`, and `HLA-B`.

![Five bundled GEO ChIP-seq datasets before and after](geo-chipseq-before-after.png)

- [Verified 5-dataset GEO ChIP-seq summary](real-chipseq-5datasets-summary.csv)
- [Verified 94 rescued GEO ChIP-seq peaks](real-chipseq-94-rescued-peaks.csv)

### 2.3 Stratified `hg38` Multi-Region Benchmark (`N = 600` Across All 10 Genomic Categories)

![Stratified hg38 multi-region benchmark before and after](hg38-stratified-before-after.png)

- [Verified stratified `hg38` feature percentages](hg38-stratified-annostat-comparison.csv)

---

## 3. Reproduction

```sh
Rscript .dev/issue-271/verify-issue271.R . .dev/issue-271
```
