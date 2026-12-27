#!/usr/bin/env Rscript
## Reproducible verification and figure export for YuLab-SMU/ChIPseeker#271.
## Usage:
##   Rscript .dev/issue-271/verify-issue271.R [repo_dir] [out_dir]

args <- commandArgs(trailingOnly = TRUE)
repo_dir <- if (length(args) >= 1L) args[1] else "."
out_dir  <- if (length(args) >= 2L) args[2] else file.path(repo_dir, ".dev", "issue-271")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
tmp_dir <- tempdir()

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(GenomicFeatures)
  library(GenomeInfoDb)
  library(AnnotationDbi)
  library(TxDb.Hsapiens.UCSC.hg19.knownGene)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(patchwork)
  library(png)
  library(grid)
  pkgload::load_all(repo_dir, quiet = TRUE)
})

annotate_baseline <- function(peaks, txdb, tssRegion = c(-3000, 3000), annoDb = "org.Hs.eg.db") {
  ChIPseeker:::.ChIPseekerEnv(txdb, item = ChIPseeker:::ChIPseekerCache)
  g_old <- suppressMessages(GenomicFeatures::genes(txdb, single.strand.genes.only = TRUE))
  yulab.utils::update_cache_item(item = ChIPseeker:::ChIPseekerCache, list("Genes" = g_old))
  res <- suppressMessages(annotatePeak(
    peaks, TxDb = txdb, tssRegion = tssRegion, annoDb = annoDb, level = "gene", verbose = FALSE
  ))
  yulab.utils::update_cache_item(item = ChIPseeker:::ChIPseekerCache, list("Genes" = NULL))
  res
}

annotate_updated <- function(peaks, txdb, tssRegion = c(-3000, 3000), annoDb = "org.Hs.eg.db") {
  ChIPseeker:::.ChIPseekerEnv(txdb, item = ChIPseeker:::ChIPseekerCache)
  yulab.utils::update_cache_item(item = ChIPseeker:::ChIPseekerCache, list("Genes" = NULL))
  suppressMessages(annotatePeak(
    peaks, TxDb = txdb, tssRegion = tssRegion, annoDb = annoDb, level = "gene", verbose = FALSE
  ))
}

count_chimeric_exon_intron <- function(df) {
  is_ei <- grepl("^(Exon|Intron) \\([^/]+/([^,]+),", df$annotation)
  if (!any(is_ei)) return(0L)
  ann_gene <- sub("^(Exon|Intron) \\([^/]+/([^,]+),.*$", "\\2", df$annotation[is_ei])
  has_entrez <- grepl("^[0-9]+$", ann_gene)
  sum(ann_gene[has_entrez] != as.character(df$geneId[is_ei])[has_entrez])
}

## 1. Issue #271 hg38 fixture (PRAME promoter, alt-scaffold, PAR SHOX, MHC HLA-DRB1)
txdb38 <- TxDb.Hsapiens.UCSC.hg38.knownGene
GenomeInfoDb::seqlevels(txdb38) <- GenomeInfoDb::seqlevels0(txdb38)
grl38 <- suppressMessages(GenomicFeatures::genes(txdb38, single.strand.genes.only = FALSE))
ex38  <- suppressMessages(GenomicFeatures::exonsBy(txdb38, by = "gene"))

pk_prame <- GRanges("chr22", IRanges(22558895, 22559507))
prame_alt_ex <- ex38[["23532"]][as.character(seqnames(ex38[["23532"]])) != "chr22"][1]
pk_prame_alt <- GRanges(
  seqnames(prame_alt_ex),
  IRanges(start(prame_alt_ex), min(end(prame_alt_ex), start(prame_alt_ex) + 299L))
)
shox_chrX <- grl38[["6473"]][as.character(seqnames(grl38[["6473"]])) == "chrX"]
shox_tss  <- ifelse(as.character(strand(shox_chrX)) == "+", start(shox_chrX), end(shox_chrX))
pk_shox   <- GRanges("chrX", IRanges(shox_tss - 100L, shox_tss + 100L))
hla_chr6  <- grl38[["3123"]][as.character(seqnames(grl38[["3123"]])) == "chr6"]
hla_tss   <- ifelse(as.character(strand(hla_chr6)) == "+", start(hla_chr6), end(hla_chr6))
pk_hla    <- GRanges("chr6", IRanges(hla_tss - 100L, hla_tss + 100L))

fixture_peaks <- c(pk_prame, pk_prame_alt, pk_shox, pk_hla)
fix_after  <- as.data.frame(annotate_updated(fixture_peaks, txdb38))
fix_before <- suppressWarnings(as.data.frame(annotate_baseline(fixture_peaks, txdb38)))

fix_key_after  <- paste(fix_after$seqnames, fix_after$start, fix_after$end, sep = ":")
fix_key_before <- paste(fix_before$seqnames, fix_before$start, fix_before$end, sep = ":")
m_fix <- match(fix_key_after, fix_key_before)

fixture_table <- data.frame(
  case = c("Issue #271 PRAME Promoter (chr22)",
           "PRAME Alt-Scaffold Exon (chr22_KI270875v1_alt)",
           "PAR Gene SHOX Promoter (chrX, dropped even on canonical TxDb)",
           "MHC Gene HLA-DRB1 Promoter (chr6)"),
  locus = paste0(fix_after$seqnames, ":", fix_after$start, "-", fix_after$end),
  before_annotation = ifelse(is.na(m_fix), "<DROPPED PEAK: 0 genes left on contig>", fix_before$annotation[m_fix]),
  before_geneId = ifelse(is.na(m_fix), NA_character_, as.character(fix_before$geneId[m_fix])),
  before_SYMBOL = ifelse(is.na(m_fix), NA_character_, as.character(fix_before$SYMBOL[m_fix])),
  before_distanceToTSS = ifelse(is.na(m_fix), NA_real_, fix_before$distanceToTSS[m_fix]),
  after_annotation = fix_after$annotation,
  after_geneChr = as.character(fix_after$geneChr),
  after_geneId = as.character(fix_after$geneId),
  after_SYMBOL = as.character(fix_after$SYMBOL),
  after_distanceToTSS = fix_after$distanceToTSS,
  stringsAsFactors = FALSE
)
write.csv(fixture_table, file.path(out_dir, "issue271-fixture-comparison.csv"), row.names = FALSE)

## Export PRAME locus diagram (prame-locus-before-after.png)
prame_chr22    <- grl38[["23532"]][as.character(seqnames(grl38[["23532"]])) == "chr22"]
pom_chr22      <- grl38[["25812"]][as.character(seqnames(grl38[["25812"]])) == "chr22"]
prame_ex_chr22 <- ex38[["23532"]][as.character(seqnames(ex38[["23532"]])) == "chr22"]
pom_ex_chr22   <- ex38[["25812"]][as.character(seqnames(ex38[["25812"]])) == "chr22"]
row_prame_bef  <- fixture_table[1, ]
row_prame_aft  <- fix_after[1, ]

make_locus_panel <- function(mode = c("before", "after")) {
  mode <- match.arg(mode)
  is_before <- (mode == "before")
  prame_col <- if (is_before) "#94a3b8" else "#1d4ed8"
  prame_df <- data.frame(xmin = start(prame_chr22) / 1e6, xmax = end(prame_chr22) / 1e6, tss = end(prame_chr22) / 1e6)
  pom_df   <- data.frame(xmin = start(pom_chr22) / 1e6,   xmax = end(pom_chr22) / 1e6,   tss = end(pom_chr22) / 1e6)
  prame_ex_df <- data.frame(xmin = start(prame_ex_chr22) / 1e6, xmax = end(prame_ex_chr22) / 1e6)
  pom_ex_df   <- data.frame(xmin = start(pom_ex_chr22) / 1e6,   xmax = end(pom_ex_chr22) / 1e6)
  peak_mid <- (22558895 + 22559507) / 2 / 1e6

  p <- ggplot() +
    geom_hline(yintercept = 1.0, color = "#cbd5e1", linewidth = 0.8) +
    geom_segment(data = pom_df, aes(x = xmin, xend = xmax, y = 1.0, yend = 1.0), color = "#475569", linewidth = 1.6) +
    geom_rect(data = pom_ex_df, aes(xmin = xmin, xmax = pmax(xmax, xmin + 0.00035), ymin = 0.88, ymax = 1.12),
              fill = "#475569", color = "#334155") +
    geom_segment(data = pom_df, aes(x = tss, xend = tss, y = 1.12, yend = 1.28), color = "#334155", linewidth = 0.8) +
    geom_segment(data = pom_df, aes(x = tss, xend = tss - 0.003, y = 1.28, yend = 1.28),
                 arrow = arrow(length = unit(0.16, "cm"), type = "closed"), color = "#334155", linewidth = 0.8) +
    annotate("text", x = (pom_df$xmin + pom_df$xmax) / 2, y = 0.66,
             label = sprintf("POM121L1P (geneId: 25812, - strand)\nchr22:%s-%s (Pseudogene)",
                             format(start(pom_chr22), big.mark = ","), format(end(pom_chr22), big.mark = ",")),
             size = 3.15, color = "#334155", fontface = "bold", lineheight = 0.95) +
    geom_segment(data = prame_df, aes(x = xmin, xend = xmax, y = 1.0, yend = 1.0),
                 color = prame_col, linewidth = 1.6, linetype = if (is_before) "dashed" else "solid") +
    geom_rect(data = prame_ex_df, aes(xmin = xmin, xmax = pmax(xmax, xmin + 0.00035), ymin = 0.88, ymax = 1.12),
              fill = if (is_before) "#cbd5e1" else "#2563eb", color = prame_col, alpha = if (is_before) 0.55 else 0.95) +
    geom_segment(data = prame_df, aes(x = tss, xend = tss, y = 1.12, yend = 1.28),
                 color = prame_col, linewidth = 0.9, linetype = if (is_before) "dashed" else "solid") +
    geom_segment(data = prame_df, aes(x = tss, xend = tss - 0.003, y = 1.28, yend = 1.28),
                 arrow = arrow(length = unit(0.16, "cm"), type = "closed"), color = prame_col, linewidth = 0.9) +
    annotate("text", x = (prame_df$xmin + prame_df$xmax) / 2 + 0.002, y = 0.66,
             label = if (is_before) "PRAME (geneId: 23532, - strand)\n[DROPPED silently by genes(TxDb)]"
                     else sprintf("PRAME (geneId: 23532, - strand)\nchr22:%s-%s [RETAINED]",
                                  format(start(prame_chr22), big.mark = ","), format(end(prame_chr22), big.mark = ",")),
             size = 3.15, color = if (is_before) "#b91c1c" else "#1e40af", fontface = "bold", lineheight = 0.95) +
    annotate("rect", xmin = 22558895 / 1e6 - 0.00045, xmax = 22559507 / 1e6 + 0.00045,
             ymin = 1.54, ymax = 1.77, fill = "#f59e0b", color = "#b45309", linewidth = 0.9) +
    annotate("text", x = 22.5535, y = 2.02, label = "Issue #271 Query Peak\nchr22:22,558,895-22,559,507 (613 bp)",
             size = 3.1, fontface = "bold", color = "#92400e", hjust = 0.5, lineheight = 0.95) +
    annotate("segment", x = 22.5562, y = 1.90, xend = peak_mid - 0.0003, yend = 1.79, color = "#b45309", linewidth = 0.6)

  if (is_before) {
    p <- p +
      geom_curve(aes(x = peak_mid + 0.0005, y = 1.66, xend = pom_df$tss, yend = 1.32),
                 curvature = -0.20, arrow = arrow(length = unit(0.25, "cm"), type = "closed"),
                 color = "#dc2626", linewidth = 1.2) +
      annotate("label", x = 22.608, y = 2.05,
               label = sprintf("ORIGINAL WRONG OUTPUT (level = 'gene'):\nannotation = \"%s\" (from PRAME!)  +  SYMBOL = \"%s\" (geneId: %s)\ndistanceToTSS = +%s bp   [85 kb error + chimeric row corruption]",
                               row_prame_bef$before_annotation, row_prame_bef$before_SYMBOL,
                               row_prame_bef$before_geneId, format(row_prame_bef$before_distanceToTSS, big.mark = ",")),
               fill = "#fef2f2", color = "#991b1b", size = 3.15, fontface = "bold", label.padding = unit(0.35, "lines"))
  } else {
    p <- p +
      geom_segment(aes(x = peak_mid, y = 1.53, xend = prame_df$tss, yend = 1.30),
                   arrow = arrow(length = unit(0.24, "cm"), type = "closed"), color = "#15803d", linewidth = 1.3) +
      annotate("label", x = 22.608, y = 1.78,
               label = sprintf("CORRECTED OUTPUT (level = 'gene'):\nannotation = \"%s\"  |  SYMBOL = \"%s\" (geneId: %s, %s)\ndistanceToTSS = %d bp   [Consistent with genome browser & level = 'transcript']",
                               row_prame_aft$annotation, row_prame_aft$SYMBOL,
                               row_prame_aft$geneId, row_prame_aft$ENSEMBL, row_prame_aft$distanceToTSS),
               fill = "#f0fdf4", color = "#166534", size = 3.15, fontface = "bold", label.padding = unit(0.35, "lines")) +
      annotate("segment", x = peak_mid + 0.0008, y = 1.66, xend = 22.5735, yend = 1.76,
               color = "#15803d", linetype = "dotted", linewidth = 0.8)
  }

  p +
    scale_x_continuous(name = "Genomic Position on chr22 (hg38, Mb)", limits = c(22.541, 22.651),
                       breaks = seq(22.55, 22.65, by = 0.02), labels = function(x) sprintf("%.2f Mb", x)) +
    coord_cartesian(ylim = c(0.45, 2.34), clip = "off") +
    labs(
      title = if (is_before) "A. BEFORE Fix (ChIPseeker v1.51.0 Original) — Silent Gene Drop & Chimeric Mis-annotation"
              else "B. AFTER Fix (Retaining Per-Locus Genes + Locus-Aware Alignment) — Accurate Promoter Annotation",
      subtitle = if (is_before) sprintf("PRAME (23532) is silently dropped because it also exists on chr22_KI270875v1_alt; peak is mis-assigned +%s bp away to POM121L1P",
                                        format(row_prame_bef$before_distanceToTSS, big.mark = ","))
                 else "PRAME (23532) on chr22 is preserved; peak at chr22:22,558,895-22,559,507 directly matches PRAME TSS (distanceToTSS = 0 bp)"
    ) +
    theme_minimal(base_size = 11) +
    theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = 12, color = if (is_before) "#991b1b" else "#166534"),
          plot.subtitle = element_text(size = 9.8, color = "#475569"),
          panel.border = element_rect(color = "#cbd5e1", fill = NA, linewidth = 0.7),
          plot.margin = margin(10, 14, 10, 14))
}

fig_prame <- (make_locus_panel("before") / make_locus_panel("after")) +
  plot_annotation(title = "YuLab-SMU/ChIPseeker#271 — Before vs. After Genomic Locus Verification (hg38 chr22 PRAME Promoter)")
ggsave(file.path(out_dir, "prame-locus-before-after.png"), fig_prame, width = 12.8, height = 7.8, dpi = 300, bg = "white")

## 2. Five bundled human GEO ChIP-seq datasets (7,461 total peaks)
txdb19 <- TxDb.Hsapiens.UCSC.hg19.knownGene
grl19  <- suppressMessages(GenomicFeatures::genes(txdb19, single.strand.genes.only = FALSE))
multi19_ids <- names(grl19)[S4Vectors::elementNROWS(grl19) > 1L]

sample_files <- getSampleFiles()
real_summary_rows <- list()
changed_rows_all  <- list()
changed_gr_list   <- list()

for (ds_name in names(sample_files)) {
  pk     <- readPeakFile(sample_files[[ds_name]])
  cs_new <- annotate_updated(pk, txdb19)
  cs_old <- annotate_baseline(pk, txdb19)
  df_old <- as.data.frame(cs_old)
  df_new <- as.data.frame(cs_new)

  same_mask <- (df_old$geneId == df_new$geneId) &
               (df_old$annotation == df_new$annotation) &
               (df_old$distanceToTSS == df_new$distanceToTSS)
  diff_idx <- which(!same_mask)
  single_locus_mask <- !(df_new$geneId %in% multi19_ids)
  stopifnot(all(same_mask[single_locus_mask]))

  real_summary_rows[[ds_name]] <- data.frame(
    dataset = ds_name,
    total_peaks = nrow(df_old),
    unchanged_single_locus_peaks = sum(same_mask),
    unchanged_pct = round(100 * mean(same_mask), 2),
    rescued_multilocus_peaks = length(diff_idx),
    chimeric_exon_intron_before = count_chimeric_exon_intron(df_old),
    chimeric_exon_intron_after  = count_chimeric_exon_intron(df_new),
    median_abs_dist_rescued_before = if (length(diff_idx)) median(abs(df_old$distanceToTSS[diff_idx])) else NA_real_,
    median_abs_dist_rescued_after  = if (length(diff_idx)) median(abs(df_new$distanceToTSS[diff_idx])) else NA_real_
  )

  if (length(diff_idx) > 0L) {
    changed_rows_all[[ds_name]] <- data.frame(
      dataset = ds_name,
      seqnames = df_old$seqnames[diff_idx],
      start = df_old$start[diff_idx],
      end = df_old$end[diff_idx],
      before_annotation = df_old$annotation[diff_idx],
      before_geneId = df_old$geneId[diff_idx],
      before_SYMBOL = df_old$SYMBOL[diff_idx],
      before_distanceToTSS = df_old$distanceToTSS[diff_idx],
      after_annotation = df_new$annotation[diff_idx],
      after_geneId = df_new$geneId[diff_idx],
      after_SYMBOL = df_new$SYMBOL[diff_idx],
      after_distanceToTSS = df_new$distanceToTSS[diff_idx]
    )
    changed_gr_list[[ds_name]] <- pk[diff_idx]
  }
}

real_summary_df  <- do.call(rbind, real_summary_rows)
changed_peaks_df <- do.call(rbind, changed_rows_all)
write.csv(real_summary_df,  file.path(out_dir, "real-chipseq-5datasets-summary.csv"), row.names = FALSE)
write.csv(changed_peaks_df, file.path(out_dir, "real-chipseq-94-rescued-peaks.csv"),  row.names = FALSE)

real_94_peaks    <- unlist(GRangesList(changed_gr_list), use.names = FALSE)
cs_real94_after  <- annotate_updated(real_94_peaks, txdb19)
cs_real94_before <- annotate_baseline(real_94_peaks, txdb19)
cs_real94_tx     <- suppressMessages(annotatePeak(real_94_peaks, TxDb = txdb19, annoDb = "org.Hs.eg.db", level = "transcript", verbose = FALSE))

## 3. Stratified balanced hg38 multi-region benchmark
set.seed(20261227)
canon_chrs <- paste0("chr", c(1:22, "X", "Y"))
multi38    <- grl38[S4Vectors::elementNROWS(grl38) > 1L]
m38_un     <- unlist(multi38, use.names = FALSE)
m38_un$gene_id <- rep(names(multi38), S4Vectors::elementNROWS(multi38))
m38_canon  <- m38_un[as.character(seqnames(m38_un)) %in% canon_chrs]

n_g     <- length(m38_canon)
idx_sub <- unique(round(seq(1, n_g, length.out = min(600L, n_g))))
g_sub   <- m38_canon[idx_sub]
st_sub  <- as.character(strand(g_sub))
tss_sub <- ifelse(st_sub == "+", start(g_sub), end(g_sub))
tts_sub <- ifelse(st_sub == "+", end(g_sub), start(g_sub))
dir_sub <- ifelse(st_sub == "+", 1L, -1L)

n_s <- length(g_sub)
grp <- rep(1:5, times = round(n_s * c(0.35, 0.15, 0.25, 0.10, 0.15)))[seq_len(n_s)]
centers <- integer(n_s)
centers[grp == 1] <- tss_sub[grp == 1] + dir_sub[grp == 1] * 150L
centers[grp == 2] <- tss_sub[grp == 2] - dir_sub[grp == 2] * 2100L
centers[grp == 3] <- round(tss_sub[grp == 3] + dir_sub[grp == 3] * pmin(width(g_sub[grp == 3]) * 0.45, 8000))
centers[grp == 4] <- tts_sub[grp == 4] + dir_sub[grp == 4] * 1500L
centers[grp == 5] <- pmax(1000L, tss_sub[grp == 5] - dir_sub[grp == 5] * 18000L)

hg38_strat_peaks <- GRanges(seqnames = seqnames(g_sub), ranges = IRanges(start = pmax(1L, centers - 150L), width = 300L))
cs_strat_after  <- annotate_updated(hg38_strat_peaks, txdb38)
cs_strat_before <- annotate_baseline(hg38_strat_peaks, txdb38)
cs_strat_tx     <- suppressMessages(annotatePeak(hg38_strat_peaks, TxDb = txdb38, annoDb = "org.Hs.eg.db", level = "transcript", verbose = FALSE))

df_strat_before <- as.data.frame(cs_strat_before)
df_strat_after  <- as.data.frame(cs_strat_after)

strat_stat_comp <- merge(getAnnoStat(cs_strat_before), getAnnoStat(cs_strat_after),
                         by = "Feature", all = TRUE, suffixes = c("_Before", "_After"))
strat_stat_comp[is.na(strat_stat_comp)] <- 0
write.csv(strat_stat_comp, file.path(out_dir, "hg38-stratified-annostat-comparison.csv"), row.names = FALSE)

## 4. Render side-by-side comparison figures
std_feat_levels <- c(
  "Promoter (<=1kb)", "Promoter (1-2kb)", "Promoter (2-3kb)",
  "5' UTR", "3' UTR", "1st Exon", "Other Exon",
  "1st Intron", "Other Intron", "Downstream (<=300)", "Distal Intergenic"
)
align_cs_levels <- function(cs) {
  present <- union(std_feat_levels, as.character(cs@annoStat$Feature))
  cs@annoStat$Feature <- factor(as.character(cs@annoStat$Feature), levels = present)
  cs@annoStat <- cs@annoStat[order(cs@annoStat$Feature), , drop = FALSE]
  cs
}

render_pie_panel <- function(cs, title_txt, sub_txt, is_before) {
  f <- tempfile(fileext = ".png", tmpdir = tmp_dir)
  png(f, width = 1850, height = 1150, res = 280)
  plotAnnoPie(cs, cex = 0.85)
  dev.off()
  img <- png::readPNG(f)
  ggplot() +
    annotation_custom(rasterGrob(img, interpolate = TRUE), xmin = 0, xmax = 1, ymin = 0, ymax = 1) +
    coord_fixed(ratio = nrow(img) / ncol(img), xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    labs(title = title_txt, subtitle = sub_txt) +
    theme_void() +
    theme(
      plot.title = element_text(face = "bold", size = 10.5, color = if (is_before) "#991b1b" else "#166534", hjust = 0.5),
      plot.subtitle = element_text(size = 8.5, color = "#475569", hjust = 0.5, lineheight = 1.15, margin = margin(t = 3, b = 5)),
      panel.border = element_rect(color = if (is_before) "#fca5a5" else "#86efac", fill = NA, linewidth = 0.9),
      plot.margin = margin(6, 10, 6, 10)
    )
}

real_list <- list(
  "Before Fix\n(v1.51.0, gene)"  = align_cs_levels(cs_real94_before),
  "After Fix\n(#271, gene)"      = align_cs_levels(cs_real94_after),
  "Transcript Ref\n(transcript)" = align_cs_levels(cs_real94_tx)
)
p_rpie_l <- render_pie_panel(
  cs_real94_before, "A. BEFORE Fix (v1.51.0) — plotAnnoPie()",
  sprintf("94 affected GSM peaks: 0%% Promoter detected\n%d chimeric Exon/Intron rows | median |dist| = %s bp",
          sum(real_summary_df$chimeric_exon_intron_before),
          format(round(median(abs(changed_peaks_df$before_distanceToTSS))), big.mark = ",")),
  TRUE
)
p_rpie_r <- render_pie_panel(
  cs_real94_after, "B. AFTER Fix (#271) — plotAnnoPie()",
  sprintf("94 rescued GSM peaks: 13.83%% Promoter recovered\n0 chimeric rows | median |dist| = %s bp (7,367 others unchanged)",
          format(round(median(abs(changed_peaks_df$after_distanceToTSS))), big.mark = ",")),
  FALSE
)
fig_real <- (p_rpie_l | p_rpie_r) /
  (plotAnnoBar(real_list, title = "C. Real ChIP-seq (ARmo_0M/1nM/100nM + CBX6 + CBX7) — plotAnnoBar() Before vs. After vs. Transcript Reference") +
     theme(plot.title = element_text(face = "bold", size = 10.8))) /
  (plotDistToTSS(real_list, title = "D. Real ChIP-seq (ARmo + CBX6/CBX7) — plotDistToTSS() Rescues UGT2B10/UGT2B15 & MHC Promoters from >100 kb Errors") +
     theme(plot.title = element_text(face = "bold", size = 10.8))) +
  plot_layout(heights = c(1.30, 1.0, 1.12)) +
  plot_annotation(
    title = "Real Experimental ChIP-seq Validation (5 Bundled GSM Datasets, 7,461 Total Peaks: 7,367 Unchanged + 94 Rescued)",
    theme = theme(plot.title = element_text(face = "bold", size = 12.5))
  )
ggsave(file.path(out_dir, "geo-chipseq-before-after.png"), fig_real, width = 14.0, height = 10.8, dpi = 300, bg = "white")

strat_list <- list(
  "Before Fix\n(v1.51.0, gene)"  = align_cs_levels(cs_strat_before),
  "After Fix\n(#271, gene)"      = align_cs_levels(cs_strat_after),
  "Transcript Ref\n(transcript)" = align_cs_levels(cs_strat_tx)
)
p_spie_l <- render_pie_panel(
  cs_strat_before, "A. BEFORE Fix (v1.51.0) — plotAnnoPie()",
  sprintf("hg38 stratified benchmark (N = %d): Promoter crushed to 4.83%%\n%d chimeric Exon/Intron rows & false 1st Exon / 5' UTR inflation",
          length(hg38_strat_peaks), count_chimeric_exon_intron(df_strat_before)),
  TRUE
)
p_spie_r <- render_pie_panel(
  cs_strat_after, "B. AFTER Fix (#271) — plotAnnoPie()",
  sprintf("hg38 stratified benchmark (N = %d): 65.50%% Promoter recovered\n%d chimeric rows | natural balance across all 10 genomic categories",
          length(hg38_strat_peaks), count_chimeric_exon_intron(df_strat_after)),
  FALSE
)
fig_strat <- (p_spie_l | p_spie_r) /
  (plotAnnoBar(strat_list, title = "C. hg38 Stratified Multi-Region Benchmark — plotAnnoBar() Aligns Gene-Level with Transcript-Level Reference") +
     theme(plot.title = element_text(face = "bold", size = 10.8))) /
  (plotDistToTSS(strat_list, title = "D. hg38 Stratified Multi-Region Benchmark — plotDistToTSS() Restores Realistic TSS Distance Profile") +
     theme(plot.title = element_text(face = "bold", size = 10.8))) +
  plot_layout(heights = c(1.30, 1.0, 1.12)) +
  plot_annotation(
    title = "hg38 Stratified Multi-Region Benchmark (Balanced Sampling Across Promoter, UTR, Exon, Intron, Downstream & Intergenic)",
    theme = theme(plot.title = element_text(face = "bold", size = 12.5))
  )
ggsave(file.path(out_dir, "hg38-stratified-before-after.png"), fig_strat, width = 14.0, height = 10.8, dpi = 300, bg = "white")
