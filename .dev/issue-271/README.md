# Issue 271 reproduction and verification

The `hg38` multi-locus gene fixture, the five human GEO ChIP-seq datasets
distributed with `ChIPseeker::getSampleFiles()`, and the stratified `hg38`
multi-region benchmark verify that `annotatePeak(..., level = "gene")` retains
per-locus `TxDb` gene ranges across alternate scaffolds, pseudoautosomal
regions (`chrX`/`chrY`), and dual-strand loci without introducing chimeric
`annotation`/`geneId` mismatches or changing single-locus annotations.

- [Issue #271 PRAME locus before and after](prame-locus-before-after.png)
- [Five bundled GEO ChIP-seq datasets before and after](geo-chipseq-before-after.png)
- [Stratified hg38 multi-region benchmark before and after](hg38-stratified-before-after.png)

Across the five bundled human ChIP-seq experiments (`ARmo_0M`, `ARmo_1nM`,
`ARmo_100nM`, `CBX6_BF`, and `CBX7_BF`; 7,461 peaks against
`TxDb.Hsapiens.UCSC.hg19.knownGene` and `org.Hs.eg.db`), all 7,367 single-locus
peak annotations remain identical, while 94 peaks near multi-locus genes are
realigned (eliminating all 20 chimeric `Exon`/`Intron` gene-ID mismatches,
recovering direct androgen-receptor promoter peaks at `UGT2B10` and `UGT2B15`,
and resolving megabase-scale MHC mis-assignments at `HCG9`, `HLA-DPB2`, `MOG`,
`HLA-H`, and `HLA-B`).

- [Verified hg38 fixture values (PRAME, alt-scaffold, SHOX PAR, HLA-DRB1)](issue271-fixture-comparison.csv)
- [Verified 5-dataset GEO ChIP-seq summary](real-chipseq-5datasets-summary.csv)
- [Verified 94 rescued GEO ChIP-seq peaks](real-chipseq-94-rescued-peaks.csv)
- [Verified stratified hg38 multi-region feature percentages](hg38-stratified-annostat-comparison.csv)

Run from the repository root with the annotation and plotting dependencies
installed:

```sh
Rscript .dev/issue-271/verify-issue271.R . .dev/issue-271
```
