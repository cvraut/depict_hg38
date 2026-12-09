# Phase 4 validation report: DEPICT on GRCh38 with the 1000 Genomes 30x EUR-503 panel

Date: 2026-11-19. All runs at `association_pvalue_cutoff` 5e-8 (the 0.05 runs were deferred by the user on
2026-11-18). GRCh38 runs use the MAF 0.01 data set, PLINK2 clumping with unphased r^2 (the template default) and,
unless stated otherwise, the original DGI null GWAS mapped to GRCh38. The hg19 reference is the original DEPICT setup
(1000 Genomes phase 1 panel, original collection and gene annotation, PLINK 1.9) run with this repository's Python 3
port. Sanity checks: `logs/p4/sanity.md` (49 rows, 0 FAIL) and the Phase 4 rows of `logs/sanity_checks.md`.

## Summary

- The GRCh38 port reproduces original DEPICT on two LDL GWAS (Teslovich 2010, the DEPICT example; GLGC 2021 EUR
  LDL-C, 620-645 loci) as closely as can be expected after changing the genome build, the LD panel and the gene
  coordinates: rank correlations 0.96-0.99 against 0.99-1.00 between hg19 replicates, the same top genes and
  tissues, and lipid / liver gene sets at the top on both builds.
- A simulated GWAS with a known answer is recovered: 59/60 planted loci, the planted gene set ranked 2 of 10,968, the
  planted tissue at FDR < 0.01, and the planted gene ranked first in its locus for 52/60 loci.
- Phase 4 found and fixed three problems in DEPICT itself or in the port (5,000-gene limit in the Java code; Java
  hanging after an exception; a fatal error where the original silently skipped a bad null GWAS). The hg19 path is
  unchanged by these fixes (byte-identical loci; results within replicate noise).
- PLINK2 and PLINK 1.9 clumping give nearly the same DEPICT results (rho 0.991-0.997).
- Differences between the builds come from LD boundaries (new panel) and gene coordinates (Ensembl 76 on GRCh38),
  and are about the size of the differences between DEPICT runs with different null GWAS sets.

## 1. Inputs

| input | source | GRCh38 | hg19 |
|---|---|---|---|
| Teslovich 2010 LDL (DEPICT example, 1,692 variants) | `depict/example/ldl_teslovich_nature2010.txt.gz` | lifted with the UCSC chain: 1,686 lifted (99.6%), 1,679 in the MAF 0.01 QC set (99.2%); panel ID = input rsID for every variant found (`logs/p4_lift_teslovich.md`) | as shipped |
| GLGC 2021 EUR LDL-C (Graham et al. 2021, GCST90239658) | GWAS Catalog, MD5-checked (`logs/p4_download_glgc.log`) | harmonised GRCh38 file: 44.0 M variants, 96,725 at P <= 5e-8 (91.3% of them in the MAF 0.01 QC set) | GRCh37 file: 45.6 M variants, 102,317 at P <= 5e-8 (89.6% in the hg19 panel) |
| known-answer GWAS | `scripts/p4_known_answer.py` | 10.6 M variants, null phenotype plus 60 planted signals | - |

P values that underflow to 0 in the GLGC files (923 GRCh38, 974 GRCh37) were set to 1e-300 (`logs/p4_glgc_inputs.md`).

## 2. Teslovich LDL, example gene sets (direct comparison with the Phase 1 baseline)

Three replicate runs each with DGI and EUR-503 null GWAS on GRCh38, compared with the Phase 1 hg19 runs (Python 3
baseline, a second Python 3 replicate and the original Python 2.7 run). Ranges over the 3 pairs in each group
(`logs/p4/tes_pairwise.json`, `logs/p4/tes_*.md`):

| comparison | gene prioritization rho | tissue rho | top-10 genes shared | top-10 tissues shared | genes-in-loci Jaccard |
|---|---|---|---|---|---|
| hg19 replicates (noise floor) | 0.994-0.999 | 0.996-0.999 | 10 | 8-10 | 1.00 |
| GRCh38 replicates, DGI nulls | 0.998-0.999 | 0.998-0.999 | 10 | 9 | 1.00 |
| GRCh38 replicates, EUR-503 nulls | 0.997 | 0.997-0.999 | 10 | 9-10 | 1.00 |
| GRCh38 DGI vs EUR-503 nulls | 0.990-0.994 | 0.995-0.996 | 10 | 8-10 | 1.00 |
| hg19 vs GRCh38, DGI nulls | 0.973-0.978 | 0.958-0.962 | 10 | 8-9 | 0.892 |
| hg19 vs GRCh38, EUR-503 nulls | 0.963-0.969 | 0.948-0.951 | 10 | 8-9 | 0.892 |

- Loci: 49 (hg19) vs 50 (GRCh38), 48 matched by gene content (`logs/p4/tes_locus_diff.md`). The LDLR region is one
  hg19 locus and a separate GRCh38 locus; one locus near the 5e-8 threshold is present in only one build on each side
  (chr1:55.3 Mb lead P 2.0e-8 on GRCh38; a chr5 locus on hg19). 7 genes leave loci (1 of them is not in the GRCh38
  annotation) and 12 genes join loci, all from changed LD boundaries (median locus width 101 kb hg19, 89 kb GRCh38).
- Top 10 genes are the same on both builds (TM6SF2, TMEM116, APOC4, NPC1L1, POLK, GPAM, CYP7A1, ALDH2, APOA5 ...);
  the top tissues are Hepatocytes and Liver in every run.
- FDR bins near a threshold are not reproducible between replicates of the same setup: tissues at FDR < 0.05 range
  0-11 across GRCh38 replicates and 5-7 across hg19 replicates. Compare nominal P values or ranks, not FDR counts.

## 3. Teslovich LDL, full gene sets (10,968)

`logs/p4/tesfull_hg19_vs_hg38.md` (one run per build, DGI nulls):

| result | rho | top-10 shared | FDR < 0.05 hg19 / GRCh38 / shared |
|---|---|---|---|
| gene prioritization | 0.984 | 9/10 | 38 / 35 / 34 |
| gene sets | 0.959 | 7/10 | 367 / 383 / 309 |
| tissues | 0.962 | 8/10 | 5 / 7 / 5 |

The top gene sets are lipid and cholesterol sets on both builds (7 and 9 of the top 10); the top tissue is Hepatocytes.

## 4. GLGC 2021 EUR LDL-C, full gene sets

`logs/p4/glgc_hg19_vs_hg38.md` and `logs/p4/glgc_dgi_vs_eur.md`:

| comparison | loci | gene prio rho | gene sets rho | tissues rho | FDR < 0.05 genes (A / B / shared) | gene sets | tissues |
|---|---|---|---|---|---|---|---|
| hg19 vs GRCh38 (DGI nulls) | 645 / 620 (613 / 595 matched) | 0.982 | 0.974 | 0.988 | 1,039 / 972 / 844 | 1,987 / 1,990 / 1,712 | 65 / 71 / 63 |
| GRCh38 DGI vs EUR-503 nulls | 620 / 620 | 0.998 | 0.994 | 0.996 | 972 / 996 / 960 | 1,990 / 1,984 / 1,877 | 71 / 65 / 64 |

- Genes in loci: Jaccard 0.831 between builds (2,484 hg19, 2,592 GRCh38).
- Top gene sets on both builds: PPAR-alpha regulation of lipid metabolism, PPARA activates gene expression,
  decreased circulating cholesterol, abnormal liver physiology, CREBBP PPI subnetwork, abnormal hepatocyte morphology.
- Top tissue Liver on both builds (P 6.1e-11 hg19, 1.9e-11 GRCh38); next are Ileum, Fetal Blood, Small Intestine,
  Adrenal Cortex.
- The hg19 background used 494 of 500 null GWAS: the 5 DGI nulls with negative P values in the original files (as
  in original DEPICT) and null 304, whose PLINK 1.9 process wrote a complete result and then never exited (killed
  after 18 h; DEPICT skipped it). DEPICT requires >= 90%.

## 5. Known-answer simulated GWAS

`scripts/p4_known_answer.py`, `logs/p4/known_answer_5e8.md`. A null GWAS (plink2 `--glm` on a random N(0,1)
phenotype in EUR-503, MAF 0.01 set) with 60 signals added by LD (z += sqrt(ncp) * r, ncp ~ U(40, 150), r^2 >= 0.01
within 1 Mb of a lead variant inside the gene): 40 genes from GO:0060271 (cilium morphogenesis) and 20 genes
specific to pancreas; all genes >= 2 Mb apart, outside the MHC. Full gene sets, EUR-503 nulls, 5e-8.

| what was planted | result |
|---|---|
| 60 loci | 66 DEPICT loci; 59/60 planted leads inside a locus |
| gene set GO:0060271 | rank 2 of 10,968 (P 1.4e-10, FDR < 0.01); rank 1 is "abnormal embryonic cilium morphology"; 9 of the top 20 sets are cilium sets |
| tissue Pancreas | rank 12 of 209 (P 1.6e-4, FDR < 0.01); the top tissues are ciliated epithelia (driven by the 40 cilium genes) |
| the causal genes | ranked first among the genes of their locus for 52/60 (median 3 genes per locus); 59 genes at FDR < 0.05, 41 of them planted |

## 6. PLINK2 vs PLINK 1.9 clumping on GRCh38

Same data (MAF 0.01, DGI nulls); only `clumping_engine` differs. The PLINK 1.9 runs build their backgrounds with the
original file-based path (every null GWAS clumped by PLINK 1.9: about 6 h per new number of loci on the GRCh38 panel;
the PLINK2 cache takes minutes). `logs/p4/engine_tes_plink2_vs_plink19.md`, `logs/p4/engine_glgc_plink2_vs_plink19.md`:

| GWAS | loci PLINK2 / PLINK 1.9 | genes-in-loci Jaccard | gene prio rho | gene sets rho | tissues rho | top-10 genes / sets / tissues shared |
|---|---|---|---|---|---|---|
| Teslovich (example sets) | 50 / 49 (46 identical) | 0.993 | 0.991 | (4 sets) | 0.995 | 10 / - / 9 |
| GLGC 2021 (full sets) | 620 / 618 | 0.984 | 0.997 | 0.995 | 0.996 | 8 / 8 / 8 |

GLGC FDR < 0.05 (PLINK2 / PLINK 1.9 / shared): genes 972 / 1,013 / 950, gene sets 1,990 / 2,006 / 1,881, tissues
71 / 68 / 68. In Teslovich PLINK 1.9 picks two other lead SNPs in the APOE region and joins PLINK2's two loci there
into one; the other differences are boundary shifts (SORT1/CELSR2) and one narrower locus (CETP). The engine effect
is about the size of the DGI vs EUR-503 null GWAS effect and much smaller than the build effect, so PLINK2 (the
template default) is a safe replacement for PLINK 1.9. Both engine runs skipped the same 5 DGI nulls (57, 69, 71,
171, 182).

## 7. Problems found and fixed in Phase 4

| problem | effect | fix | check |
|---|---|---|---|
| DEPICT Java stores null P values for at most 5,000 genes in loci (`int nrRepsYDim = 5000`) | ArrayIndexOutOfBoundsException at about 3,700 loci (cutoff 0.05) | working `Depict.jar` patched to 20,000 (one bytecode constant; `scripts/p4_patch_jar.py`); original/ untouched | javap: one changed instruction; Teslovich replicate with the patched jar: rho 0.997 / 0.998, same top 10 |
| after an uncaught exception the Java process never exits (thread pool not shut down) | the 0.05 known-answer run hung for 23 h | `run_java_checked`: kill Java 60 s after `Exception in thread "main"` appears and stop with the error | mock crash test; hg19 regression |
| the port stopped on a PLINK 1.9 clumping failure in the null GWAS loop; original DEPICT ignored PLINK's exit status and skipped the null | hg19 GLGC failed at DGI null 57 | skip the null with the original message; the >= 90% minimum is still checked | hg19 GLGC run: 494/500 nulls used |

hg19 regression after these changes (`logs/p4/regress_hg19.log`): loci-only run byte-identical to the Python 3
baseline (`.clumped`, `_depict.tab`, `_loci.txt`); full example run: identical loci, gene rho 0.999, tissue rho
0.997, top 10 genes identical (the hg19 replicate noise floor).

## 8. A bug in the comparison script found while writing this report

`scripts/compare_depict_outputs.py` counted gene-prioritization FDR bins with the gene set / tissue labels (`<0.01`),
but gene prioritization writes `<=0.01`, so genes at FDR <= 0.01 were not counted. Gene set and tissue counts were not
affected. Fixed; all reports in `logs/p4/` were regenerated with `scripts/p4_compare_all.py`. The known-answer
evaluation had the same problem: corrected, it shows strong gene prioritization (41 planted genes at FDR < 0.05
instead of 1).

## 9. Not done / limits

- No 0.05 runs (user decision 2026-11-20: not needed). Sizing done before that decision: the GLGC loci-only step at
  0.05 (EUR-503 nulls; DGI nulls stop at P ~0.056) gives 2,729 loci containing 17,427 of 19,519 genes (89%), so gene
  set and tissue enrichment would have little contrast; the Java step was estimated at 12-15 h (known answer, 3,656
  loci) and 15-30 h (GLGC) at 12 threads. Configs `configs/p4_glgc_005*.cfg`, `configs/p4_ka_005.cfg`; loci in
  `runs/p4_glgc_005_loci/`.
- One run per configuration with the full gene sets (replicates only for the example gene sets).
- The known-answer test uses a single simulation (one seed).
- FDR values are coarse bins (<=0.01, <0.05, <0.20, >0.20) and change between replicates near a threshold.
