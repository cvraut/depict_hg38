# P1: how the DEPICT collection and null GWAS backgrounds were built, and how to rebuild them on GRCh38

Scope: this follows on from `logs/p1_source_audit.md` §2.4, §2.5 and §3 and does not repeat them. Everything here is read-only analysis.
Scripts used: `work/p1_method/scripts/{coll.py,genes.py,logs.py,clumped.py}`. Raw output: `work/p1_method/coll_out.txt`.
`panelfreq.frq` (2 GB) was deleted after use, as the brief asked.

## Sources (short quotes, under 15 words each)
- [P] DEPICT paper: Pers et al. 2015, Nat Commun 6:5890. https://doi.org/10.1038/ncomms6890 , https://pmc.ncbi.nlm.nih.gov/articles/PMC4420238/ (full text via PubMed Central).
  The supplementary PDF (`NIHMS682773-supplement-Supplement.pdf`) could not be read: PMC served only a download stub, Europe PMC returned 403, and I did not download files.
  Supplementary Notes 2 and 3 (null-GWAS dataset comparison; 200 vs 500 vs 900 null GWAS) are therefore not quoted here.
- [S] SNPsnap paper: Pers, Timshel, Hirschhorn 2015, Bioinformatics 31:418. https://doi.org/10.1093/bioinformatics/btu655 , https://pmc.ncbi.nlm.nih.gov/articles/PMC4308663/
- [SD] SNPsnap documentation. The live page https://data.broadinstitute.org/mpg/snpsnap/documentation.html returned 503, so I read the same HTML from the SNPsnap repository (`web/documentation.html`, `web/faq.html`). That file still contains the commented-out Phase 1 text.
- [SG] SNPsnap source code: https://github.com/pascaltimshel/snpsnap (HEAD 2021-02-11). Files used: `precomputation/gen_frq.sh`, `get_duplicates.py`, `plink_matched_SNPs.py` and `_broad.py`, `parse_matched_SNPs.py` and `_broad.py`.
  Production v1 is the Phase 1 CEU+GBR+TSI build; production v2 is the Phase 3 EUR/EAS/WAFR build.
- [DGI] Saxena et al. 2007, Science 316:1331. https://doi.org/10.1126/science.1142358 (PubMed abstract)
- [B] Measured directly from the bundle in this session: the collection file, the panel bim, PLINK `--freq` on the panel, and the 10,946 clump `.log` and `.clumped` files under `data/backgrounds/nloci*`.

## A. Collection (`ld0.5_collection_1000genomespilot_depict_150429.txt.gz`)

| # | Parameter | Value | Evidence | Confidence |
|---|---|---|---|---|
| A1 | Reference panel | 1KG Phase 1 v3 (20101123) `snps_indels_svs`, **CEU+GBR+TSI unrelated, n=268**. This is not all of EUR (n=379). | [SD, Phase 1 text]: "phase 1 genotype data for 268 samples from the CEU, GBR and TSI". [SG] `gen_frq.sh`: `prefix_in=CEU_GBR_TSI_unrelated.phase1_release_v3.20101123.snps_indels_svs.genotypes`. [P]: "1000 Genomes Project Phase 1 CEU, GBR and TSI". | known |
| A2 | Size | [SD]: "9,239,614 biallelic, uniquely mapped SNPs". The file has 9,239,613 rows, all with unique chr:pos. | [SD], [B] | known |
| A3 | Variant types | All types: SNVs, indels and SVs. [SD]: "single nucleotide variants (SNPs), indels and larger structural variants". The collection has 8,411,058 SNVs, 826,113 indels and 2,442 SVs (esv). By ID: rs about 99.5%, chr:pos about 0.5%, esv about 0.03%. | [SD], [B] | known |
| A4 | MAF filter | `--maf 0.01` within the 268 samples. [SG] `gen_frq.sh`: `pmaf=0.01 # Only include SNPs with MAF >= 0.01`. [B]: 0 of about 6.1M SNVs with minor allele count ≤5 (MAF ≤0.0093) are in the collection; 99.94% of SNVs with MAC 6 (MAF 0.0112) are in. The same sharp cutoff holds for indels and SVs. | [SG], [B] | known |
| A5 | Other QC | `--geno 0.1 --hwe 0.000001`, run in PLINK 1.07 (`--noweb`). [SG] `gen_frq.sh`: `phwe=0.000001 #10^-6`. The live docs show `--hwe 10e-6` (that is 1e-5), but that text describes the Phase 3 build (v2); the Phase 1 script uses 1e-6. [B]: 0.06–0.8% of common SNVs are missing from the collection, and the share rises with MAF (0.06% at MAF ~1% to 0.8% at MAF 0.3–0.5), which is the pattern an HWE filter produces. Phase 1 genotypes have no missing data, so `--geno` removes nothing. | [SG], [B] | known (filter values); inferred (that HWE explains the losses) |
| A6 | Duplicates | Every copy of a duplicated rsID is removed (`get_duplicates.py`, then `plink --exclude`). After that, one variant is kept per chr:pos: the collection is indexed by `chr:pos` and has 0 duplicate positions. Which variant is kept when a SNV and an indel share a position is unknown (the first in file order is likely). | [SG], [B] | known / inferred |
| A7 | LD computation | `plink --bfile <QC'd> --r2 --ld-snp-list <batch> --ld-window-kb 1000 --ld-window-r2 0.5 --ld-window 99999` ([SG] `plink_matched_SNPs.py:141-145`). This is genotype-based r², computed only among QC-passing variants. | [SG] | known |
| A8 | r² threshold | 0.5. In the PLINK report filter a pair is kept at r² ≥ 0.5. [P]: "most distal SNPs in either direction with LD r2>0.5". | [P], [SG] | known |
| A9 | Locus boundaries | `locus_start` = min(BP_B) and `locus_end` = max(BP_B) over all PLINK `.ld` rows for the SNP. The SNP's own row counts, so with no LD partners start = end = pos (`parse_matched_SNPs.py`, up/down). [B]: pos always lies inside [start, end]; 717,878 loci are a single point; 99.9% of boundaries fall on a collection SNP and 100% fall on a panel variant. The other ~0.1% are QC'd variants dropped later by chr:pos de-duplication. | [SG], [B] | known |
| A10 | Maximum extension | ±1,000 kb per side (`--ld-window-kb 1000`). [B]: maximum upstream and downstream extension are both exactly 1,000,000 bp; maximum span is 1,999,966 bp; 4,918 loci extend ≥999 kb upstream. Distribution: median span 74 kb, 90th percentile 340 kb, 99th percentile 1.05 Mb. | [SG], [B] | known |
| A11 | Genes in locus | Gene-body overlap, not TSS. The SNPsnap rule uses strict inequalities: gene start or end lies strictly inside (up, down), or the gene spans the whole locus. [SD]: "genes overlaping with the locus boundaries". DEPICT's `snpsnap_to_depict_collection.py` then keeps only DEPICT genes. [B]: recomputing this rule with DEPICT's own GRCh37 annotation reproduces `genes_in_locus` exactly for 51,725 of 51,871 sampled chr21/22 SNPs (99.72%). The mismatches are genes whose coordinates differ between annotation versions (e.g. ENSG00000160194). | [SG], [SD], [B] | known |
| A12 | Gene annotation | SNPsnap v1: `ensg_mart_ensembl64_buildGRCh37.p5.tab` (Ensembl 64), per `parse_matched_SNPs.py`. The v2/Phase 3 build moved to GENCODE through Ensembl GRCh37.p13 BioMart (downloaded 2015-02-26). Which of the two produced the 150429 v1 table is not certain; the 0.3% mismatch in A11 fits either. DEPICT then intersects with its own 19,987-gene GPL570 annotation. | [SG], [SD] | inferred (Ensembl 64 likely) |
| A13 | Nearest gene | Recomputed in DEPICT's script as the nearest TSS among DEPICT genes (TSS = start on the + strand, end on the − strand). SNPsnap's own field uses "nearest 5′ start site … if within a gene, that gene's start" ([SD]), but it is not what the DEPICT file carries. [B]: nearest DEPICT TSS = `nearest_gene` for 99.67% of sampled rows. | audit §3.1, [B] | known |
| A14 | Chromosomes | Autosomes 1–22 only. No X in the file; chrX was added to SNPsnap only in the Phase 3 build ([SD]: "March 2015: X chromosome included"). | [B], [SD] | known |
| A15 | Build | GRCh37/hg19 | [P]: "genome build GRCh37" | known |

## B. Null GWAS (`null_gwas/dgi_1kg_hg19_null_{1..500}.tab.gz`, not shipped)

| # | Parameter | Value | Evidence | Confidence |
|---|---|---|---|---|
| B1 | Genotype cohort | Diabetes Genetics Initiative (DGI). [P]: "genome-wide CEU genotype data from the Diabetes Genetics Initiative". [DGI]: "1464 patients with T2D and 1467 matched controls"; "386,731 common single-nucleotide polymorphisms" analysed. The samples are Finnish and Swedish (Botnia/Sweden) on the Affymetrix 500K array; I recalled these two details from the Saxena main text, which I did not re-read in this session. | [P], [DGI] | known (N); inferred (array and ancestry) |
| B2 | Imputation | The bundle's version is DGI imputed to 1000 Genomes on hg19 (`dgi_1kg_hg19`). Missing-ID formats point to an IMPUTE-style panel: `chr15:79653322:D`/`:I` and `MERGED_DEL_2_*` (1KG Phase 1 integrated v3 legend IDs). [SD] FAQ calls `chr1:...:D` "IMPUTE-format". The software (IMPUTE2 vs minimac) and exact panel are not stated anywhere. [P]'s benchmarks used "HapMap Project release 2 imputed DGI" for the older null GWAS. | [B], [SD], [P] | inferred |
| B3 | Variants per null GWAS | About **9.06M variants** in total, estimated as mean (4,120.5 in panel + 407.2 missing) / 5e-4 over 495 null GWAS. The p1=2.5e-3 runs give 8.92M. About 8.24M of these match panel IDs. A ~9M count after 1KG imputation suggests a MAF ≥ ~1% and/or INFO filter, but the actual MAF and INFO thresholds are unknown. | [B] | measured; filters unknown |
| B4 | Matching to the panel | By SNP ID. 8.99% of top variants are missing from the panel: 200,052 `chr:pos:I/D` indels, 834 `chr:pos`, 661 `MERGED_DEL_2*`, 1 rs, summed over 495 GWAS at 5e-4. All 544,452 clump index variants are rs IDs, so in practice only rs-named SNVs and indels took part. No PLINK "N top variant IDs missing" summary line exists (PLINK 1.90b3 prints one warning per ID). | [B] | measured |
| B5 | Coverage | Measured from clump index SNPs in nloci4 and nloci774. **chr6 index SNPs stop at 115,995,659** (chr6 is 171 Mb) and **chr7 index SNPs stop at 30,041,253** (chr7 is 159 Mb). Every other autosome is covered end to end. No chrX. This looks like truncated imputation chunks or files in the original null GWAS (about 185 Mb, roughly 6% of the genome, carries no null signal). | [B] | measured |
| B6 | Phenotype | Gaussian, simulated independently of genotype. [P]: "random draws from N(0,1) distribution" with "no genetic basis". No covariates are mentioned. | [P] | known |
| B7 | Association model and software | Not stated for DGI. [P] used PLINK for the HAPGEN-simulated GWAS ("We used PLINK to perform GWAS"). For DGI, a linear model on dosages (PLINK `--dosage`, SNPTEST or ProbABEL) is likely. | [P] | unknown |
| B8 | Number of null GWAS | 200 in the paper ([P]: "We computed 200 GWAS"; also "no major differences between using 200, 500 or 900"). The bundle and code use **500** (`number_random_runs: 500`; IDs 1..500 in the logs; 495–500 present per dir). The code requires at least 90% of the background files. | [P], [B], cfg | known |
| B9 | Null GWAS statistics at p1=5e-4 | Clumps per GWAS: mean 1,100, median 1,090, range 934–2,307. Variants with p<5e-4: mean 4,528 including missing. Minimum p per GWAS: median 1.24e-7, 5th–95th percentile 2.2e-9 to 7.6e-7, overall minimum 9.1e-16. 150 of 495 null GWAS (30%) contain p<5e-8, more than a well-calibrated common-variant null would give. This points to rare or imputed-variant noise or slight inflation. | [B] | measured |
| B10 | Software and settings used in the bundle | PLINK v1.90b3w (10,742 logs) and v1.90b3m (198 logs). 9,344 logs at p1=5e-4 and 1,596 at 2.5e-3. | [B] | measured |

## C. Background loci for each nloci (how they are made)
- [P]: "varying the SNP association P value cutoff until the number of independent top loci" equals the input.
  The code (`depict_library.py:236-307`) does this for each null GWAS i:
  1. Clump with `--clump-p1 5e-4 --clump-kb 500 --clump-r2 0.1` on the 268-sample panel.
  2. Build DEPICT loci from the collection, apply the MHC 25–35 Mb exclusion, merge loci that overlap by genes, and sort by p.
  3. If fewer than N loci result, multiply p1 by 5 (5e-4, 2.5e-3, …) and repeat.
  4. Write the top N loci as `permutation{i}.txt.gz`.
- The result for each N is a top-N truncation of the same per-GWAS null loci. They differ only when relaxation changed the merges (audit §3.3).
- At 5e-4 a null GWAS yields about 1,100 clumps, roughly ~1,000 DEPICT loci after merging and MHC removal. That is why large N (714, 774) needed the 2.5e-3 relaxation.
- Java then pools these loci and samples 1,000 gene-density-matched sets, requiring ≥10 candidates. [P]: "pool of loci is used to sample 1,000 collections".

## D. Reproduction recipe for GRCh38 with the NYGC 1kG 30x panel

### D1. Collection: can be reproduced very closely
1. **Samples.** Use NYGC 30x unrelated CEU (99) + GBR (91) + TSI (107) = 297 from the 2,504 unrelated set. This matches the original CEU+GBR+TSI choice, which had 268 Phase 1 samples. EUR-503, the SNPsnap Phase 3 choice, is a defensible alternative, but it is not the original choice. Exclude related samples (the 698 trio members).
2. **Variants.** Autosomes 1–22, PASS calls, biallelic SNVs and indels.
   - Drop multiallelic sites, or split them with `bcftools norm -m-` and then drop positions that share chr:pos with another variant. The original used biallelic, uniquely mapped variants.
   - The NYGC SNV/indel callset has no SVs. The original had 2,442 SVs (0.03%). Omit them; the effect is negligible.
3. **IDs.** Use a unique ID such as `chr:pos:ref:alt`, or the rsID where it is unique. It must be the same ID in the panel bim, the collection `snp_id` and the null GWAS `SNP` column. The original matched by ID and silently lost about 9% of indels; do not reproduce that.
4. **QC (PLINK 1.9, within the 297 samples).** Run `--maf 0.01 --geno 0.1 --hwe 1e-6`, plus PLINK 1.9's `--hwe` midp default if you want to stay conservative. Then remove every copy of a duplicated ID and keep one variant per chr:pos.
   Optionally add `--snps-only just-acgt` to the indel run; the original included indels, so keep them.
5. **LD.** Run `plink --bfile QC --r2 --ld-window-kb 1000 --ld-window 99999 --ld-window-r2 0.5` with every variant as the `--ld-snp`. Run per chromosome in batches; the output is large, so stream min/max BP_B per SNP rather than storing the `.ld` files.
   - PLINK 1.9 and the original PLINK 1.07 give the same genotype r². Keep `--ld-window-r2 0.5`, which reports r² ≥ 0.5.
6. **Bounds.** For each SNP, `locus_start` = min BP_B and `locus_end` = max BP_B over all partners including itself. This caps the extension at ±1 Mb.
7. **Genes.**
   - `genes_in_locus`: DEPICT genes (the 19,987 Ensembl IDs, with GRCh38 coordinates from one fixed Ensembl release, e.g. the GENCODE release used for the hg38 annotation file) under the strict-overlap rule in A11. Restrict to the same gene universe as the hg38 `GPL570…` annotation.
   - `nearest_gene`: nearest TSS among DEPICT genes (+ strand = start, − strand = end).
   - Computing these directly from the hg38 DEPICT annotation is equivalent to SNPsnap plus DEPICT's filter (99.7% concordant on hg19), and it removes the dependency on SNPsnap's Ensembl 64.
8. **Output.** Write the same 8 columns and the same chr:pos index on hg38 positions. Expect about 10–11M rows, since NYGC is more sensitive than Phase 1. MAF ≥1% in 297 samples means MAC ≥6 of 594.

Parts that cannot be exact: Phase 1 genotype calls versus NYGC 30x calls, the 268 versus 297 samples, the missing SVs, and Ensembl 64 versus the hg38 release. None of these change the method.

### D2. Null GWAS: the original data cannot be reproduced exactly
- The DGI individual-level genotypes are access-controlled, and the imputed `dgi_1kg_hg19_null_*` files are not distributed. Even with DGI access, you would have to re-impute it.
- [P] reports that results do not depend on the genotype set ("nor were results dependent on the particular set of genotype data"), and its type-1 error analysis used HAPGEN-simulated genotypes. Both support using a substitute.

Options, most faithful first:
1. **Real European cohort.** Use a European case/control or population cohort of about 3,000 people (matching DGI's 2,931), for example any dbGaP cohort you already have access to.
   - Impute to the NYGC 1kG 30x panel on GRCh38 (Michigan or TOPMed server, or Beagle 5 / minimac4), then keep INFO/R² ≥0.8 and MAF ≥0.01.
   - Simulate 500 phenotypes as N(0,1) with a recorded seed per replicate. Run `plink2 --glm` linear (or `--dosage`) with no covariates.
   - Set the `SNP` column to exactly the panel IDs. Write gzipped files with `SNP` and `P` columns.
2. **Open-data substitute.** Simulate about 3,000 individuals with HAPGEN2 (or msprime/stdpopsim conditioned on haplotypes) from the phased NYGC CEU+GBR+TSI haplotypes over all autosomal QC'd collection variants. Then run 500 N(0,1) GWAS with PLINK 2.
   This matches [P]'s own HAPGEN validation route and keeps IDs and LD consistent with the panel. Recommended if no cohort is available.
3. **Panel samples only.** Running GWAS on the 297 or 503 panel samples is cheap. LD is consistent with the panel, but low-MAF p-values are poorly behaved at small N, so restrict to MAF ≥5% or use a permutation-based test. This is the least faithful option.

For all three options:
- Use autosomes only, with full coverage. Do not reproduce the original chr6 >116 Mb and chr7 >30 Mb gaps.
- Keep 500 null GWAS. 200 is the paper's minimum; the code requires 90% of `number_random_runs`.
- Then regenerate `nloci{N}` exactly as the code does: PLINK 1.9 clump `--clump-p1 5e-4 --clump-kb 500 --clump-r2 0.1` on the hg38 panel bfile, then the ×5 relaxation, the MHC 25–35 Mb exclusion (still valid on hg38, audit §2.3), and top-N.
- Sanity targets from the original at p1=5e-4: about 1,100 clumps (range 934–2,307) and about 4,500 variants at p<5e-4 per GWAS when M ≈ 9M. At M variants, expect about M × 5e-4 top variants.

Parts that cannot be reproduced: the DGI genotypes, the DGI imputation and its filters, the original random seeds, the association software, the original coverage gaps, and the ID-based indel loss. The hg19 null loci therefore cannot be byte-identical. They are build-independent only at gene level (audit §3.4, option b). That is a cheap fallback for validating the hg38 pipeline against the original bundle.
