# P1 — DEPICT source audit (for GRCh38 / Python 3 / native Windows port)

Scope: `original/depict` (github perslab/depict @ 0133ea9) + data bundle `original/bundle/DEPICT` (rel194 src + data; extraction was still in progress during the audit: 87 -> 339 background dirs observed).
Paths below are relative to `original/depict/` unless prefixed `bundle/`. `lib` = `src/python/depict_library.py`, `drv` = `src/python/depict.py`, `PPA` = `src/java/src/depict/PerformPathwayAnalysisSusceptibilityLoci.java`.
Nothing under `original/` was modified. Read-only inspection only (gzip heads, awk counts, diffs).

Method reference used for section 3: Pers et al. 2015, Nat Commun, retrieved via PubMed/PMC (PMC4420238) — [doi:10.1038/ncomms6890](https://doi.org/10.1038/ncomms6890).

---------------------------------------------------------------------------------------------------

## 0. Headline findings (read this first)

1. **Matching of user SNPs is by position, not rsID.** Input `chr:pos` -> looked up in the PLINK `.bim` (`chr:pos` -> bim ID) to get an ID PLINK can clump (lib:322-363); PLINK `.clumped` CHR/BP are turned back into `chr:pos` (lib:164) and matched against the collection file index `chr:pos` (lib:169). rsIDs are only a transport key for PLINK. => For hg38 the GWAS, .bim and collection must all be in the same build *and* the same chromosome naming ("1", not "chr1"; X handling see §2).
2. **The Java core never uses SNP or locus coordinates.** It reads only gene IDs from loci/background files (cols 5,6; PPA:79-82, 486-520, 653-686). All genomic coordinates in Java come from the gene annotation file (PPA:142-208), which is used for: gene ORDER (background loci are stored as contiguous index ranges in that order), MHC gene exclusion, chr<=22 filter, 500 kb "outside loci" distance, and output text. Gene-annotation file must be **sorted by chr, then position**, in the target build.
3. **Background ("null") loci are a POOL, not per-run matches.** Java reads every `*permutation*` file in the `nloci{N}_...` dir, converts each null locus to `(startGeneIndex, nGenes)`, pools them, and for each real locus samples null loci with nGenes in [0.93n, 1.1n] (widened until >=10 candidates) for nrPerms+nrReps (=550) collections (PPA:625-757). The background files only contribute gene lists.
4. **Null GWAS inputs are not in the bundle.** drv:58 hardcodes `background_data_path/null_gwas/dgi_1kg_hg19_null_{i}.tab.gz` (i=1..500). Not present anywhere in repo or bundle. Only precomputed `nloci{N}` dirs ship (N in {4..774}, ~339+ dirs). A GWAS yielding an N with no dir triggers regeneration, which will silently fail (see §1.6) and can make Java loop forever (PPA:722-733 `while(true)` with empty pool).
5. **Java jar != Java source.** `dist/Depict.jar` (built 2017-04-24) contains `exportCofuncAndExit/exportCofuncType/exportCofuncLabel` (args 24-26); `PPA.java` at 0133ea9 parses only args 0-23 (PPA:32-55). Rebuilding from source loses the cofunc-export feature (harmless for normal runs since extra args are ignored). No JDK is installed on this machine (`java`, `javac` not on PATH).
6. **Py3 blockers**: print statements (drv:90,93; lib:212,223,233,319,438), `ConfigParser` (drv:5), TabError (lib:80, mixed indentation also lib:294-298), `.ix` (removed pandas 1.0), `DataFrame.append` (removed pandas 2.0), `DataFrame.sort` (removed pandas 0.20 — already broken under the Dockerfile's pandas 0.24.2!), bytes from subprocess/gzip.
7. **Windows blockers**: drv:16-17 derives the install path by splitting `__file__` on `/` (breaks with backslashes); `os.system("gzip ...")` lib:291; `plink` on this machine's PATH resolves to **PuTTY's plink.exe** (`C:\Program Files\PuTTY\plink.exe`) — must use an explicit PLINK 1.9 path.
8. **Latent bug that becomes fatal in a port**: `record_sex_chr_snps` (lib:92-96) flags SNPs whose chr IS in `'1'..'22'` (string) as "non-autosomal" and drops them. It is harmless today only because pandas parses `chr` as int, so the comparison is always False. If a port reads chr as str, **every autosomal SNP is dropped**.

---------------------------------------------------------------------------------------------------

## 1. Pipeline trace (depict.py + depict_library.py)

### 1.1 Config / paths (drv:9-86)
- drv:16-17 `depict_path` = realpath(__file__) split on '/' minus last 3 parts (=repo root). drv:18 `data_path="data/"` (unused). drv:19 appends `<depict_path>/src/python` to sys.path.
- Any config path that `startswith("data/")` is prefixed with `depict_path` (drv:46,53,57,72-80). Other paths used as-is.
- drv:58 `null_gwas_prefix = "{background_data_path}/null_gwas/dgi_1kg_hg19_null"` (hardcoded, build in name).
- drv:63 `java_executable="java"` (hardcoded, from PATH). drv:64 jar `<root>/src/java/dist/Depict.jar`.
- drv:97-98 log `<analysis_path>/<label>_log.txt`. drv:99 hardcoded contact e-mail.
- drv:103-109 background dir suffix:
  `nperm{number_random_runs}_kb{plink_clumping_distance}_rsq{plink_clumping_r2}_mhc{mhc_start}-{mhc_end}_col{basename(collection_file) minus ".txt.gz", '_'->'-'}/`
  e.g. `nperm500_kb500_rsq0.1_mhc25000000-35000000_colld0.5-collection-1000genomespilot-depict-150429/` ("colld0.5" = literal "col" + "ld0.5"). Note `rsq` is `str(float)` -> "0.1"; collection basename via `split("/")` (Windows-unsafe).
  Full dir: `{background_data_path}/nloci{N}_{suffix}` (lib:238, drv:126).

### 1.2 Step A — write PLINK input (`write_plink_input`, lib:317-369), called drv:114
1. Reads the WHOLE `.bim` into a dict `"{bim_chr}:{bim_pos}" -> bim_id` (lib:322-329; cols 0,3,1). Duplicate positions: last one wins. (Full panel bim is 1.18 GB / 38.2M variants -> multi-GB dict; a WGS hg38 panel will be worse.)
2. Reads the GWAS file (gzip if `'.gz' in filename`, lib:332), splits by configured separator (lib:338, `get_separator` lib:17-29).
3. Header row gives column indices by name (lib:339-345). Marker either `marker_col` "chr:pos" (lib:346-349) or `chr_col`+`pos_col` (lib:350-356). Chr "X" -> 23 (lib:347, 351-352); anything else -> `int()` (so "chr1", "Y", "MT", "XY" crash with ValueError).
4. Writes `<analysis_path>/<label>_depict.tab` with header `SNP_chr_pos SNP Chr Pos P` (lib:333). SNP = bim ID if `chr:pos` in bim, else literal `NA` (lib:360-363). Unmapped SNPs below cutoff are logged (lib:365-369). No MHC/sex-chr filtering here despite the log message text.
   - Key implication: chr code in the GWAS ("23") must equal the bim chr code as text. Bundle bims use "1".."22" only (noduplicates bim ends at chr22; ldl bim has a subset of autosomes).

### 1.3 Step B — clumping + loci (`write_depict_loci`, lib:210-313), called drv:117
1. Reads collection (gzip TSV, index col 0 = `chr:pos`) (lib:216) — 9,239,613 rows, ~221 MB gz, loaded fully in pandas.
2. Reads gene annotation, `usecols=[0,2,3]` -> index ensembl_id, cols ensembl_bp_start, ensembl_bp_end (lib:219).
3. PLINK clump (`run_plink_clumping`, lib:125-148):
   - version check (lib:131-135): runs `plink --version`, takes last two whitespace tokens as month/year; requires >= Aug 2015.
   - command (lib:138-147):
     ```
     plink --bfile <genotype_prefix> --clump-p1 <association_pvalue_cutoff> --clump-kb <plink_clumping_distance=500>
           --clump-r2 <plink_clumping_r2=0.1> --clump-snp-field SNP --clump-field P
           --clump <analysis_path>/<label>_depict.tab --out <analysis_path>/<label>
     ```
     No `--clump-p2` (PLINK default 0.01), no `--clump-allow-overlap`, no threads/memory flags. Uses the reference panel (1KG phase1 CEU+GBR+TSI, 268 unrelated, hg19) for LD.
4. `write_depict_loci_helper(<label>.clumped, ...)` (lib:152-206):
   - reads `.clumped` whitespace-delimited (lib:160); index `"{CHR}:{BP}"` of index SNPs (lib:164) — BP from the bim.
   - keeps index SNPs present in the collection (lib:169); exits if none ("check your genome build", lib:170-172).
   - MHC flag (lib:178 -> lib:84-88): chr == 6 (int) and (locus_end or locus_start strictly inside (mhc_start, mhc_end)), using the collection's LD-based locus_start/locus_end (not the SNP position, not gene-extended bounds). A locus fully spanning the window is NOT caught.
   - "non-autosomal" flag (lib:179 -> lib:92-96): inverted logic bug (see §0.8); in practice drops nothing.
   - gene-extended bounds (lib:185 -> `get_locus_gene_boundaries` lib:100-113): min/max of locus_start/end and start/end of nearest_gene + genes_in_locus from annotation file; **sys.exit if a gene is missing from annotation** (lib:112).
   - joins clump P as `gwas_pvalue` (lib:186-187).
   - per chromosome, merges loci whose gene-extended bounds overlap (+-1 bp) using an IntervalTree (lib:191-194, merge_loci lib:48-80, insert_interval lib:33-44). Merged rows: snp_ids ';'-joined, locus_start/end = tree interval (gene-extended, off by 1), gwas_pvalue = min, genes = union, nearest_gene = ';'-joined. Unmerged rows keep collection LD bounds -> inconsistent coordinate semantics between merged/unmerged rows (cosmetic; Java ignores coords).
   - drops `locus_gene_boundaries`, `pos` (lib:202).
5. Writes `<analysis_path>/<label>_loci.txt` TSV: `snp_id chr locus_start locus_end gwas_pvalue nearest_gene genes_in_locus`, p formatted `%10.2e` (leading spaces) (lib:231). N = number of rows = nloci.

### 1.4 Step C — background loci (`write_background_loci`, nested, lib:236-307), called once with N = len(loci) (lib:309)
- dir = `{background_data_path}/nloci{N}_{suffix}` (lib:238).
- **If dir exists** (lib:301-305): count `*.gz` files; exit if `< number_random_runs * req_fraction_of_background_files` (500*0.9=450). Note: counts any .gz, not just permutation files.
- **If not** (lib:239-300): mkdir, then for i=1..number_random_runs (500):
  - clump null GWAS `"{null_gwas_prefix}_{i}.tab.gz"` with p1 = `background_plink_clumping_pvalue` (5e-4), same kb/r2/fields, out `{dir}/{i}` (lib:249-257). (PLINK reads gzipped --clump files.)
  - if no `.clumped` -> print and `continue` (lib:258-261) — silent skip.
  - build loci exactly like the real GWAS (lib:262-263), sort by gwas_pvalue (lib:264 uses removed `DataFrame.sort`).
  - while fewer than N loci: p *= 5, re-clump, rebuild (lib:266-282). (Message args are in the wrong order, lib:267-269.)
  - write top N loci as `{dir}/permutation{i}.txt`, same columns as loci file (lib:283-290), then `os.system("gzip ...")` (lib:291).
- `number_random_runs`, `background_plink_clumping_pvalue`, `req_fraction_of_background_files` are used ONLY here; `association_pvalue_cutoff` only for the real clump + unmapped-SNP log.

### 1.5 Step D — Java (`run_depict`, lib:391-440), called drv:122-131
- drv:125-126 N = `pd.read_csv(locus_file).shape[0]` (comma sep on a TSV; row count still right) -> `background_loci_dir`.
- Command (lib:393-424): `java -Xms512M -Xmx{heap}M -XX:+UseParallelGC -XX:ParallelGCThreads=3 -jar <Depict.jar>` + 27 positional args:
  0 background dir, 1 loci file, 2 label, 3 geneprio(0/1), 4 gsea(0/1), 5 tissue(0/1), 6 nthreads, 7 analysis_path, 8 reconstituted genesets file, 9 gene annotation, 10 tissue matrix, 11 max_top_genes, 12 nr_repititions(50), 13 nr_permutations(500), 14 mhc_start, 15 mhc_end, 16 GO map, 17 MGI map, 18 InWeb map, 19 tissue map, 20 Illumina probe->Ensembl, 21 eQTL file, 22 prioritize outside loci(0/1), 23 leave_out_chr (may be ""), 24-26 export cofunc (jar only).
- If gsea and tissue both on: two JVM runs (geneprio+gsea, then tissue) (lib:427-433); else one run (lib:434-436). stdout/stderr captured, returned as tuple and written to log via `logging.info` (drv:131). Exit codes are never checked.
- Java main: `DEPICT.main` -> `new PerformPathwayAnalysisSusceptibilityLoci(args)` (src/java/src/depict/DEPICT.java:12). Manifest Class-Path `lib/Jama-1.0.2.jar lib/jsc.jar lib/jscicore.jar lib/colt.jar lib/jsci-core.jar lib/commons-math-2.0.jar` relative to `dist/`.
- Java: loads matrix (text or `<file>.dat/.rows.txt/.columns.txt` binary; matrix/ExpressionDataset.java:76-130), computes/loads `<matrix>.Coexpression.dat` cache **next to the input matrix** (PPA:237-310) — needs write access to the data dir on first run; requires >=10 unique loci (PPA:619-622); outputs `<analysis_path>/<label>_{geneprioritization,genesetenrichment,tissueenrichment,geneprioritization_outside_input_loci}.txt` (PPA:85-88). Random sampling uses unseeded `Math.random()` (PPA:738, 883) -> runs are not bit-reproducible.

### 1.6 Failure modes relevant to the port
- Missing null GWAS + new N: dir is created, all 500 clumps fail, loop `continue`s, empty dir remains; next run fails the 90% check; this run proceeds to Java which finds 0 permuted loci and spins forever in PPA:722-733.
- Gene in collection but not in annotation -> sys.exit (lib:112).
- Java exceptions are caught and printed, not fatal (e.g. PPA:205-208), so a bad annotation file produces silently wrong results.

---------------------------------------------------------------------------------------------------

## 2. Build / position / panel / rsID dependencies

### 2.1 Input GWAS parsing — lib:317-369
- Position-based: `chr:pos` (hg19 per README "Make sure that you use hg19 genomic SNP positions"). X->23 (lib:347,351). No chr prefix handling, no Y/MT.
- rsID column in the GWAS is ignored entirely (example `ldl_teslovich_nature2010.txt.gz` has SNP,Chr,Pos,P; SNP unused).
- Unmapped SNP placeholder `NA` written into PLINK SNP field (lib:363).

### 2.2 Reference panel (PLINK bfile)
- Bundle: `CEU_GBR_TSI_unrelated.phase1_release_v3.20101123.snps_indels_svs.genotypes_noduplicates.{bed,bim,fam}` — 268 samples, 38,219,235 variants (from background PLINK logs), autosomes only, hg19, IDs are rsIDs/esv* (e.g. `esv2656593`), bim allele field may contain multi-kb SV sequences. Example config uses a 1692-SNP subset `..._ldl_teslovich_nature2010`.
- Used for (a) chr:pos->ID (lib:322-329), (b) LD in clumping for real AND null GWAS, (c) `.clumped` BP positions (lib:164) which must equal collection keys.
- PLINK requires unique IDs (hence "noduplicates"); hg38 panels with '.' IDs need IDs assigned (e.g. chr:pos:ref:alt) consistently with the null GWAS SNP field.

### 2.3 MHC exclusion
- Python, loci level: lib:84-88, chr == 6 only, window (mhc_start_bp, mhc_end_bp) = (25,000,000, 35,000,000) from cfg; tested on collection LD locus_start/locus_end. Applied to real AND null loci (same helper).
- Java, gene level: PPA:178 genes with `chr == 6 && end > HLAstart && start < HLAend` are dropped from the analysis universe (includeHLA=false, PPA:64; comment says 20-40 Mb but args give 25-35 Mb).
- Also in background dir name (drv:107-108) and in the paper ("genes within base pairs 25,000,000-35,000,000 on chromosome 6 were excluded").
- For GRCh38: the classical MHC moves only ~+0.03 Mb on chr6p (hg19 ~28.48-33.45 Mb vs hg38 ~28.51-33.48 Mb); 25-35 Mb remains a conservative superset, but the value must be consistent across loci, null loci, Java and dir name.

### 2.4 Collection file — `data/collections/ld0.5_collection_1000genomespilot_depict_150429.txt.gz`
- Header + format (head): `snpID snp_id chr pos locus_start locus_end nearest_gene genes_in_locus`
  ```
  10:100183037  10:100183037  10  100183037  100142068  100188106  ENSG00000119943  ENSG00000119943;ENSG00000107521
  5:15719465    esv2656471    5   15719465   15649764   15785038   ENSG00000250250  ENSG00000183580
  ```
- Columns: index `chr:pos` (hg19, autosomes 1-22 only); `snp_id` = panel variant ID (rsID/esv; for some, chr:pos); `chr` int; `pos`; `locus_start/locus_end` = most distal SNPs with r2>0.5 to this SNP (SNPsnap `loci_upstream/loci_downstream`); `nearest_gene` = Ensembl gene with nearest TSS (from DEPICT annotation file); `genes_in_locus` = Ensembl genes overlapping [locus_start, locus_end] restricted to DEPICT genes (may be empty).
- Stats: 9,239,613 SNPs; per chr 1:710,988 ... 22:129,083; 717,878 point loci (start==end==pos, no LD buddies); 3,612,297 empty genes_in_locus; max span 1,999,966 bp, mean 141 kb; 69,261 SNPs on chr6 25-35 Mb.
- Usage: lookup by `chr:pos` (lib:169); locus bounds -> MHC test and gene-extended merging; gene lists -> loci file -> Java. **Entirely build- and panel-specific; must be regenerated for hg38.**

### 2.5 Background (permutation) files — `data/backgrounds/nloci{N}_{suffix}/permutation{i}.txt.gz`
- Same 7 columns as `_loci.txt`:
  ```
  snp_id      chr  locus_start  locus_end  gwas_pvalue  nearest_gene     genes_in_locus
  rs6495398   15   79616077     79661309     9.97e-08   ENSG00000166557  ENSG00000166557
  ```
  N data rows, sorted by p (null GWAS top-N). hg19 coords (unused by Java). Bundle dirs also contain the PLINK `{i}.clumped/.log/.nosex` (Java ignores; Python's 90% check counts only *.gz).
- Java uses only cols 5/6 (genes_in_locus, else nearest_gene when genes empty) -> index range in annotation order (PPA:653-692). **These files are build-independent in content except through gene ORDER** — reusing the hg19 pool with an hg38-ordered annotation is possible but changes the index ranges for loci spanning reordered genes.
- Repo ships only nloci49 (example). Bundle: N in {4,...,774} (339 dirs at last count).

### 2.6 Gene annotation — `data/mapping_and_annotation_files/GPL570ProbeENSGInfo+HGNC_reformatted.txt`
- 19,987 genes. Columns: `0 ensembl_id, 1 ensembl_strand, 2 ensembl_bp_start, 3 ensembl_bp_end, 4 transcript_biotype, 5 HGNC, 6 ensembl_chromosome` (chr coded 1-22, 23 [751 genes], 24 [31 genes]). hg19 / NCBI37 Ensembl (PPA:142 comment). Sorted chr1..Y by position (Java relies on it).
- Uses:
  - Python: start/end for gene-extended locus bounds/merging (lib:100-113, 219). Missing gene -> exit.
  - Java (PPA:153-208): gene universe = in matrix AND chr<=22 AND not MHC; row order = gene index used for null-locus ranges (PPA:664-692, 743-756) and permutation without background dir (PPA:877-905); start/end for locus description `chrN:min-max` (PPA:945-994), "distance to nearest locus" incl. **500,000 bp** threshold for outside-loci gene prioritization (PPA:1322); outputs gene coords with header literally "Transcript start (hg19)" (PPA:1559). Gene length computed but unused (correctForGeneSize=false, PPA:65,185-188).
  - snpsnap_to_depict_collection.py: TSS (start if strand==1 else end) for nearest gene (:29-45), gene list filtering (:89-90).
  - Arrays sized 70,000 genes (PPA:146-149); `short[] randomGene` (PPA:456) caps gene index at 32,767 (only used when no background dir).
- Accept X/Y codes "X"/"Y" or 23/24 (PPA:167-173). **Must be rebuilt in hg38 coordinates (same Ensembl IDs; the gene-set matrices are keyed by Ensembl ID).**

### 2.7 eQTL files (annotation only)
- `2012-08-08-IlluminaAll96PercentIdentity-...-EnsemblAnnotation.txt`: cols Probe, Seq, Chr, Pos, EnsemblGene, ...; Java uses col0 probe, col4 Ensembl (PPA:377-392).
- `eQTLProbesFDR0.05.txt` (Westra et al.): cols PValue, SNPName, SNPChr, SNPChrPos, ProbeName, ...; Java uses col1 SNP rsID and col4 probe (PPA:393-412). Positions (older build) are NOT used. Output-only column "Top cis eQTL SNP". Build-independent; can be copied as-is.

### 2.8 Other mapping files (build-independent): GO, MGI, InWeb (tab), tissue mapping (split on ';', PPA:820-826), reconstituted gene sets, tissue expression matrices — all keyed by Ensembl ID or gene-set ID.

### 2.9 Hardcoded chromosome lists / naming
- lib:85 `x.chr == 6` (int). lib:93 `[str(y) for y in range(1,23)]` (buggy). lib:347,351 'X'->23. PPA:167-177 X=23, Y=24, `chr <= 22` (includeSexChromosomesWhenPermuting=false, PPA:63). snpsnap script :36 trees only for '1'..'22' but inserts for chr 1..23 -> KeyError for '23' in current version (:44). PPA:994 descriptions prefixed "chr".
- No "chr" prefix support anywhere in Python.

### 2.10 Distance windows
- PLINK clump-kb 500, r2 0.1 (cfg; hardcoded in rel194 drv:46-50).
- Locus = r2>0.5 LD extent from collection (SNPsnap ld0.5).
- Python merging: overlap of gene-extended bounds +-1 bp (lib:57).
- Java: 500,000 bp for outside-loci genes (PPA:1322); null-locus size window 0.93-1.1 x nGenes, >=10 candidates (PPA:719-733).
- snpsnap script: nearest-gene max distance = 248,956,422/10 (`chr_1_bps`, :95-96) — note 248,956,422 is the **GRCh38** chr1 length (hg19 is 249,250,621); cosmetic.

---------------------------------------------------------------------------------------------------

## 3. How the collection and null backgrounds were generated (reconstruction)

### 3.1 Collection (evidence: src/python/snpsnap_to_depict_collection.py, bundle rel194 version, file header)
- Source: SNPsnap collection table (Pers et al. 2015 Bioinformatics). Script comments (:10-15) list `ld0.5_collection.tab` and `kb500_collection.tab` for "Pilot" (1KG_snpsnap_production_v1) and "Phase 3" (production_v2, EUR). The shipped file name `ld0.5_collection_1000genomespilot_depict_150429` = `{collection_id}_{geno_flag}_depict_{yymmdd}` (:107) -> ld0.5, "1000genomespilot", built 2015-04-29. (rel194 script had `geno_flag="1000genomespilot"`, `collection_id="kb500_collection"` active; current has phase3 + chrX — i.e. the shipped file was produced by an intermediate version.)
- Steps: read SNPsnap table indexed by `chr:pos` (:75); add chr,pos (:79-80); nearest gene = nearest TSS among DEPICT annotation genes (:29-62, :97); genes_in_locus = SNPsnap `ID_genes_in_matched_locus` filtered to DEPICT genes (:66-71, :101); rename `rsID->snp_id, loci_upstream->locus_start, loci_downstream->locus_end` (:105); write 7 columns (:107).
- SNPsnap ld0.5 locus = span of SNPs with r2>0.5 to the SNP in 1KG EUR; matches paper ("boundaries defined by the most distal SNPs in either direction with LD r2>0.5"). The "if no genes, nearest gene" rule is implemented downstream (Java uses nearest_gene when genes_in_locus empty).
- Panel for SNPsnap LD: the collection SNP IDs (esv*, rs) and positions match the 1KG phase1 v3 20101123 CEU+GBR+TSI bim (the "pilot" label notwithstanding). Unknown: exact SNPsnap LD sample set (EUR all vs CEU/GBR/TSI), MAF filters, max locus extension (observed max span ~2 Mb suggests +-1 Mb cap), how genes "in matched locus" were defined (overlap of gene body vs TSS) and which Ensembl release SNPsnap used.

### 3.2 Null GWAS (evidence: drv:58; bundle background `*.log`; paper)
- Files `null_gwas/dgi_1kg_hg19_null_{1..500}.tab.gz`; PLINK reads `--clump-snp-field SNP --clump-field P` => at least columns `SNP` and `P`, gzipped, whitespace/tab.
- Paper (Methods, "Null GWAS construction"): GWAS of simulated Gaussian phenotypes N(0,1) with no genetic basis on Diabetes Genetics Initiative (DGI) CEU genotypes; paper says 200 null GWAS (and that 200/500/900 gave similar results); this code/bundle uses 500 (`nperm500`). "dgi_1kg_hg19" => DGI genotypes imputed to 1000 Genomes, hg19.
- Background logs: null GWAS IDs include DGI-imputation-style IDs like `chr15:79653322:D` / `chr2:194914543:I` that are absent from the 1KG phase1 bim (PLINK "missing from the main dataset" warnings, e.g. 365 in nloci4/1.log) — i.e. null GWAS SNP IDs were matched to the panel **by ID**, so indels with non-rs IDs were silently lost.
- Unknown: DGI sample size and QC used, imputation reference/version, association model/covariates (likely PLINK/linear, no covariates), random seeds, MAF/INFO filters, whether X was included.

### 3.3 Background loci (evidence: lib:236-307; bundle `nloci*/` logs)
- PLINK v1.90b3w (3 Sep 2015) and v1.90b3m (3 May 2015); options exactly: `--bfile .../CEU_GBR_TSI_unrelated...genotypes_noduplicates --clump null_gwas/dgi_1kg_hg19_null_{i}.tab.gz --clump-field P --clump-kb 500 --clump-p1 0.0005 --clump-r2 0.1 --clump-snp-field SNP --out .../nloci{N}_.../{i}`. 428 of 4169 logs used `--clump-p1 0.0025` (=5e-4 x 5, relaxation step), concentrated in large N (nloci714: 130, nloci774: 477).
- Typical null clump: ~1057 clumps from 3686 variants at p<5e-4 (nloci4/1.log).
- Per run: DEPICT loci built with the same collection + MHC rule, merged, sorted by p, top N written.
- Dirs are effectively top-N truncations of the same per-run null loci (nloci4/101/714 permutation7 have identical first rows), but not byte-identical: merged loci differ when the p-cutoff was relaxed (nloci49 vs nloci714 permutation7 differ in merged snp lists/bounds; gene content of compared rows identical).
- Parameters (with evidence): nperm=500 (dir name, drv:55), kb=500, rsq=0.1, clump-p1=5e-4 (x5 relaxation), MHC 25-35 Mb chr6, collection ld0.5 1KG "pilot" 150429, panel 1KG phase1 v3 CEU+GBR+TSI 268 unrelated, hg19. Generated Oct–Nov 2015 on Broad UGER (`/cvar/jhlab/tp/DEPICT`).

### 3.4 Implication for an hg38 port
Options: (a) regenerate null GWAS on an hg38 panel (simulate N(0,1) phenotypes, run GWAS on the same panel used for LD — e.g. PLINK `--linear` on panel samples or larger imputed cohort), clump at 5e-4 per above, build loci with the hg38 collection; (b) reuse the hg19 null loci as a gene-level pool (build-independent gene IDs) with an hg38-sorted annotation — cheap, but N must exist in the bundle (or take top-N of a larger N), and gene-order index ranges change slightly. Option (b) also covers Ns not shipped if a large-N dir (e.g. 774) is truncated per run.

---------------------------------------------------------------------------------------------------

## 4. Python 2 -> 3 porting issues

### depict.py
| line | issue |
|---|---|
| 1 | shebang python2.7 |
| 5 | `import ConfigParser` -> `configparser`; Py3 parser is strict (duplicate keys raise) and does `%` interpolation (use `RawConfigParser`/`interpolation=None`) |
| 16-17 | `realpath(__file__).split('/')` -> use `pathlib.Path(__file__).resolve().parents[2]` |
| 19-20 | sys.path hack import; fine but path built with '/' |
| 46,53,57,72-80 | `startswith("data/")` relative-path rule; Windows users may write `data\...` |
| 58 | hardcoded null GWAS prefix `null_gwas/dgi_1kg_hg19_null` |
| 90, 93 | `print "..."` statements |
| 103-109 | `collection_file.split("/")[-1]` (use os.path.basename); `rsq` formatting str(float) must stay "0.1" to match existing dir names |
| 126 | `pd.read_csv(locus_file)` without sep (works only by accident) |
| 131 | logs a tuple of bytes in Py3 |

### depict_library.py
| line | issue |
|---|---|
| 1 | shebang malformed (`#/usr/bin/env`) |
| 5 | unused `pdb`, `math`, `re` used only in dead `get_plink_index_snps` |
| 9 | `intervaltree` slicing API `tree[a:b]` / `tree[a:b]=v` works in 3.x but deprecated style; iteration order of a set |
| 57, 65-73 | `.ix` removed in pandas 1.0 -> `.loc`/`.iloc` (65-73 index by label for df_addon, by position `overlapping_loci` for df: mixed!) |
| 64 | `df.index[overlapping_loci]` with list of ints OK |
| 78-79, 194 | `DataFrame.append` removed in pandas 2.0 -> `pd.concat` |
| 80 | **TabError** (`'    \treturn df'`); semantics in Py2 = function level (outside the `if`) |
| 85 | `x.chr == 6` assumes int dtype |
| 93 | inverted/str-vs-int bug (§0.8) |
| 107-108 | `.ix[gene,...]` -> `.loc`; per-row lookups slow (vectorise) |
| 131-134 | `communicate()[0]` is bytes; `.replace(")","")` on bytes with str args -> TypeError; month compare vs str list; PLINK 2 / newer version strings may not parse |
| 148, 429-436 | subprocess output bytes; `log_a_out + log_b_out` OK on bytes but `log_a_out + "\n".join(...)` at 313 bytes+str -> TypeError; use `text=True` |
| 160 | `delimiter=r"\s+"` fine; `sep=r"\s+"` preferred |
| 162, 171 | print with parentheses (ok) but `sys.exit()` with no code |
| 199-201 | `convert` uses `x.astype(int)` on scalars (numpy scalars only); fragile |
| 212, 223, 233, 319, 438 | print statements |
| 216 | full collection in memory (fine), `compression='gzip'` OK |
| 219 | `usecols=[0,2,3]` + `index_col=0` OK |
| 264, 282 | `DataFrame.sort` (removed pandas 0.20; **already fails on Dockerfile's pandas 0.24.2**) -> `sort_values` |
| 267-269 | wrong format arg order in message |
| 291 | `os.system("gzip ...")` -> `gzip`/`shutil` in Python |
| 294-298 | mixed tabs/spaces (TabError risk; normalise) |
| 303 | glob counts any `*.gz` |
| 313 | bytes + str concat |
| 322-329 | `readlines()` on 1.2 GB bim -> stream; memory |
| 332 | `gzip.open(filename,'r')` returns bytes in Py3 -> `'rt'`; `'.gz' in filename` test is loose |
| 337 | `readlines()` on whole GWAS -> iterate |
| 347, 351-354 | `int(chr)` fails on 'chr1','Y','MT','XY' |
| 366 | `float(words[p_col])` fails on 'NA' |
| 373-388 | `get_plink_index_snps` dead code |
| 391-440 | returns `(out, err)` bytes; no returncode check |

### Other scripts (not on the main path)
- `snpsnap_to_depict_collection.py`: Py3-compilable; uses `bx-python` (`bx.intervals`), hardcoded macOS paths (:17-19), KeyError for chr '23' (:36 vs :44), `readlines` on big files; `/` paths.
- `network_plot.py`: print statements (85 ...), `ConfigParser` (19, 624), `.ix` (139-183, 306), `Series.append` (788), interactive `raw_input` prompt (757), launches Cytoscape via subprocess (~601-608).
- `seed_genes_ranksum.py`: print statements (38), hardcoded `/cvar/...` paths (15-16), gzip text mode.
- `example_*.py`, `example_geno_data.sh`, `broad_run.sh`, `rm.py` (os.system rm): one-off dev scripts with absolute Linux paths; not needed.
- `tissue_plot.R`: R script, not affected by Py3.

---------------------------------------------------------------------------------------------------

## 5. Windows issues

### PLINK
- `plink` name collision: on this machine `which plink` -> `C:\Program Files\PuTTY\plink.exe` (SSH client). Config must give an absolute path to PLINK 1.9 `plink.exe`; the version check (lib:131-135) would mis-parse PuTTY output.
- Args passed as list (lib:138-148) -> no shell quoting issues; paths with spaces OK. `--out` prefix with backslashes is fine for PLINK on Windows.
- `--clump` of a `.tab.gz` works in PLINK 1.9 Windows builds; `gzip` CLI is not available (lib:291).
- PLINK 1.9 memory: default reserves half of RAM; with a WGS hg38 panel consider `--memory`, `--threads`; clumping 500 null GWAS on a WGS bfile is slow — consider pre-filtering the panel (MAF) and/or `--clump` with `--extract`.
- Newer PLINK 1.9 (2023+) still supports `--clump`; PLINK 2 `--clump` has different output (`.clumps`, columns `#CHROM POS ID P ...`) — the parser (lib:160-164 expects `CHR`,`BP`,`P`) would break.
- `.clumped` is whitespace-aligned; read with `sep=r"\s+"` (OK on Windows; CRLF not produced).

### Java
- `java` must be on PATH (drv:63) — not installed on this machine. Need a 64-bit JRE (heap 16000 MB; `-Xms512M -Xmx{heap}M`). `-XX:+UseParallelGC -XX:ParallelGCThreads=3` still valid on JDK 8-21.
- Invocation is `-jar` + manifest `Class-Path` (relative space-separated URLs `lib/...`) -> no `:`/`;` classpath separator issue as long as `dist/lib/*.jar` sit next to the jar. If the port builds its own classpath with `-cp`, use `os.pathsep` (`;` on Windows). Note `dist/lib/jscicore.jar` vs `src/java/lib/JSciCore.jar` case difference (irrelevant on NTFS, relevant if moved to Linux).
- Java path handling: `resultsDirectory + "/" + label` (PPA:85-88) works with Windows paths; `File.listFiles` on the background dir is fine. Paths with spaces fine (list args). Avoid trailing `/` + `\` mixing in the background dir (drv suffix ends in "/"; harmless).
- Java `FileReader/FileWriter` use the platform default charset (windows-1252 before JDK 18, UTF-8 from JDK 18): non-ASCII in GO/MGI/tissue mapping names may differ in outputs. Gzip background files are decoded as US-ASCII (PPA:69, 649).
- `.Coexpression.dat` cache is written next to the matrix file (PPA:239-305): if the data directory is read-only (e.g. `original/`), the first run fails unless the cache already exists (example: `reconstituted_genesets_example.txt.Coexpression.dat` and tissue `.Coexpression.dat` exist in the bundle; `reconstituted_genesets_150901.binary.Coexpression.dat` exists).
- Exit codes and stderr are not checked (lib:429-436); Java often prints exceptions and continues.

---------------------------------------------------------------------------------------------------

## 6. Hardcoded constants

| constant | value | where |
|---|---|---|
| MHC window | 25,000,000-35,000,000 on chr 6 (cfg); Java comment says 20-40 Mb | cfg; lib:85; PPA:46-47, 64, 178; drv:107-108 |
| MHC chromosome | 6 (int) | lib:85; PPA:178 |
| Autosomes | 1-22 (`range(1,23)`), X=23, Y=24 | lib:93, 347, 351; PPA:167-177; snpsnap :36,:44 |
| include sex chr / HLA | false / false | PPA:63-64 |
| correctForGeneSize | false | PPA:65 |
| PLINK clump | kb 500, r2 0.1, p1 = association cutoff (5e-8), fields SNP/P | cfg; lib:138-147 (hardcoded in rel194 drv:47-50) |
| null clump p1 | 5e-4, relax x5 until N loci | cfg; lib:265-270 |
| number_random_runs | 500 | cfg; drv:55 |
| req_fraction_of_background_files | 0.9 (hardcoded in rel194) | cfg; lib:304 |
| nr_repititions / nr_permutations | 50 / 500 | cfg; PPA:44-45 |
| min loci | 10 | PPA:619 |
| null-locus gene window | x0.93 .. x1.1, >=10 candidates | PPA:719-733 |
| outside-loci distance | 500,000 bp | PPA:1322 |
| max genes arrays | 70,000 (annotation), short index 32,767 | PPA:146-149, 456 |
| FDR buffers | 5,000 genes in loci, 20,000 outside | PPA:774, 783 |
| max top genes per set | 101 | PPA:76 |
| p-value floors | 2.0E-323; 1E-16 in gene prio | PPA:263-270, 1136, 1268 |
| min PLINK version | Aug 2015 | lib:134 |
| JVM flags | -Xms512M, ParallelGCThreads=3 | lib:394 |
| GTEx detection | matrix filename contains "gtex" | PPA:68, 1375 |
| output header text | "Transcript start (hg19)" / "Transcript end (hg19)" | PPA:1559 |
| null GWAS prefix | `null_gwas/dgi_1kg_hg19_null` | drv:58 |
| contact e-mail | tunepers@broadinstitute.org | drv:99; PPA:631 |
| locus file cols | chr=1, gwasP=4, nearest=5, genes=6 | PPA:79-82 |
| nearest-gene max dist | 248,956,422/10 (GRCh38 chr1 length) | snpsnap :95-96 |

---------------------------------------------------------------------------------------------------

## 7. rel194 (bundle/DEPICT/src) vs 0133ea9 (diff --strip-trailing-cr)

- depict.py: rel194 hardcodes `plink_clumping_snp_column_header="SNP"`, `..._pvalue...="P"`, `distance=500`, `r2=0.1`, `req_fraction_of_background_files=0.9` (rel194 drv:46-59); always prefixes collection/background/annotation/etc. paths with depict_path (no `startswith("data/")` test); genotype prefix test was `startswith("data/genotype_data_plink")`; no export_cofunc params.
- depict_library.py: only two diffs — rel194 lib:347 lacks marker-column X->23 mapping; run_depict lacks args 24-26.
- PPA.java: rel194 allocated `nrGenesPerUniqueLociEmpiricPerms/geneStartIndex... = new int[nrPerms+nrReps][1000]` (hard cap 1000 loci) vs `[nrUniqueLoci]` now (PPA:707-708); removed commented-out QQ-plot block; comments; FDR string `">=0.20"` -> `"\t>=0.20"` (output format change, PPA:1586). Algorithm otherwise identical.
- Jars differ (rel194 class 2015-09-01; current 2017-04-24 with exportCofunc). template.cfg: current adds PLINK option block, export_cofunc block, req_fraction. snpsnap_to_depict_collection.py: rel194 = pilot/kb500 settings, autosomes only; current = phase3 ld0.5 with chrX (buggy). Other diffs: network_plot*, tissue_plot.R (not audited in depth).

---------------------------------------------------------------------------------------------------

## 8. Port checklist derived from this audit
1. Choose hg38 panel; make bim chr codes `1..22` (+X as 23 if X wanted, but Java drops chr>22 genes anyway), unique IDs.
2. Rebuild collection for hg38: per-SNP r2>0.5 LD extent on the panel, genes overlapping (Ensembl IDs restricted to the 19,987 DEPICT genes), nearest TSS gene; index `chr:pos`.
3. Rebuild gene annotation in hg38 coordinates, same 7 columns, same IDs, sorted by chr/pos.
4. Backgrounds: regenerate null GWAS on hg38 (500 x N(0,1)) or reuse hg19 null-loci gene pool; keep dir-name contract or replace it.
5. Python 3 rewrite of drv/lib with pathlib, gzip text mode, pandas 2 API, fixed sex-chr filter, explicit PLINK path, return-code checks, no os.system.
6. Rebuild or reuse Depict.jar (decide: jar has cofunc export not in source); install 64-bit JDK; keep `.Coexpression.dat` caches in a writable copy of the data.
7. Validate on the LDL example (expected 49 loci, `snps_mhc: 6:26093141`, example outputs in `example/`) under hg19 first, then hg38.

---------------------------------------------------------------------------------------------------

## ERRATUM (added 2026-11-13, Phase 2)
§0.4, §1.6 and §3.2 state that the null GWAS are not in the repo or bundle. That is wrong: the bundle contains all 500
files at `data/backgrounds/null_gwas/dgi_1kg_hg19_null_{1..500}.tab.gz` (1.7 GB). Each holds the top 500,000 variants
(columns SNP, P; P <= ~0.056). See logs/p1_checkpoint.md (correction box).
