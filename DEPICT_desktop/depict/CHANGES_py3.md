# DEPICT driver: Python 3 port (native Windows)

Files: `src/python/depict.py` (driver, "drv") and `src/python/depict_library.py` ("lib"), ported from
perslab/depict@0133ea9 (Python 2.7, pandas 0.24). The Python 2 versions are in git history (commit `cca32c7`, pristine,
plus the two `[win-fix]` edits in `0835f25`) and under `original/depict/`. The Java jar (`src/java/dist/Depict.jar`) is
unchanged.

Requirements: Python >= 3.8 (tested 3.11.9), pandas 2.x (tested 2.2.3), numpy (2.1.3), `intervaltree==3.1.0`,
PLINK 1.9 (Aug 2015 or later; tested v1.90b7.2), Java 8+ (tested Temurin 1.8.0_512).

Run: `python -P -E scripts/run_depict.py <config.cfg>` (puts Java on PATH and runs `depict.py <config.cfg>`), or
`python depict/src/python/depict.py <config.cfg>` directly.

Tags in the code: `[py3]` mechanical Python 3 / pandas 2 port (same results), `[fix]` deliberate behaviour change,
`[win]` native Windows support. "orig" line numbers refer to the 0133ea9 files (same as `logs/p1_source_audit.md`);
"new" line numbers refer to the ported files.

## New / changed configuration keys

| key | section | default | meaning |
|---|---|---|---|
| `java_executable` | MISC SETTINGS | `java` (from PATH) | Java binary used to run Depict.jar. New, optional. |
| `null_gwas_prefix` | MISC SETTINGS | `{background_data_path}/null_gwas/dgi_1kg_hg19_null` (the original hardcoded value) | null GWAS files are `{prefix}_{i}.tab.gz`, i = 1..number_random_runs. New, optional. `data/...` resolved against the install root. |

All existing keys keep their meaning. Config files are parsed without `%` interpolation; duplicate keys are allowed
(last wins, as in Python 2).

## depict.py

| new line | orig line | change | why | tag |
|---|---|---|---|---|
| 1-4 | 1 | shebang `python3`, header | Python 3 | py3 |
| 8 | 5 | `ConfigParser` -> `configparser`; unused `pdb`, `subprocess` imports dropped | Python 3 module name | py3 |
| 19-20 | 16-17 | install root = `Path(__file__).resolve().parents[2]` | original split `__file__` on `/` (Windows) | win |
| 21-23 | 19-20 | `sys.path.insert(0, <script dir>)`; also imports `DepictError`, `py2_float_str`, `background_loci_dir_path`, `check_background_loci`, `check_plink_version` | works under `python -P`; new helpers | py3 |
| 26-30 | 46,53,57,72-80 | `resolve_path()`: values starting with `data/` **or `data\`** are joined to the install root; all paths `os.path.normpath`-ed | one rule instead of 14 copies; Windows separators | win |
| 36 | 25 | `ConfigParser(interpolation=None, strict=False)` | `%` interpolation breaks values with `%`; Py2 tolerated duplicate keys | py3 |
| 38-39 | 26 | exit with a clear message if the config file is not found | original continued and failed with NoSectionError | fix |
| 43-45 | - | `cfg_get_optional()` for optional keys | new keys below | fix |
| 48 | 25 | `analysis_path` normalised | consistent separators | win |
| 76 | 54 | `locus_file` via `os.path.join` | paths | py3 |
| 80-82 | 58 | `null_gwas_prefix` from new optional key, default = original prefix | was hardcoded (hg19 name) | fix |
| 87-88 | 63 | `java_executable` from new optional key, default `java` | Java not on PATH on this machine | fix |
| 89 | 64 | jar path via pathlib | paths | py3 |
| 115, 118 | 90,93 | `print` statements -> `print()` | Python 3 | py3 |
| 122 | 97 | log file path via `os.path.join` | paths | py3 |
| 128-135 | 103-109 | background dir suffix: no trailing `/`; `rsq` formatted with `py2_float_str` (`%.12g`, = Python 2 `str(float)`), basename via `os.path.basename` | dir names stay byte-identical to the shipped ones (`rsq0.1`); Windows | py3/win |
| 138-174 | 112-131 | body wrapped in `main()`; `DepictError` caught -> logged, `ERROR: ...` on stderr, exit status 1 | clear errors instead of tracebacks / exit 0 | fix |
| 141 | - | PLINK version check before reading the GWAS | fail fast on PuTTY plink | fix |
| 153 | 126 | `pd.read_csv(locus_file, sep='\t')` for N | original read the TSV as CSV (worked by accident) | fix |
| 154 | 126 | background dir via `background_loci_dir_path()` (`os.path.join`) | paths | py3 |
| 156 | 128 | `sys.exit` -> `DepictError` for missing locus file | uniform errors | fix |
| 158-159 | - | `check_background_loci()` before Java: dir must exist and hold >= `number_random_runs * req_fraction` `permutation*.txt.gz` | Java loops forever on an empty pool (PPA:722-733); also covers `step_construct_depict_loci: no` | fix |
| 162-165 | 131 | Java stdout / stderr logged as text | original logged a tuple of byte strings | py3 |

## depict_library.py

| new line | orig line | change | why | tag |
|---|---|---|---|---|
| 1-6 | 1 | shebang (was malformed `#/usr/bin/env`), header | | py3 |
| 11 | 5 | unused `pdb`, `math` imports dropped | | py3 |
| 18-21 | - | `class DepictError` raised for all fatal problems instead of `sys.exit()` (some exited with status 0) | clear errors, non-zero exit | fix |
| 24-28 | - | `py2_float_str(x)` = `"%.12g"` for floats | Python 3 `str(float)` differs from Python 2 for computed values; PLINK command lines and dir names stay identical | py3 |
| 31-48 | 148, 429-436 | `run_checked()`: `subprocess.run(..., text=True, stdin=DEVNULL)`, return-code check, `DepictError` with command + stderr/stdout tail; clear message if the executable is missing | bytes in Py3; exit codes were never checked | fix |
| 52-54 | 12-14 | `read_single_column_file` iterates the file | | py3 |
| 58-70 | 17-29 | `get_separator` raises `DepictError` | uniform errors | fix |
| 74-85 | 33-44 | `insert_interval` unchanged (intervaltree 3.1.0 slice API) | | - |
| 88-93 | 69-71 | genes of merged loci de-duplicated in first-appearance order (`dict.fromkeys`) instead of `set()` | Py3 str hashing is randomised per process; Py2 order was fixed. Gene *content* identical; Java uses the genes as a set (index range) | py3 |
| 96-138 | 48-80 | `merge_loci`: `.ix` -> `.iloc`/list access; merged rows built as records + `pd.concat` (was `.ix` enlargement + `DataFrame.append`); positional row drop; tree iterated with `sorted(tree)` and member positions sorted; **TabError fixed** (`return df` at function level, as Python 2 interpreted it) | `.ix` removed in pandas 1.0, `append` in 2.0; deterministic output | py3 |
| 142-147 | 84-88 | `record_mhc_snps` vectorised; chr compared as int | same rule (chr 6, start or end strictly inside window) | py3 |
| 152-158 | 92-96 | **sex-chromosome filter fixed**: flags loci whose chr (as int) is NOT in 1..22 | original flagged chr IN '1'..'22' (string), harmless only because chr was int; a str-typed port would drop every locus | fix |
| 163-176 | 100-113 | `get_locus_gene_boundaries` uses a `{gene: (start, end)}` dict instead of per-gene `.ix`; missing gene -> `DepictError` | `.ix` removed; speed | py3 |
| 180-212 | 131-135 | `check_plink_version()`: runs `--version` (timeout 60 s, stdin closed), output must start with `PLINK v1.9`, release date parsed with a regex from `(11 Dec 2023)`, must be >= Aug 2015; result cached per executable | original split the output on whitespace (bytes in Py3, mis-parses PuTTY plink and PLINK 2) and ran it before every clump | fix |
| 214-233 | 125-148 | `run_plink_clumping`: floats via `py2_float_str`, run through `run_checked` (text, exit code) | bytes; unchecked exit | fix |
| 237-279 | 152-206 | `write_depict_loci_helper`: missing `.clumped` -> `DepictError` naming the PLINK log (was print + `sys.exit()` = status 0); `sep=r"\s+"`; boolean-mask drop; gene bounds via list comprehension (pandas 2 `apply` returning tuples); per-chromosome merge in `sorted()` order + `pd.concat`; `convert()` helper removed | pandas 2; same order as Py2 (set of small ints iterates sorted) | py3 |
| 272-276 | 199-201 | **chr / locus_start / locus_end cast to int64** before writing | under pandas 0.24 these became floats and were written as `%10.2e` (`  1.00e+00`, `  2.56e+07`): precision loss, and `leave_out_chr` could never match. The shipped example has integers | fix |
| 281-287 | 231, 284-290 | `write_loci_table()`: one writer for loci and background files, same columns, tab separated, `float_format="%10.2e"` (applies only to gwas_pvalue now) | identical p formatting to the original | py3 |
| 290-293 | 303 | `count_background_files()`: counts only `permutation*.txt.gz` | original counted any `*.gz`; Java reads only `*permutation*` files | fix |
| 300-361 | 236-300 | background generation moved out of `write_depict_loci` into top-level `generate_background_loci()` (replaceable later by a cached implementation). Algorithm unchanged: per null GWAS i clump at `background_plink_clumping_pvalue`, build loci, sort by p, relax x5 until >= N loci, keep top N, gzip | structure | py3 |
| 308 | - | PLINK checked before the directory is created | no empty dir on a wrong PLINK | fix |
| 319-322 | 249-261 | missing null GWAS file i is skipped explicitly with a message | original let PLINK fail and skipped silently | fix |
| 331, 348 | 264, 282 | `DataFrame.sort` -> `sort_values` (default quicksort, as the original) | `sort` removed in pandas 0.20 (already broken under the Dockerfile's pandas 0.24) | py3 |
| 334-337 | 267-269 | relaxation message: iteration, N and found count in the right order (iteration 1-based) | arguments were swapped | fix |
| 338-343 | 270 | relaxation stops with `DepictError` once the cutoff reached 1; each step `min(p*5, 1)` | PLINK rejects `--clump-p1 > 1`; the original then re-read the previous `.clumped` forever | fix |
| 349-352 | 283-291 | permutation file written straight to `permutation{i}.txt.gz` with `gzip.open(..., 'wt', newline='')` | no `os.system("gzip ...")` on Windows | py3/win |
| 353-357 | 294-298 | progress bar: mixed tab/space indentation fixed | TabError risk | py3 |
| 364-388 | 237-241, 301-305 | `ensure_background_loci()`: if the `nloci{N}` dir does not exist and fewer than `number_random_runs * req_fraction` null GWAS files exist -> `DepictError`, **no directory created, Java never starts**; if generation fails midway, the error names the partial directory to remove | original created an empty dir, skipped every run and Java looped forever | fix |
| 394-406 | 301-305 | `check_background_loci()`: missing or incomplete dir (< req_fraction `permutation*.txt.gz`) -> `DepictError` (same message as the original, plus counts) | used before generation and before Java | fix |
| 410 | - | PLINK version checked before the 9.2M-row collection is read | fail fast | fix |
| 408-442 | 210-313 | `write_depict_loci`: `print()`; paths via `os.path.join`; returns text (PLINK stdout + log dict) | Py3 bytes + str concat failed (orig 313) | py3 |
| 443-458 | 347, 351-354 | `parse_chromosome()`: optional `chr` prefix (any case), `X`->23, `Y`->24, `XY`->25, `MT`/`M`->26, integers as is, anything else unparseable | GWAS files with `chr1`, `Y`, `MT` crashed `int()` | fix |
| 461-466 | 332 | gzip detected by magic bytes; text mode `'rt'` | `'.gz' in filename` test; bytes in Py3 | py3 |
| 469-568 | 317-369 | `write_plink_input`: bim and GWAS streamed (no `readlines()`); header column lookup errors -> `DepictError`; rows **skipped and counted** (logged with up to 5 examples each): non-autosomal chr (X/23, Y, XY, MT, >22), unparseable chr/pos, non-numeric P (`NA`, empty), too few columns; marker ID normalised to `{chr}:{pos}` (so `chr1:123` matches the bim key `1:123`); P written exactly as in the input text | original crashed on these rows; X rows were written as `23:pos` with SNP `NA` (never in the autosomal bim/collection, so nothing downstream changes) | fix |
| - | 373-388 | dead `get_plink_index_snps()` removed (with the `re`-only use) | unused | py3 |
| 571-637 | 391-440 | `run_depict`: same 27 positional Java arguments; each JVM run through `run_checked` (text, exit-code check, stderr tail); after each run the expected result files (`_geneprioritization`, `_genesetenrichment`, `_tissueenrichment` per flags, skipped for `export_cofunc_and_exit`) must exist and be newer than the start of the run | Java catches most exceptions and exits 0 with missing output | fix |

## Behaviour that intentionally did NOT change

- Algorithm: GWAS -> bim mapping by `chr:pos`, PLINK clumping command line (same options, same number formatting),
  collection lookup, MHC rule, gene-extended merging with +-1 bp, merged-locus fields, `%10.2e` p values, background
  algorithm (clump at 5e-4, x5 relaxation, top N), background dir naming, Java command line and arguments, two JVM
  runs when gene sets and tissues are both requested, log file name.
- Row order of unmerged loci (collection order per chromosome, chromosomes ascending), merged loci appended per
  chromosome. Only the order of merged loci within a chromosome, and of SNPs/genes inside a merged locus, may differ
  from a Python 2 run (Python 2 iterated sets in hash order). Java does not depend on row or gene order.
- Top-N ties in background generation: `.clumped` P has 2 significant digits, so tied loci at the cut are ordered
  by the sort implementation (implementation-defined in the original too).

## Validation (hg19 LDL example, `configs/baseline_hg19_example_py3.cfg`)

Run: `python -P -E scripts/run_depict.py configs/baseline_hg19_example_py3.cfg` -> exit 0, 47 s
(`logs/p2_py3_hg19_example.log`), outputs in `baseline/hg19_example_py3/`. Reference: Python 2.7 driver run
`baseline/hg19_example` (and replicate `baseline/hg19_example_rep2`).

| check | result | evidence |
|---|---|---|
| `_depict.tab` vs Python 2.7 | byte-identical | `cmp` |
| `.clumped` vs Python 2.7 | byte-identical | `cmp` |
| `_loci.txt` vs Python 2.7, field by field | 49/49 loci matched by SNP set, 343 fields, **0 differences** (chr/start/end equal to the Py2.7 `%10.2e` values when rounded to 3 significant digits; gwas_pvalue text identical; gene sets identical). Py3 writes chr/start/end as integers. Row order differs only among merged loci. | `logs/p2_py3_vs_py27_loci_check.md`, `scripts/p2_compare_loci.py` |
| `_loci.txt` vs shipped `depict/example/` (integers) | 49/49 loci, 343 fields, **0 differences** with exact integer chr/start/end | same |
| gene prioritization (142 genes) vs py27 | Spearman 0.996, top-10 10/10 (py27 rep1 vs rep2 noise floor 0.994) | `logs/p2_py3_vs_py27_hg19.md` |
| gene set enrichment (4 sets) | Spearman 1.000 | same |
| tissue enrichment (209) | Spearman 0.996, top-10 8/10 (noise floor 0.999; across 3 py3 runs x 2 py27 runs: 0.996-0.998) | `logs/p2_py3_replicate_matrix.md` |
| replicate matrix (py27, py27rep2, py3, py3rep2) | gene prio 0.992-0.999, gene sets 1.0, tissues 0.996-0.999; py3-vs-py27 pairs fall in the same range as py27-vs-py27 and py3-vs-py3 | `logs/p2_py3_replicate_matrix.md` |
| background generation vs shipped hg19 background files (null GWAS 1, N=4..774) | dirs generated with the published code (N=4, 714, 774; 714 and 774 use the x5 relaxation) reproduced **exactly**; older Jul-Aug 2015 dirs differ only by +-1 bp on merged-locus bounds (earlier code version) and by tie order at the top-N cut | `logs/p2_py3_background_regeneration.md` |
| error: N dir missing + null GWAS missing | `ERROR: No background loci for 49 loci: ... does not exist, and only 0 of the 500 null GWAS files ... are present`, exit 1, no directory created, Java not started | `logs/p2_py3_error_tests.log` (a) |
| error: PuTTY plink | `ERROR: C:/Program Files/PuTTY/plink.exe is not PLINK 1.9: '--version' printed 'plink: Release 0.83 ...'`, exit 1, before any data is read | (b) |
| error: incomplete background dir (3 permutation files + 500 other `.gz`) | `To few background files ... (3 permutation*.txt.gz, need >= 450)`, exit 1 | (c) |
| error: Java fails | `DEPICT Java failed with exit code 1` + JVM message, exit 1 | (d) |
| error: Java steps only, background dir missing | stops before Java, exit 1 | (e) |
| unit tests (parser with `chr`/`Chr` prefixes + 10 bad rows -> `_depict.tab` identical to Py2.7; marker column `chrN:pos`; skip counts; sex-chr filter int/str; PLINK version parse; background generation incl. x5 relaxation, integer coordinates, `%10.2e` p; counting only `permutation*.txt.gz`; no infinite loop for unreachable N; no dir when null GWAS missing) | 13/13 PASS | `logs/p2_py3_unit_tests.log`, `scripts/p2_py3_unit_tests.py` |

## Phase 3 additions: PLINK2 clumping engine and clump cache (tag `[plink2]`)

User decision 2026-11-14: PLINK2 clumping for the GRCh38 port, with phased and unphased r^2 both available
(phased is the template default). PLINK 1.9 remains the default engine, so existing configs behave as before.

| change | where | why |
|---|---|---|
| optional `[PLINK SETTINGS]` keys `clumping_engine` (plink1.9 / plink2), `plink2_executable`, `plink2_clump_r2` (unphased (default) / phased), `plink2_memory_mb` | `depict.py`, `set_clumping_engine()` | PLINK 1.9 needs ~55 min per null GWAS at p1 = 0.0625 (weeks for the 0.05 use case); PLINK2 takes seconds |
| PLINK2 clumping: `--pfile` when a `.pgen` exists (required for phased r^2; a `.bed` holds no phase), `--clump cols=chrom,pos`, `--clump-unphased` for unphased; `.clumps` rewritten as `.clumped` (CHR SNP BP P) | `_run_plink2_clumping()` | rest of DEPICT unchanged |
| background directory name gets `_clump-plink2-<phased/unphased>` appended (nothing for PLINK 1.9) | `clumping_tag()`, `depict.py` | engines and r^2 modes never share backgrounds |
| clump cache: each null GWAS is clumped once (p1 = max(level, 0.0625)) and every x5 relaxation level is the subset with P <= level; cache in `<null dir>/clump_cache/<geno>_kb<kb>_r2<r2>_<mode>/`; per-N background loci built from the cache with the original algorithm (top N after relaxing x5 until >= N loci); `clump_levels.txt` records the level used per null GWAS | `get_null_clumps()`, `_generate_background_loci_cached()` | prefix property verified: cached index sets equal direct PLINK2 runs at 5e-4, 2.5e-3, 1.25e-2, 6.25e-2 for both r^2 modes (0 differences; `scripts/p3_test_clump_cache.py`) |
| `_generate_background_loci_cached`: a null GWAS whose clumping fails is skipped with the original message ("PLINK problems with null GWAS ... ignoring") instead of stopping the run | `depict_library.py` | as the original file-based loop; needed for DGI nulls 57/69/71/171/182 (negative P values in the original files); the 90% minimum of background files is still checked |
| `write_depict_loci_helper` body moved to `loci_from_clumps_df()` (file version calls it) | `depict_library.py` | cached clumps need no temporary file; hg19 regression: `.clumped` and `_loci.txt` byte-identical to the Py3 baseline |

PLINK2 vs PLINK 1.9 index variants (null GWAS 1, MAF 0.01): unphased differs by 6 of ~1,085 at 5e-4, 60 of ~5,000
at 2.5e-3, ~5,400 of ~83,500 at 6.25e-2; phased differs a little more (8 / 103 / 6,190). Not caused by p-value ties
(unchanged with 9-digit p-values).

## Phase 4 fixes found during validation (2026-11-18/19)

| change | where | why |
|---|---|---|
| `Depict.jar`: gene-prioritization array size 5,000 -> 20,000 genes (`int nrRepsYDim = 5000` in `PerformPathwayAnalysisSusceptibilityLoci`; the single `sipush 5000` patched to `sipush 20000`, javap shows no other difference). original/ untouched (MD5 8cdd9509...), working jar MD5 3889e036... | `depict/src/java/dist/Depict.jar`, `scripts/p4_patch_jar.py`, `logs/p4_patch_jar.md` | with > 5,000 genes in loci (association_pvalue_cutoff 0.05: ~3,700 loci) Java throws ArrayIndexOutOfBoundsException: 5000. Results below 5,000 genes are unchanged (unused slots hold 1.01, never <= a P value); Teslovich replicate after the patch vs before: gene rho 0.997, tissue rho 0.998, same top 10 (`logs/p4/tes_dgi_r1_vs_r4_patched.md`) |
| `run_java_checked()`: the DEPICT Java step runs with stdout/stderr to `depict_java_std{out,err}.tmp` in the analysis folder; if stderr shows `Exception in thread "main"` and Java is still alive 60 s later, Java is killed and the run stops with the stderr tail | `depict_library.py`, `run()` in `run_depict` | after an uncaught exception the original JVM never exits (its thread pool is not shut down): the 0.05 known-answer run hung 23 h after the crash above |
| PLINK 1.9 (file-based) background loop: a null GWAS whose clumping fails is skipped with the original message ("PLINK problems with null GWAS N ignoring") | `depict_library.py` | the original Py2.7 code ignored PLINK's exit status, so these nulls were skipped silently; the port's exit-status check had made the skip fatal (hg19 DGI nulls 57/69/71/171/182). The >= 90% background minimum is still checked |

## Optional fixed random seed (tag `[seed]`, 2026-11-24)

DEPICT's Java step draws null loci at random: 500 permutation sets give the mean and SD that turn each gene set,
tissue and gene score into a nominal P value, and 50 repetitions (null-locus pseudo-GWAS) give the FDR. The original
used unseeded `Math.random()`, so identical runs differ slightly in P values and FDR bins.

| change | where | why |
|---|---|---|
| new optional config key `random_seed` in `[MISC SETTINGS]` (integer; empty or absent = unseeded, as the original), passed to Java as `-Ddepict.seed=<seed>` and logged in `<label>_log.txt` | `depict.py`, `run_depict(..., random_seed=None)` in `depict_library.py`, `config_hg38_template.cfg` | exactly reproducible runs |
| `Depict.jar`: new class `depict/DepictRandom` (`depict/src/java/src/depict/DepictRandom.java`); in `PerformPathwayAnalysisSusceptibilityLoci` the constant-pool Methodref `java/lang/Math.random()D` now points to `depict/DepictRandom.random()D` (same signature; both call sites, main thread only; javap shows no other difference). That class is patched, not rebuilt, because neither the repo source nor the rel194 bundle source compiles to the shipped class | `scripts/p5_seed_jar.py`, `logs/p5_seed_jar.md` | null-locus draws (permutations and repetitions) from one seeded stream |
| `PerformNetworkAnalysisSusceptibilityLociPermutationTask`: its `Math.random()` (replacement gene when a permuted locus contains the gene being prioritized) uses a per-task `java.util.Random` from `DepictRandom.forTask(perm, locus, gene position, gene)`. Recompiled from the repo source, which compiles to exactly the shipped class before the edit (checked by the script) | same | these tasks run on several threads in a run-dependent order, so one shared stream would not be reproducible |

Without a seed the draws come from `java.util.Random` instead of `Math.random()` (which itself wraps a
`java.util.Random`), so unseeded runs behave as before. Built on the Phase 4 jar (5,000 -> 20,000 patch kept).

## Running from the clump caches alone (tag `[package]`, 2026-12-04)

The Zenodo package ships the PLINK2 clump caches of the null GWAS, not the null GWAS files (53, 90 and 121 GB for the MAF 0.01, 0.001 and 0.0001 sets).

| change | where | why |
|---|---|---|
| a null GWAS counts as available when its file or (PLINK2 engine) its clump cache file exists: `null_gwas_available()`, used by `ensure_background_loci` (the >= 90% check) and `_generate_background_loci_cached` | `depict_library.py` | the backgrounds are built from the caches only, so the null files are not needed for any N whose clumps stay at p <= 0.0625 (the cache level) |
| when a background needs clumps above the cache level and the null GWAS file is absent, the run stops with `NullGwasMissingError` naming the file and how to regenerate it (instead of skipping that null as "PLINK problems") | `get_null_clumps()` | a missing file must not silently drop nulls |

With the null GWAS files present nothing changes (same code path, same output).

## Background files read in a fixed order (tag `[order]`, 2026-12-04)

`PerformPathwayAnalysisSusceptibilityLoci` pools the background files (`permutation*.txt.gz`) in the order
`File.listFiles()` returns them, and the seeded null-locus draws pick from that pool. Local NTFS disks list names
alphabetically; the lab NAS (R:) lists them in another, name-hashed order. So the same seed gave slightly different
P values and FDR bins on R: than on C:. All seeded GRCh38 analyses up to this change used backgrounds on local NTFS.

| change | where | why |
|---|---|---|
| `Depict.jar`: new class `depict/DepictFiles` (`depict/src/java/src/depict/DepictFiles.java`), whose `listFiles(dir)` returns `dir.listFiles()` sorted as NTFS sorts names (case-insensitive, then exact). In `PerformPathwayAnalysisSusceptibilityLoci` the single call `invokevirtual File.listFiles()` becomes `invokestatic DepictFiles.listFiles(File)` (same length and stack effect; javap shows no other difference; passes `-Xverify:all`). Patched, not rebuilt, as for `[seed]` | `scripts/p10_sorted_listing_jar.py`, `logs/p10_sorted_listing_jar.md` | seeded results identical on any storage; on NTFS nothing changes |

Built on the permutation-cache jar (MD5 `8897997b...`); output MD5 `63018ccf37b49113b7b92bbcb56eb089`.
