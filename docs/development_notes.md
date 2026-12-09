# DEPICT on GRCh38 (1000 Genomes 30x high-coverage LD reference)

Port of DEPICT v1 (Pers et al. 2015) to accept GRCh38 GWAS positions, using the NYGC
1000 Genomes 30x high-coverage phased panel (GRCh38) as LD reference. Native Windows.

Status: **Phase 4 (validation) done, waiting at CHECKPOINT 4** (`logs/p4_checkpoint.md`, `validation_report.md`).
Earlier checkpoints: `logs/p1_checkpoint.md` (note its correction box), `logs/p2_checkpoint.md`, `logs/p3_checkpoint.md`.
All sanity checks: `logs/sanity_checks.md`.

## Layout

| Path | Contents | In git? |
|---|---|---|
| `original/depict/` | Pristine clone of the official DEPICT repo. Never modified. | no |
| `original/bundle/DEPICT/` | Pristine extract of the official data bundle `DEPICT_v1_rel194.tar.gz`. Never modified. | no |
| `scripts/` | One script per step (`p<phase>_<step>.*`), re-runnable. | yes |
| `logs/` | Step logs, checksums, `sanity_checks.md`. | `.md`/`.tsv`/`.txt` only |
| `tools/` | User-level installs of PLINK 1.9, PLINK 2.0, Temurin JDK 8. | no |
| `R:\Speliotes-Lab\Chinmay\depict_hg38_data\` | Large data (lab network share, user-designated folder, since 2026-11-16): `data_hg38/` (GRCh38 data for DEPICT), `work/`. Until 2026-11-16 this was `E:\DEPICT_external_drive_data\` (USB disk, failed; see Phase 3 notes). | no |

## Environment (recorded 2026-11-13, Phase 0)

| Item | Value |
|---|---|
| OS | Windows 11 Enterprise 10.0.22631 (native; no WSL/Docker) |
| CPU | Intel Xeon w3-2535, 10 cores / 20 threads |
| RAM | 31.3 GB total; only **1.7 GB free** at setup time (other apps) |
| Disk C: | 475 GB, **~29 GB free** before downloads (see disk note below) |
| Python | 3.11.9 (`C:\Users\craut\AppData\Local\Programs\Python\Python311`) |
| Java | Temurin OpenJDK 1.8.0_512-b09 (`tools/jdk/jdk8u512-b09`) |
| PLINK 1.9 | v1.90b7.2 64-bit (11 Dec 2023) (`tools/plink1.9/plink.exe`) — same build date as the official DEPICT Dockerfile |
| PLINK 2.0 | v2.0.0-b.1.4 64-bit (7 Nov 2026) (`tools/plink2/plink2.exe`) |
| git | 2.56.0.windows.1 |
| curl | 8.21.0 (Windows) |

**Warning:** `plink` on PATH is PuTTY's `plink.exe` (SSH client), not PLINK. Always use
the full path `tools/plink1.9/plink.exe` in configs and scripts.

## Downloads (pinned, with checksums)

| Item | URL | Version | SHA-256 |
|---|---|---|---|
| DEPICT source | https://github.com/perslab/depict | commit `0133ea9b8272c817e7195696e730ec9846169c93` (2025-12-10) | n/a (git) |
| DEPICT data bundle | Google Drive id `0B3TrbUOwncN-NG9nTFdDbC1rNXc` (link in the repo README; legacy Broad URL returns HTTP 502) | `DEPICT_v1_rel194.tar.gz` | see `logs/p0_bundle_checksums.txt` |
| PLINK 1.9 | https://s3.amazonaws.com/plink1-assets/plink_win64_20231211.zip | 20231211 | `05FDA57FED83056387CFA252D1724E0B4862FA9A323683D01E105DBA3070AD1D` |
| PLINK 2.0 | https://s3.amazonaws.com/plink2-assets/beta1/plink2_win64_20261107.zip | b1.4 20261107 | `0A7C1BFF1D5A3A7A01A27F789C4FBD92F7631C7ED27FD376B8C36FE2CF6F3F48` |
| Temurin JDK 8 | https://api.adoptium.net/v3/binary/latest/8/ga/windows/x64/jdk/hotspot/normal/eclipse (resolved to 8u512-b09) | 8u512-b09 | `20F248DDD600F900CD9B235D50D54CDB27E7B750F140D381176A7612C53663CD` |

No official checksum is published for the data bundle. Integrity was verified by: byte count
equal to the server's Content-Length, a complete gzip+tar decode, every extracted file
matching its tar-header size, and every `.gz` inside decompressing cleanly
(`scripts/p0_verify.py`). Our computed SHA-256/MD5 are recorded for future comparison.

## Phase 0 notes

- Bundle: 8.85 GB compressed, 16.56 GB uncompressed, 282,349 files (510 background
  directories `nloci{N}_...`). Downloaded 2026-11-13.
- **Code base:** the GitHub repo HEAD (`0133ea9`) is newer than the source inside the rel194
  bundle (`original/bundle/DEPICT/src`). We port the repo HEAD code and use the bundle only for
  data. Differences are listed in `logs/p1_source_audit.md` §7. The repo HEAD is what the
  official Dockerfile builds.
- The machine's global git setting `core.autocrlf=true` converted line endings in the
  `original/depict` checkout (content identical to the commit per `git status`). This project's
  repo sets `core.autocrlf=false`.
- The 500 original null GWAS **are** in the bundle (`backgrounds/null_gwas/dgi_1kg_hg19_null_{1..500}.tab.gz`,
  1.7 GB; top 500,000 variants each, columns `SNP`/`P`). An earlier version of this README and the Phase 1 checkpoint
  wrongly said they were missing; see the correction at the top of `logs/p1_checkpoint.md`.

- The bundle was **stream-extracted** (`scripts/p0_download_bundle.py`): the 8.85 GB
  tarball was never written to disk because C: has too little space for tarball + extract.
- The bundle contains symbolic links pointing at absolute Broad-cluster paths. They cannot
  work on Windows and were skipped; each is listed (type `s`/`h`) in
  `logs/p0_bundle_listing.tsv`.

## Phase 1 notes

- `depict/` is the working copy of the DEPICT code (`git archive` of 0133ea9, committed unchanged first, so
  `git log -p depict/` shows every change). Changes so far (all in `depict/src/python/depict.py`, tagged `[win-fix]`):
  install-root detection and collection basename no longer split paths on `/`.
- `data_hg19/` holds NTFS **hardlinks** to `original/bundle/DEPICT/data` (no extra disk). Java writes `.Coexpression.dat`
  caches next to its input matrices; with hardlinks any new file lands in `data_hg19/`, never in `original/`.
  `scripts/original_manifest.py verify` checks that `original/` is unchanged (size, mtime, SHA-256 > 1 MB).
- Baseline: `bash scripts/run_depict_py27.sh configs/baseline_hg19_example.cfg` (original Py2.7 driver, Python 2.7.18 +
  pandas 0.24.2 + numpy 1.16.6 + intervaltree 3.1.0 in `tools/python27`, Java 8). Output in `baseline/hg19_example/`.
- Extra pins: Python 2.7.18 MSI MD5 `a425c758d38f8e28b56f4724b499239a`; UCSC `hg19ToHg38.over.chain.gz`
  (Last-Modified 2014-01-01) MD5 `35887f73fe5e2231656504d1f6430900` (matches UCSC md5sum.txt), SHA-256
  `5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d`; pyliftover 0.4.1; Python 3 analysis libs
  pandas 2.2.3, numpy 2.1.3, scipy 1.14.1, matplotlib 3.9.2. Ensembl GTF MD5s in `logs/p1_ensembl_retention.tsv`.
- Python 3 helper scripts are run with `python -P -E` (`-I` would also hide the user site-packages).

## Phase 2 notes (GRCh38 reference panel and annotation)

Storage (Phase 2 as run): large files lived on `E:\DEPICT_external_drive_data` (a USB SMR hard disk; it failed on 2026-11-16 and the data were rebuilt on R:, see Phase 3 notes). All E: writes go through one
process; downloads are staged on the SSD and moved sequentially (`scripts/p2_panel_pipeline.py`).

| Download | URL | Version | Checksum |
|---|---|---|---|
| NYGC 1kG 30x phased panel chr1-22 (+.tbi) | https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/ | 20220422 release, files dated 2022-04-25 | MD5 per file = `20220804_manifest.txt` (all 44 verified; `.md5ok` next to each file) |
| 1000G sample lists | `release/20130502/integrated_call_samples_v3.20130502.ALL.panel`; `data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt` | | stored in `downloads/samples/` |
| dbSNP | https://ftp.ncbi.nih.gov/snp/archive/b157/VCF/GCF_000001405.40.gz (+.tbi) | build 157, GRCh38.p14 | MD5 `6a6f313e92a39c337571174dad12cfe1` (NCBI .md5) |
| GRCh38 reference (REF check only) | https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz | UCSC hg38 (2014-01-16) | MD5 `1c9dcaddfa41027f17cd8f7a82c7293b` (UCSC md5sum.txt) |
| Ensembl GTF | https://ftp.ensembl.org/pub/release-76/gtf/homo_sapiens/Homo_sapiens.GRCh38.76.gtf.gz | Ensembl 76 (pinned) | MD5 `ca58b4509acda9f50774730c5848f8fc` |

How the panel was built (scripts in order):
1. `p2_panel_pipeline.py`: verified VCF -> `plink2 --keep eur503.keep --mac 1 --output-chr 26 --vcf-half-call m
   --make-pgen pvar-cols=` (EUR-503 = the 503 EUR samples of the 2,504 unrelated set). Raw counts from the `.tbi`.
2. `p2_rsid_annotate.py`: dbSNP b157 rsID by exact chr/POS/REF/ALT match (99.99% of SNVs).
3. `p2_panel_finalize.py`: one record per position (highest EUR MAF; ties SNV first), IDs (unique rsID else
   `chr:pos:ref:alt`), merge -> `data_hg38/genotypes/EUR503_1kG30x_GRCh38.{bed,bim,fam}`; QC lists
   `data_hg38/maf{0.01,0.001,0.0001}/qc_variants.snplist` (`--geno 0.1 --hwe 1e-6 --maf X`).
4. `p2_gene_annotation.py`: `data_hg38/common/mapping_and_annotation_files/GPL570ProbeENSGInfo+HGNC_reformatted_GRCh38_ens76.txt`.
5. Checks: `p2_sanity_build.py`, `p2_sanity_panel.py`, `p2_variant_counts.py`.

Python 3 port of the DEPICT driver: see `depict/CHANGES_py3.md`; run with `python scripts/run_depict.py <config>`.

## Phase 3 notes (collections, null GWAS, background clumping)

Decisions (with the user, 2026-11-14):
- **No simulated cohort.** Null GWAS and LD use the 503 real EUR-503 individuals for every MAF set (HAPGEN2-style
  simulation was considered and dropped: it adds LD artefacts; no larger open unrelated-EUR WGS resource exists).
- **Both null GWAS sources.** (a) New EUR-503 null GWAS for all three MAF sets (needed for cutoff 0.05);
  (b) the original DGI null GWAS mapped to GRCh38 (MAF 0.01 only; their P are truncated at ~0.056, so 5e-8-type runs).
- **PLINK2 clumping, phased or unphased r^2.** Config `clumping_engine: plink2`, `plink2_clump_r2: phased|unphased`
  (default **unphased** since 2026-11-17, user decision: phased r^2 in this panel is lowered by phasing errors, see
  `logs/p3_ld_gap_tests.md`; phased stays available). PLINK 1.9 remains the default engine when the keys are absent (hg19 behaviour unchanged).

| Item | Location (R:\Speliotes-Lab\Chinmay\depict_hg38_data\data_hg38\...) | Script |
|---|---|---|
| LD collections (SNPsnap recipe: PLINK 1.9 `--r2` r^2>=0.5 within 1 Mb on the QC set; bounds = min/max over partners; nearest TSS; strict-overlap genes) | `maf{X}/ld0.5_collection_EUR503_1kG30x_GRCh38_maf{X}.txt.gz` | `scripts/p3_collection.py` |
| EUR-503 null GWAS: 500 N(0,1) phenotypes, seeds `20261114000 + i`, exact OLS t-test (no covariates), P to 9 significant digits | `maf{X}/null_gwas/eur503_null_{1..500}.tab.gz`; phenotypes `null_gwas_eur503_phenotypes.tsv.gz` | `scripts/p3_null_gwas.py` (orchestrated by `p3_null_gwas_run.py`) |
| DGI null GWAS on GRCh38 (rsID match in the MAF 0.01 set, else hg19 position lifted with the UCSC chain) | `maf0.01/null_gwas_dgi/dgi_1kg_grch38_null_{1..500}.tab.gz`; summary `logs/p3_dgi_null_map.md` | `scripts/p3_dgi_null_map.py` |
| Clump caches: each null GWAS clumped once with PLINK2 at p1 = 0.0625 (kb 500, r^2 0.1); every x5 relaxation level <= 0.0625 is a filter of it (prefix property, verified) | `<null dir>/clump_cache/EUR503_1kG30x_GRCh38_kb500_r20.1_{phased,unphased}/` | `scripts/p3_clump_cache_build.py` |

**E: failure and rebuild on R: (2026-11-15/16).** The USB disk (E:) returned I/O errors on 2026-11-15, then a
delayed-write failure on its file table during the cache build, and was no longer detected after a reboot. All
Phase 2-3 data were rebuilt in `R:\Speliotes-Lab\Chinmay\depict_hg38_data` by `scripts/p3_rebuild_on_r.sh` from the SSD
copy of the panel (`work/bed_cache/EUR503_1kG30x_GRCh38.{bed,pgen,pvar,psam}`, copied from E: before the problems):
common data (MD5-checked), gene annotation, `.bed` regenerated with `plink2 --make-bed` (byte-identical to the SSD copy),
QC lists, collections, null GWAS, DGI mapping and all clump caches. A full read-back compares every file with the sizes
and line counts recorded from E: before the failure (`logs/p3_verify_e.tsv` -> `logs/p3_verify_r.tsv`); see
`logs/sanity_checks.md`. The raw downloads (57 GB, on E:) were not fetched again; the Phase 2 scripts re-create them.

**DGI null GWAS 57, 69, 71, 171, 182 are not used** (user decision 2026-11-16). The original hg19 files contain
negative P values (15,178 / 88,504 / 84,019 / 17,967 / 89,140 of 500,000 rows, e.g. -9.4e-17, -6.2e-7) that PLINK 1.9
and PLINK2 reject. Original DEPICT skips them too ("PLINK problems with null GWAS ... ignoring"): its shipped
backgrounds (`data/backgrounds/nloci*`) have 495 permutations, missing exactly these five. So the DGI background uses
495 nulls, as in the original; the cache builder skips them on purpose and DEPICT skips them at run time.

Background loci are still made on demand per number of loci by DEPICT (`depict_library._generate_background_loci_cached`),
in `background_data_path/nloci{N}_..._clump-plink2-{phased,unphased}`; with the cache this takes minutes, no PLINK.
MHC on GRCh38: 24,999,772-35,032,223 (GRCh37 25-35 Mb lifted). Code changes: `depict/CHANGES_py3.md` ([plink2]).
Config template: `config_hg38_template.cfg`.

**Why unphased r^2 (2026-11-16/17).** Phased r^2 is lower than unphased r^2 in EUR-503, increasingly with distance and
for rare variants. Tests on chr22 (`logs/p3_ld_gap_tests.md`): the gap is a correlation between a person's two
chromosomes (random re-pairing removes it), it is not population structure (same size within each population), and it
is smaller in trio-parent populations (CEU, IBS) than in GBR/TSI. This matches the published phasing accuracy of the
panel (Byrska-Bishop et al. 2022, Cell, doi:10.1016/j.cell.2022.08.004: switch error 0.09% trio children, 0.22% trio
parents, 0.79% unrelated; EUR-503 contains no trio children). Unphased r^2 uses genotypes only. Collections were
always unphased (as SNPsnap); using phased r^2 there would narrow 27-30% of loci (`logs/p3_collection_phased_test.md`).

PLINK2 and PLINK 1.9 clumping do not give identical index variants (null 1, MAF 0.01, unphased: 6 of ~1,085 at
5e-4, 60 of ~5,000 at 2.5e-3; phased: 8 / 103); in DEPICT results the two engines agree closely (rho 0.991-0.997; `validation_report.md` section 6).

## Desktop app

For anyone in the lab: double-click `DEPICT desktop.lnk` in `R:\Speliotes-Lab\Chinmay\depict_hg38_data\DEPICT_desktop`.
This is a self-contained copy that needs no installation. It is made and updated from this checkout with
`scripts/app_deploy.py`. The app opens a window. In it you paste or load a SNP list (hg19 or GRCh38; the build is detected from
the positions, and hg19 is lifted), run DEPICT on GRCh38 with a progress bar and an estimated time remaining, and see
the tissue multiplot drawn by the lab's `tissue_plot.R`. Details: `app/README.md`.

## How to run

Requirements (all inside this project or on R:): `tools/` (JDK 8u512, PLINK 1.9, PLINK2), Python 3.11 with pandas,
numpy and scipy, and the GRCh38 data in `R:\Speliotes-Lab\Chinmay\depict_hg38_data\data_hg38`.

1. **Input.** A tab-separated GWAS file (plain or gzip) with GRCh38 positions: chromosome, position and P value
   columns (default names `Chr`, `Pos_hg38`, `P-value`; set `chr_col_name`, `pos_col_name`, `pvalue_col_name`).
   Autosomes are used. GRCh37 results must be lifted first; `scripts/p4_lift_teslovich.py` is a worked example
   (UCSC chain, pyliftover). Variants are matched to the panel by chr:pos, so lead SNPs in `_loci.txt` are named
   `chr:pos`.
2. **Config.** Copy `config_hg38_template.cfg` and set `analysis_path`, `label_for_output_files`,
   `gwas_summary_statistics_file`, the column names and `association_pvalue_cutoff`. Pick one MAF set (`maf0.01` is
   closest to original DEPICT) and the null GWAS (EUR-503 for any cutoff; DGI nulls for 5e-8 only). Keep
   `clumping_engine: plink2` and `plink2_clump_r2: unphased`.
3. **Run.**

   ```bash
   python -P -E scripts/run_depict.py configs/my_analysis.cfg
   ```

   Outputs in `analysis_path`: `<label>_loci.txt`, `_geneprioritization.txt`, `_genesetenrichment.txt`,
   `_tissueenrichment.txt`, plus `_depict.tab` (the reformatted GWAS, large for genome-wide files; safe to delete).
   The first run for a new number of loci N also builds the background in `background_data_path` (PLINK2 cache:
   minutes); later runs with the same N reuse it.

Resources and run times measured in Phase 4 (this machine, 32 GB RAM):

| analysis | loci | gene sets | threads / heap | time |
|---|---|---|---|---|
| Teslovich LDL, 5e-8 | 50 | example (4) | 4 / 3 GB | 1.5 min (15 min when the background is new) |
| Teslovich LDL, 5e-8 | 50 | full (10,968) | 12 / 12 GB | 11 min |
| GLGC 2021 LDL, 5e-8 | 620 | full | 12 / 12 GB | 52 min |
| known-answer GWAS, 0.05 | 3,656 | full | 4 / 12 GB | estimated ~33 h (12-15 h at 12 threads); not run (needs the Depict.jar patch) |

- `number_of_threads`: the template uses 4; the full-gene-set runs above used 12 without problems.
- `heap_size_in_mb`: 3000 is enough for the example gene sets; use 12000 for the full gene sets. Do not run two
  full-gene-set analyses at the same time on a 32 GB machine.
- Analyses at 0.05 (the lab setting) give thousands of loci: they need the patched `Depict.jar` (5,000-gene limit,
  `logs/p4_patch_jar.md`) and run for a day or more. Validation in Phase 4 was done at 5e-8 only (user decisions
  2026-11-18 and 2026-11-20). For GLGC 2021 LDL, 0.05 gives 2,729 loci containing 89% of all genes.
- Results vary a little between runs (random background sampling); FDR bins near a threshold can change between
  replicates (`validation_report.md`).
