# How the data and the software were built, and how to regenerate what is not shipped

The scripts are in `build/scripts/`, exactly as they were run. Their paths are those of the original machine (a project
checkout under `C:/Users/...`, data under a network share `R:/...`). Their logs are in `build/logs/`, and the full
development notes, including every decision, are in `docs/development_notes.md`. To re-run a script, change the path
variables at its top.

## 1. Pinned inputs

| item | source | version | checksum |
|---|---|---|---|
| DEPICT source | https://github.com/perslab/depict | commit `0133ea9b8272c817e7195696e730ec9846169c93` (2025-12-10) | git |
| DEPICT data bundle | `DEPICT_v1_rel194.tar.gz` (Google Drive id `0B3TrbUOwncN-NG9nTFdDbC1rNXc`, linked from the DEPICT README) | rel194 | `build/logs/p0_bundle_checksums.txt` (no official checksum is published) |
| 1000 Genomes 30x phased panel, chr1-22 | https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/ | 20220422 | MD5 per file from `20220804_manifest.txt` |
| sample lists | `release/20130502/integrated_call_samples_v3.20130502.ALL.panel` | | EUR-503 = the 503 EUR samples of the 2,504 unrelated |
| dbSNP | https://ftp.ncbi.nih.gov/snp/archive/b157/VCF/GCF_000001405.40.gz | b157, GRCh38.p14 | MD5 `6a6f313e92a39c337571174dad12cfe1` |
| Ensembl GTF | https://ftp.ensembl.org/pub/release-76/gtf/homo_sapiens/Homo_sapiens.GRCh38.76.gtf.gz | 76 | MD5 `ca58b4509acda9f50774730c5848f8fc` |
| UCSC liftover chain | `hg19ToHg38.over.chain.gz` (shipped in `DEPICT_desktop/downloads/chain/`) | 2014-01-01 | MD5 `35887f73fe5e2231656504d1f6430900` |
| PLINK 1.9 | https://s3.amazonaws.com/plink1-assets/plink_win64_20231211.zip | v1.90b7.2 | SHA-256 `05FDA57FED83056387CFA252D1724E0B4862FA9A323683D01E105DBA3070AD1D` |
| PLINK 2.0 | https://s3.amazonaws.com/plink2-assets/beta1/plink2_win64_20261107.zip | v2.0.0-b.1.4 | SHA-256 `0A7C1BFF1D5A3A7A01A27F789C4FBD92F7631C7ED27FD376B8C36FE2CF6F3F48` |
| Temurin OpenJDK 8 | https://adoptium.net | 8u512-b09 | SHA-256 `20F248DDD600F900CD9B235D50D54CDB27E7B750F140D381176A7612C53663CD` |
| Python | python.org | 3.11.9 | packages pinned in `DEPICT_desktop/app/requirements_app.txt` |
| R | CRAN | 4.2.1 | ggplot2, dplyr, reshape2 and their dependencies (as bundled) |

## 2. Data pipeline (as run, November 2026)

| step | output (under `data_hg38/`) | script |
|---|---|---|
| download and verify the DEPICT bundle | (DEPICT's hg19 data) | `p0_download_bundle.py`, `p0_verify.py` |
| download the panel and dbSNP (resumable, MD5-checked) | | `p2_download.sh`, `p2_panel_pipeline.py`, `segdl.py` |
| import EUR-503 (`plink2 --keep --mac 1 --output-chr 26 --vcf-half-call m --make-pgen`) | per-chromosome pgen | `p2_panel_pipeline.py` (`p2_panel_import.sh`) |
| rsIDs: exact chr/POS/REF/ALT match to dbSNP b157 | | `p2_rsid_annotate.py` |
| one record per position (highest EUR MAF; ties: SNV first); IDs = rsID, else `chr:pos:ref:alt`; merge | `genotypes/EUR503_1kG30x_GRCh38.*` | `p2_panel_finalize.py` |
| QC variant lists (`--geno 0.1 --hwe 1e-6 --maf X`) | `maf<X>/qc_variants.snplist` (not shipped, see 3) | `p2_panel_finalize.py` |
| gene annotation: DEPICT's genes with Ensembl 76 GRCh38 coordinates | `common/mapping_and_annotation_files/GPL570ProbeENSGInfo+HGNC_reformatted_GRCh38_ens76.txt` | `p1_ensembl_retention.py`, `p2_gene_annotation.py` |
| build-independent DEPICT data copied from the bundle (MD5 list: `common_md5_source.txt`) | `common/` | `p3_rebuild_on_r.sh` step 1 |
| LD collections, SNPsnap recipe: PLINK 1.9 `--r2` r² >= 0.5 within 1 Mb on the QC set, bounds = min/max over partners, nearest TSS, strict-overlap genes | `maf<X>/ld0.5_collection_EUR503_1kG30x_GRCh38_maf<X>.txt.gz` | `p3_collection.py` |
| 500 EUR-503 null GWAS per MAF set: phenotype i = 503 N(0,1) draws, `numpy.random.default_rng(20261114000 + i)` in `.fam` order; exact OLS t-test without covariates (checked against `plink2 --glm`, `build/logs/p3_null_gwas_check.log`); P to 9 significant digits | `maf<X>/null_gwas/eur503_null_<i>.tab.gz` (not shipped, see 3); phenotypes `null_gwas_eur503_phenotypes.tsv.gz` (shipped) | `p3_null_gwas.py`, `p3_null_gwas_run.py` |
| DGI null GWAS (bundle, hg19) mapped to GRCh38: rsID match in the MAF 0.01 set, else hg19 position lifted with the UCSC chain. Nulls 57, 69, 71, 171 and 182 contain negative P values, so they are skipped, as in original DEPICT | `maf0.01/null_gwas_dgi/` (only the caches are shipped) | `p3_dgi_null_map.py` |
| clump caches: each null GWAS clumped once with PLINK2 at p1 = 0.0625 (`--clump-kb 500 --clump-r2 0.1`, unphased). Every lower clumping threshold is a filter of this result (verified) | `<null dir>/clump_cache/EUR503_1kG30x_GRCh38_kb500_r20.1_unphased/*.clumps.tsv.gz` | `p3_clump_cache_build.py` |
| build-detection position indexes for the app | `app/positions_{hg19,hg38}.npz` | `app_build_position_index.py` |

The background loci for N loci are built by DEPICT itself, on demand, from the clump caches
(`depict_library._generate_background_loci_cached`). They are written to
`maf<X>/backgrounds/nloci<N>_..._clump-plink2-unphased/`.

## 3. Regenerating the files that are not shipped

Each of these was regenerated from the shipped files on 2026-12-04 and compared byte-for-byte with the original.

| file | how | check |
|---|---|---|
| `genotypes/EUR503_1kG30x_GRCh38.bim` | `setup_install.py` (`plink2 --pfile ... --make-just-bim`) | MD5 `d154a1cf7214ed98d4af1d65eed7abe2`, identical |
| `.bed`, `.fam` | `setup_install.py --with-bed` (`plink2 --pfile ... --make-bed`) | `.bed` MD5 `2b7631365eb3fc1ccda74bd760554568`, identical |
| `maf<X>/qc_variants.snplist` | `plink2 --bfile genotypes\EUR503_1kG30x_GRCh38 --geno 0.1 --hwe 1e-6 --maf <X> --write-snplist --out maf<X>\qc_variants` | MD5s for 0.01 / 0.001 / 0.0001: `25254b93...`, `f3b8f59d...`, `fdaf80cc...`, identical |
| EUR-503 null GWAS | below | chr22 of null GWAS 1 regenerated in all three MAF sets: identical |
| phased clump caches | built automatically by DEPICT with `plink2_clump_r2: phased`, once the null GWAS files are present | |
| `*.Coexpression.dat` | written by DEPICT's Java step next to the gene set / tissue matrices on first use | |

Regenerating the EUR-503 null GWAS needs about 53 / 90 / 121 GB of disk for the MAF 0.01 / 0.001 / 0.0001 sets, plus
the `.bed`. All three sets took about a day and a half on a 10-core workstation with 3 workers. From `depict_hg38\`, after `setup_install.py --with-bed`:

```powershell
$py = ".\DEPICT_desktop\python\python.exe"; $p2 = ".\DEPICT_desktop\tools\plink2\plink2.exe"
foreach ($m in "0.01","0.001","0.0001") { & $p2 --bfile data_hg38\genotypes\EUR503_1kG30x_GRCh38 --geno 0.1 --hwe 1e-6 --maf $m --write-snplist --out data_hg38\maf$m\qc_variants }
mkdir logs -Force   # the script appends to logs\p3_null_gwas.log
# <E> = the folder that contains data_hg38\ (here: .); the script writes <out>\maf<X>\null_gwas\eur503_null_<i>.tab.gz
& $py -P -E build\scripts\p3_null_gwas.py prep . . work\null_prep
& $py -P -E build\scripts\p3_null_gwas.py run  . . work\null_prep data_hg38 1 500
```

`prep` also rewrites `null_gwas_eur503_phenotypes.tsv.gz`, which must be identical to the shipped one.
`build/scripts/p3_null_gwas_run.py` runs the same work in parallel groups, with RAM checks. Once the files are in
`maf<X>/null_gwas/`, DEPICT uses them whenever a background needs clumps above p = 0.0625, and it extends the caches
by itself.

## 4. The DEPICT code

- **Python driver.** `DEPICT_desktop/depict/src/python/` is DEPICT's driver at commit `0133ea9`, ported to Python 3 and
  Windows. Every change is listed in `DEPICT_desktop/depict/CHANGES_py3.md` and tagged in the code (`[py3]`, `[fix]`,
  `[win]`, `[plink2]`, `[seed]`, `[package]`).
- **`Depict.jar`.** The original MD5 is `8cdd9509ad7c8a8001a6922cebccc096`; the shipped MD5 is
  `63018ccf37b49113b7b92bbcb56eb089`. It was made in four steps, each re-runnable, with its log in `build/logs/`:
  1. `p4_patch_jar.py`: the gene-prioritization array goes from 5,000 to 20,000 genes. This is one bytecode constant,
     MD5 `3889e036...`.
  2. `p5_seed_jar.py`: adds `depict/DepictRandom` for the optional seed (`-Ddepict.seed`, set from `random_seed`),
     MD5 `e774dd1a...`.
  3. `p8_permcache_jar.py`: caches the permutation z-scores of the gene set / tissue step, which are identical across
     the 50 FDR repetitions. The output is bit-identical; `-Ddepict.permcache=false` turns the cache off.
     MD5 `8897997b...`.
  4. `p10_sorted_listing_jar.py`: Java reads the background files in name order (as NTFS lists them), not in the
     order the file system returns them, so seeded runs give the same results on any storage. NTFS results are
     unchanged. New class `depict/DepictFiles`.

  The changed Java sources are in `DEPICT_desktop/depict/src/java/src/depict/`.
- **Desktop app.** `DEPICT_desktop/app/`. `build/scripts/app_deploy.py` made the lab's shared copy, which has the same
  layout as this package.

## 5. Making this package

`build/scripts/zenodo_package.py` builds the zips and `MANIFEST.sha256`. It reads the checkout and the data folder;
see its header for what goes into each part.
