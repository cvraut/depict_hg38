# DEPICT-GRCh38: DEPICT v1 on GRCh38 with the 1000 Genomes 30x EUR LD reference (Windows)

This is a port of **DEPICT v1** (Data-driven Expression-Prioritized Integration for Complex Traits; Pers et al.,
*Nat Commun* 2015) that takes **GRCh38** GWAS positions. Its LD reference is the 503 European samples of the
NYGC 1000 Genomes 30x high-coverage phased panel. It runs natively on Windows 10/11 (64-bit), from a desktop app or
the command line, and the package bundles everything it needs: Python, Java, PLINK and R.

DEPICT itself is unchanged: the gene sets, tissue expression data and method are DEPICT's own. Only the genome build,
the LD reference and the null GWAS behind its background loci are new. All results reproduce exactly when a random
seed is set (INSTALL.md, Reproducibility).

## Quick start (Windows 10/11)

From the GitHub repository (code and documentation; the runtime and data come from Zenodo):

```powershell
git clone https://github.com/cvraut/depict_hg38.git C:\DEPICT\depict_hg38
cd C:\DEPICT\depict_hg38
.\get_data.bat -SelfTest
```

`get_data.bat` downloads the Windows runtime and the GRCh38 data of this version from the Zenodo record named in
`ZENODO_RECORD.txt` (~5.5 GB with the MAF 0.01 set), checks their SHA-256 and unpacks them into the clone. It then runs
the setup and the self-test. `-Maf 0.01,0.001,0.0001` or `-AllMaf` adds the other MAF data sets. Then start the app with
`DEPICT_desktop\DEPICT_desktop.bat`. Without git: download all zips from the Zenodo record and unzip them into one
folder (INSTALL.md).

**Mirror.** The same zips and `SHA256SUMS.txt` are also on Dropbox:
<https://www.dropbox.com/scl/fo/2u9ednjrz7kui2m15ftvf/ABqgP_V3aYU_ZWwVIrp6BRY?rlkey=87w72z3kxyfaxfvmr75bdmkuq&st=vdqye87p&dl=0>. Download the zips you need into one folder, then run
`.\get_data.bat -Source <that folder>`. The checksums are the same as on Zenodo, so `get_data` checks the mirror's
files too. Zenodo is the archival copy.

## What is in the Zenodo record

All zips unpack into one folder, `depict_hg38/`. Unzip them into the same place. The software zip holds the same files
as the `depict_hg38` GitHub repository.

| file | contents | needed |
|---|---|---|
| `depict_hg38_software_v1.0.0.zip` | DEPICT code (Python 3 driver, Java source, patched `Depict.jar`), the desktop app, setup script, docs, the scripts that built the data, `MANIFEST.sha256` | yes |
| `depict_hg38_runtime_win64_v1.0.0.zip` | Python 3.11.9 + pinned packages, Temurin OpenJDK 8u512, PLINK 1.9 / 2.0, R 4.2.1 + ggplot2/dplyr/reshape2 | yes (Windows) |
| `depict_hg38_data_common_v1.0.0.zip` | DEPICT gene sets, tissue expression and annotation (Ensembl 76 coordinates on GRCh38); EUR-503 LD panel (`.pgen/.pvar/.psam`); null-GWAS phenotypes | yes |
| `depict_hg38_data_maf0.01_v1.0.0.zip` | LD collection and null-GWAS clump caches for variants with EUR MAF >= 1% (closest to original DEPICT); also the original DGI null GWAS mapped to GRCh38 | at least one MAF set |
| `depict_hg38_data_maf0.001_v1.0.0.zip` | the same for MAF >= 0.1% | optional |
| `depict_hg38_data_maf0.0001_v1.0.0.zip` | the same for every variant in EUR-503 (rare lead variants) | optional |
| `SHA256SUMS.txt` | checksums of the zips | |

Installation, the self-test and running DEPICT are covered in **[INSTALL.md](INSTALL.md)**.

## Differences from the original DEPICT

**Same as the original:**
- the gene sets (14,461 reconstituted; 10,968 tested), tissue/cell-type expression data and gene annotation IDs;
- the statistics (Java) and all default settings (500 permutations, 50 FDR repetitions, clumping 500 kb / r² 0.1).

**Different:**

| | original DEPICT v1 | this port |
|---|---|---|
| GWAS positions | hg19 | GRCh38 (the desktop app detects hg19 input and lifts it with the UCSC chain) |
| LD reference | 1000 Genomes phase 1 CEU/GBR/TSI | 1000 Genomes 30x (NYGC 2022), 503 EUR, rsIDs from dbSNP b157 |
| gene coordinates | Ensembl (hg19), 19,987 genes | Ensembl 76 GRCh38, same IDs; 19,519 genes (468 absent from Ensembl 76 dropped; `build/logs/p2_gene_annotation.md`) |
| LD collection (locus bounds) | SNPsnap, r² >= 0.5 | rebuilt with the SNPsnap recipe on the new panel, for 3 MAF thresholds |
| null GWAS for background loci | 500 DGI null GWAS (truncated at P ~0.056) | 500 new null GWAS on EUR-503 (any P cutoff, incl. 0.05) for each MAF set; the DGI nulls mapped to GRCh38 are also included |
| clumping | PLINK 1.9 | PLINK 2.0, unphased r² (PLINK 1.9 is still available) |
| driver | Python 2.7, Linux | Python 3, Windows (`DEPICT_desktop/depict/CHANGES_py3.md` lists every change) |
| `Depict.jar` | as released | four patches, each documented and rebuilt by a script in `build/scripts/`: the gene-prioritization limit goes from 5,000 to 20,000 genes (`p4_patch_jar.py`); an optional fixed random seed for reproducible runs (`p5_seed_jar.py`); and cached permutation z-scores, which give bit-identical results and a faster gene set step (`p8_permcache_jar.py`); and background files read in a fixed order, so seeded results do not depend on the disk (`p10_sorted_listing_jar.py`) |

`docs/validation_report.md` compares this port with the original DEPICT on published analyses.

## System requirements

- **Windows 10 or 11, 64-bit.** The code is portable, but the bundled runtime is for Windows only.
- **Memory.** 16 GB RAM is enough for the example gene sets. Full gene sets need a 12 GB Java heap, so 32 GB RAM
  is recommended; do not run two full analyses at once on 32 GB.
- **Disk.** About 9 GB of downloads and 11–14 GB once unzipped (with all three MAF sets). Setup and the first runs
  add up to ~2 GB: the `.bim` and Java's co-expression caches. Background loci add ~5–50 MB per new locus count.
- **Run time.** A typical 5e-8 GWAS (~50–600 loci) with full gene sets takes ~10–60 min on 12 threads.

## How to cite

If you use this package, please cite both of these:
- Pers TH, Karjalainen JM, Chan Y, et al. Biological interpretation of genome-wide association studies using predicted gene functions. *Nat Commun* 2015;6:5890. doi:10.1038/ncomms6890
- this package: Raut C. DEPICT-GRCh38 v1.0.0. Zenodo. doi:10.5281/zenodo.24841737

Please also cite the LD reference: Byrska-Bishop M, et al. High-coverage whole-genome sequencing of the expanded
1000 Genomes Project cohort including 602 trios. *Cell* 2022;185:3426-3440. doi:10.1016/j.cell.2022.08.004

Cite PLINK as well: Chang CC, et al. Second-generation PLINK. *GigaScience* 2015;4:7.

## License

The DEPICT code and data are distributed under the GNU General Public License v3 (`LICENSE`), as in the original
DEPICT repository and data bundle. The same applies to all changes in this package. Bundled third-party software and
its licenses are listed in `THIRD_PARTY.md`.

## Provenance

`BUILD_DATA.md` records every download, with versions and checksums, and the script that built each data file. It also
explains how to regenerate exactly the files that are left out to keep the upload small: the 1,500 null GWAS files (264 GB),
the PLINK 1 `.bed/.bim`, and the QC variant lists. The left-out files are not lost information: each was regenerated
from the shipped files and checked byte-for-byte on 2026-12-04.
