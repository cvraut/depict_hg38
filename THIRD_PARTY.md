# Third-party software and data in this package

All components are redistributed unmodified, except DEPICT, whose changes are documented in
`DEPICT_desktop/depict/CHANGES_py3.md` and `BUILD_DATA.md` section 4.

## Software

| component | where | version | license |
|---|---|---|---|
| DEPICT (code; Pers lab) | `DEPICT_desktop/depict/` | v1, commit 0133ea9 + this port's changes | GNU GPL v3 (`LICENSE`) |
| DEPICT tissue plot script (modified) | `DEPICT_desktop/app/plotting/tissue_plot.R` | | GNU GPL v3 |
| Java libraries shipped with DEPICT: Jama, Colt, Apache Commons Math 2.0, JSC, JSci | `DEPICT_desktop/depict/src/java/dist/lib/` | as in DEPICT v1 | their own licenses (Jama: public domain; Colt: CERN license; Commons Math: Apache 2.0; JSci: LGPL; JSC: as distributed with DEPICT) |
| Python | `DEPICT_desktop/python/` | 3.11.9 | PSF License (`python/LICENSE.txt`) |
| numpy, scipy, pandas | `python/Lib/site-packages/` | 2.1.3, 1.14.1, 2.2.3 | BSD 3-clause (license files in each `*.dist-info`) |
| pyliftover | same | 0.4.1 | MIT |
| intervaltree, sortedcontainers | same | 3.1.0, 2.4.0 | Apache 2.0 |
| python-dateutil, pytz, tzdata | same | as pinned in `app/requirements_app.txt` | Apache 2.0 / BSD; MIT; Apache 2.0 |
| Microsoft Visual C++ 2015-2022 runtime DLLs | `python/*.dll` | | redistributable under the Visual Studio license terms |
| Eclipse Temurin OpenJDK | `DEPICT_desktop/tools/jdk/` | 8u512-b09 (without `src.zip` and `sample/`) | GPL v2 with Classpath Exception (`jdk/LICENSE`, `ASSEMBLY_EXCEPTION`, `THIRD_PARTY_README`) |
| PLINK 1.9 | `DEPICT_desktop/tools/plink1.9/` | v1.90b7.2 (2023-12-11) | GNU GPL v3 (`plink1.9/LICENSE`) |
| PLINK 2.0 (with ldsc, mtag, vcf_subset from the same release zip) | `DEPICT_desktop/tools/plink2/` | v2.0.0-b.1.4 (2026-11-07) | GNU GPL v3 |
| R | `tools/R-4.2.1/` | 4.2.1 | GNU GPL v2 / v3 (`R-4.2.1/COPYING`) |
| R packages ggplot2, dplyr, reshape2 and dependencies | `tools/R-4.2.1/library/` | as bundled | MIT / GPL (see each package's `DESCRIPTION`) |

## Data

| data | where | source and terms |
|---|---|---|
| DEPICT reconstituted gene sets, tissue expression, probe/gene mappings, GO/MGI/InWeb/eQTL files | `data_hg38/common/` | DEPICT v1 data bundle rel194, unchanged (MD5s in `data_hg38/common_md5_source.txt`); distributed with DEPICT under GPL v3. Cite Pers et al. 2015 |
| GRCh38 gene annotation | `data_hg38/common/mapping_and_annotation_files/*_GRCh38_ens76.txt` | derived from DEPICT's annotation and Ensembl release 76 (no restrictions on use) |
| EUR-503 LD panel and everything derived from it (collections, null GWAS caches, position index) | `data_hg38/genotypes/`, `data_hg38/maf*/`, `data_hg38/app/` | derived from the 1000 Genomes Project 30x data (NYGC; Byrska-Bishop et al. 2022). 1000 Genomes data are freely available without restriction; please cite the panel |
| rsIDs | in the panel `.pvar` | NCBI dbSNP build 157 (public domain) |
| DGI null GWAS (clump caches) | `data_hg38/maf0.01/null_gwas_dgi/` | derived from the null GWAS in the DEPICT data bundle |
| UCSC hg19ToHg38 chain | `DEPICT_desktop/downloads/chain/` | UCSC Genome Browser, freely available |
