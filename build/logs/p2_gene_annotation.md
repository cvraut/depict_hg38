# Phase 2: GRCh38 gene annotation (Ensembl 76)

Output: `R:\Speliotes-Lab\Chinmay\depict_hg38_data\data_hg38\common\mapping_and_annotation_files\GPL570ProbeENSGInfo+HGNC_reformatted_GRCh38_ens76.txt`

| metric | value |
|---|---|
| genes in hg19 DEPICT annotation | 19987 |
| genes in GRCh38 annotation | 19519 |
| genes lost | 468 (list: logs/p2_genes_lost_ens76.tsv) |
| lost by reason | absent from Ensembl 76: 468 |
| lost by hg19 biotype (top) | protein_coding: 150, lincRNA: 142, processed_transcript: 44, pseudogene: 29, antisense: 19, protein_coding+processed_transcript: 18 |
| shared genes with identical start+end in both builds | 83 (0.43%) |
| shared genes changing chromosome | 0 |
| shared genes changing strand | 30 |
| gene length identical hg19 vs hg38 | 11791 (60.4%); Spearman rho of lengths 0.9803 |
| minimum autosomal order Spearman rho | 0.99950 |

Per chromosome:

| chr | genes hg19 | genes hg38 | coords differ | order Spearman rho | adjacent hg38 pairs in same hg19 order |
|---|---|---|---|---|---|
| 1 | 2040 | 1992 | 1992 (100.0%) | 1.00000 | 99.00% |
| 2 | 1329 | 1315 | 1309 (99.5%) | 1.00000 | 99.77% |
| 3 | 1134 | 1125 | 1125 (100.0%) | 1.00000 | 99.20% |
| 4 | 828 | 814 | 814 (100.0%) | 1.00000 | 100.00% |
| 5 | 911 | 899 | 899 (100.0%) | 1.00000 | 99.78% |
| 6 | 1117 | 1075 | 1073 (99.8%) | 1.00000 | 99.53% |
| 7 | 939 | 921 | 919 (99.8%) | 1.00000 | 99.46% |
| 8 | 736 | 719 | 719 (100.0%) | 1.00000 | 99.72% |
| 9 | 766 | 753 | 721 (95.8%) | 1.00000 | 99.60% |
| 10 | 788 | 759 | 759 (100.0%) | 1.00000 | 98.94% |
| 11 | 1177 | 1163 | 1124 (96.6%) | 1.00000 | 99.66% |
| 12 | 1064 | 1059 | 1059 (100.0%) | 1.00000 | 99.62% |
| 13 | 384 | 366 | 366 (100.0%) | 1.00000 | 99.73% |
| 14 | 671 | 656 | 656 (100.0%) | 1.00000 | 99.69% |
| 15 | 590 | 579 | 579 (100.0%) | 1.00000 | 98.79% |
| 16 | 769 | 748 | 748 (100.0%) | 1.00000 | 99.73% |
| 17 | 1113 | 1028 | 1028 (100.0%) | 1.00000 | 99.32% |
| 18 | 259 | 249 | 248 (99.6%) | 1.00000 | 99.60% |
| 19 | 1267 | 1229 | 1228 (99.9%) | 1.00000 | 98.94% |
| 20 | 617 | 612 | 612 (100.0%) | 1.00000 | 99.67% |
| 21 | 240 | 235 | 235 (100.0%) | 0.99950 | 98.72% |
| 22 | 466 | 459 | 459 (100.0%) | 0.99999 | 99.13% |
| 23 | 751 | 733 | 733 (100.0%) | 1.00000 | 99.59% |
| 24 | 31 | 31 | 31 (100.0%) | 1.00000 | 100.00% |
