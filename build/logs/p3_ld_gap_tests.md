# Why phased r^2 < unphased r^2? (chr22, MAF 0.01 QC set; scripts/p3_ld_gap_tests.py, 2026-11-16)

200,000 random pairs of 7,934,201 with r^2 >= 0.3 (phased or unphased, all 503); 5 re-pairings per group.
gap_inter_chrom = unphased - re-paired (correlation between a person's two chromosomes: structure or phasing errors); gap_estimator = re-paired - phased. Means over pairs.


## all

| group | samples | trio parents | n pairs | phased | unphased | re-paired | gap total | gap inter-chrom | gap estimator |
|---|---|---|---|---|---|---|---|---|---|
| ALL | 503 | 187 | 200,000 | 0.5975 | 0.6446 | 0.5969 | 0.0471 | 0.0477 | -0.0006 |
| CEU | 99 | 87 | 199,518 | 0.6136 | 0.6533 | 0.6143 | 0.0398 | 0.039 | 0.0008 |
| GBR | 91 | 0 | 194,079 | 0.6147 | 0.662 | 0.6135 | 0.0472 | 0.0484 | -0.0012 |
| IBS | 107 | 100 | 196,800 | 0.5968 | 0.6339 | 0.5982 | 0.0372 | 0.0357 | 0.0014 |
| TSI | 107 | 0 | 198,887 | 0.5889 | 0.6419 | 0.5884 | 0.0531 | 0.0536 | -0.0005 |
| FIN | 99 | 0 | 196,824 | 0.6123 | 0.6539 | 0.6136 | 0.0416 | 0.0403 | 0.0013 |

## dist_0-10kb

| group | samples | trio parents | n pairs | phased | unphased | re-paired | gap total | gap inter-chrom | gap estimator |
|---|---|---|---|---|---|---|---|---|---|
| ALL | 503 | 187 | 43,606 | 0.7291 | 0.736 | 0.729 | 0.0069 | 0.007 | -0.0002 |
| CEU | 99 | 87 | 43,442 | 0.7342 | 0.7431 | 0.7346 | 0.0089 | 0.0085 | 0.0004 |
| GBR | 91 | 0 | 43,219 | 0.7423 | 0.7474 | 0.742 | 0.0051 | 0.0054 | -0.0003 |
| IBS | 107 | 100 | 43,284 | 0.7237 | 0.7276 | 0.7243 | 0.0039 | 0.0033 | 0.0006 |
| TSI | 107 | 0 | 43,410 | 0.724 | 0.7316 | 0.7242 | 0.0075 | 0.0073 | 0.0002 |
| FIN | 99 | 0 | 42,462 | 0.7322 | 0.7366 | 0.733 | 0.0044 | 0.0037 | 0.0008 |

## dist_10-100kb

| group | samples | trio parents | n pairs | phased | unphased | re-paired | gap total | gap inter-chrom | gap estimator |
|---|---|---|---|---|---|---|---|---|---|
| ALL | 503 | 187 | 103,132 | 0.6096 | 0.6368 | 0.6091 | 0.0272 | 0.0277 | -0.0005 |
| CEU | 99 | 87 | 102,938 | 0.6241 | 0.6466 | 0.6252 | 0.0225 | 0.0215 | 0.0011 |
| GBR | 91 | 0 | 101,309 | 0.6229 | 0.6503 | 0.6218 | 0.0274 | 0.0285 | -0.001 |
| IBS | 107 | 100 | 101,605 | 0.6014 | 0.6196 | 0.6029 | 0.0182 | 0.0166 | 0.0015 |
| TSI | 107 | 0 | 102,580 | 0.5984 | 0.633 | 0.5981 | 0.0346 | 0.0349 | -0.0003 |
| FIN | 99 | 0 | 101,987 | 0.627 | 0.6505 | 0.6285 | 0.0235 | 0.022 | 0.0015 |

## dist_100-1000kb

| group | samples | trio parents | n pairs | phased | unphased | re-paired | gap total | gap inter-chrom | gap estimator |
|---|---|---|---|---|---|---|---|---|---|
| ALL | 503 | 187 | 53,262 | 0.4663 | 0.5848 | 0.4651 | 0.1186 | 0.1198 | -0.0012 |
| CEU | 99 | 87 | 53,138 | 0.4945 | 0.5929 | 0.495 | 0.0984 | 0.0979 | 0.0005 |
| GBR | 91 | 0 | 49,551 | 0.4868 | 0.6113 | 0.4845 | 0.1245 | 0.1269 | -0.0024 |
| IBS | 107 | 100 | 51,911 | 0.4818 | 0.5839 | 0.4837 | 0.1021 | 0.1002 | 0.0019 |
| TSI | 107 | 0 | 52,897 | 0.4594 | 0.5856 | 0.4579 | 0.1262 | 0.1277 | -0.0015 |
| FIN | 99 | 0 | 52,375 | 0.4866 | 0.5936 | 0.4878 | 0.107 | 0.1057 | 0.0012 |

## maf_0-0.02

| group | samples | trio parents | n pairs | phased | unphased | re-paired | gap total | gap inter-chrom | gap estimator |
|---|---|---|---|---|---|---|---|---|---|
| ALL | 503 | 187 | 20,638 | 0.5437 | 0.7011 | 0.5425 | 0.1575 | 0.1586 | -0.0012 |
| CEU | 99 | 87 | 20,201 | 0.5973 | 0.7274 | 0.5962 | 0.1301 | 0.1312 | -0.0011 |
| GBR | 91 | 0 | 15,540 | 0.5945 | 0.7878 | 0.5944 | 0.1933 | 0.1934 | -0.0001 |
| IBS | 107 | 100 | 18,339 | 0.5856 | 0.718 | 0.5834 | 0.1324 | 0.1346 | -0.0022 |
| TSI | 107 | 0 | 19,604 | 0.5133 | 0.6877 | 0.5101 | 0.1744 | 0.1776 | -0.0032 |
| FIN | 99 | 0 | 18,213 | 0.6145 | 0.7206 | 0.618 | 0.1061 | 0.1026 | 0.0035 |

## maf_0.02-0.05

| group | samples | trio parents | n pairs | phased | unphased | re-paired | gap total | gap inter-chrom | gap estimator |
|---|---|---|---|---|---|---|---|---|---|
| ALL | 503 | 187 | 27,492 | 0.5855 | 0.6863 | 0.5847 | 0.1008 | 0.1017 | -0.0008 |
| CEU | 99 | 87 | 27,447 | 0.6081 | 0.6964 | 0.6078 | 0.0883 | 0.0886 | -0.0003 |
| GBR | 91 | 0 | 26,669 | 0.6048 | 0.7049 | 0.6034 | 0.1001 | 0.1015 | -0.0014 |
| IBS | 107 | 100 | 26,591 | 0.5805 | 0.6716 | 0.5804 | 0.0911 | 0.0912 | -0.0001 |
| TSI | 107 | 0 | 27,413 | 0.5803 | 0.6846 | 0.5791 | 0.1043 | 0.1055 | -0.0013 |
| FIN | 99 | 0 | 26,755 | 0.6044 | 0.7015 | 0.6033 | 0.0971 | 0.0982 | -0.0011 |

## maf_0.05-0.2

| group | samples | trio parents | n pairs | phased | unphased | re-paired | gap total | gap inter-chrom | gap estimator |
|---|---|---|---|---|---|---|---|---|---|
| ALL | 503 | 187 | 68,299 | 0.6013 | 0.6319 | 0.6004 | 0.0305 | 0.0314 | -0.0009 |
| CEU | 99 | 87 | 68,299 | 0.6096 | 0.6384 | 0.6101 | 0.0288 | 0.0284 | 0.0004 |
| GBR | 91 | 0 | 68,299 | 0.6167 | 0.647 | 0.6153 | 0.0303 | 0.0317 | -0.0014 |
| IBS | 107 | 100 | 68,299 | 0.6009 | 0.6267 | 0.6043 | 0.0258 | 0.0224 | 0.0034 |
| TSI | 107 | 0 | 68,299 | 0.5903 | 0.6243 | 0.5907 | 0.0341 | 0.0337 | 0.0004 |
| FIN | 99 | 0 | 68,285 | 0.6085 | 0.6401 | 0.6086 | 0.0317 | 0.0316 | 0.0001 |

## maf_0.2-0.51

| group | samples | trio parents | n pairs | phased | unphased | re-paired | gap total | gap inter-chrom | gap estimator |
|---|---|---|---|---|---|---|---|---|---|
| ALL | 503 | 187 | 83,571 | 0.6116 | 0.6272 | 0.6114 | 0.0157 | 0.0158 | -0.0001 |
| CEU | 99 | 87 | 83,571 | 0.6225 | 0.6334 | 0.6243 | 0.011 | 0.0091 | 0.0019 |
| GBR | 91 | 0 | 83,571 | 0.6201 | 0.6371 | 0.6189 | 0.017 | 0.0182 | -0.0012 |
| IBS | 107 | 100 | 83,571 | 0.601 | 0.6094 | 0.602 | 0.0084 | 0.0073 | 0.001 |
| TSI | 107 | 0 | 83,571 | 0.6083 | 0.6316 | 0.6079 | 0.0233 | 0.0237 | -0.0004 |
| FIN | 99 | 0 | 83,571 | 0.6176 | 0.6355 | 0.6201 | 0.0179 | 0.0154 | 0.0025 |

## Inter-chromosome gap (unphased - re-paired) by bin and group

| bin | ALL | CEU (87/99 trio parents) | GBR (0) | IBS (100/107) | TSI (0) | FIN (0) |
|---|---|---|---|---|---|---|
| all pairs | 0.048 | 0.039 | 0.048 | 0.036 | 0.054 | 0.040 |
| 0-10 kb | 0.007 | 0.009 | 0.005 | 0.003 | 0.007 | 0.004 |
| 10-100 kb | 0.028 | 0.022 | 0.029 | 0.017 | 0.035 | 0.022 |
| 100-1000 kb | 0.120 | 0.098 | 0.127 | 0.100 | 0.128 | 0.106 |
| rarer MAF <= 0.02 | 0.159 | 0.131 | 0.193 | 0.135 | 0.178 | 0.103 |
| 0.02-0.05 | 0.102 | 0.089 | 0.102 | 0.091 | 0.106 | 0.098 |
| 0.05-0.2 | 0.031 | 0.028 | 0.032 | 0.022 | 0.034 | 0.032 |
| 0.2-0.5 | 0.016 | 0.009 | 0.018 | 0.007 | 0.024 | 0.015 |

Estimator part (re-paired - phased): -0.0012 to +0.0014 in every group and bin.

## Interpretation (2026-11-16)

1. Not the estimator: after re-pairing, unphased r^2 equals phased r^2 (difference ~0.001). The whole gap is a positive
   correlation between the two chromosomes of a person, which only unphased r^2 sees.
2. Not population structure: the gap is as large within each single population (0.036-0.054) as in the mixed 503
   (0.048), and FIN is not an outlier.
3. Trio parents (CEU, IBS) have a smaller gap than similar populations without trios (GBR, TSI): 0.039 vs 0.048 and
   0.036 vs 0.054 overall, about half for common variants (0.009 vs 0.018; 0.007 vs 0.024), but not ~0.
   The gap grows with distance and is largest for rare variants: the pattern of phasing switch errors. In a randomly
   mating population, correlation between a person's two chromosomes should be ~0 (inbreeding would lower, not raise,
   genotype r^2), so a positive one points to phase errors. The remaining gap in trio parents means either their phase is
   less exact than assumed or a further source exists; not resolved with these data (the trio children are not in the
   EUR-503 extract).
Consequence: phased r^2 in this panel is lowered by a phase-related artefact, not by removing structure; unphased r^2
(independent of phase) is the more reliable LD measure here.
