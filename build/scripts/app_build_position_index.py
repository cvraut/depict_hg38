"""DEPICT desktop app: build the position indexes used to detect the genome build of an input SNP list.

For each build, every autosomal position in the LD panel DEPICT uses, as sorted unique int32 arrays per chromosome:
  hg19  : 1000 Genomes phase 1 CEU/GBR/TSI panel shipped with DEPICT (data_hg19/genotype_data_plink/..._noduplicates.bim)
  GRCh38: 1000 Genomes 30x EUR-503 panel (data_hg38/genotypes/EUR503_1kG30x_GRCh38.bim)
Output: <data_root>/data_hg38/app/positions_hg19.npz, positions_hg38.npz (keys "1".."22").
Usage: python -P -E scripts/app_build_position_index.py <project_root> <data_root>
"""
import os, sys
import numpy as np, pandas as pd

root, D = sys.argv[1], sys.argv[2]
out = os.path.join(D, "data_hg38", "app"); os.makedirs(out, exist_ok=True)
for build, bim in (("hg19", os.path.join(root, "data_hg19", "genotype_data_plink",
                    "CEU_GBR_TSI_unrelated.phase1_release_v3.20101123.snps_indels_svs.genotypes_noduplicates.bim")),
                   ("hg38", os.path.join(D, "data_hg38", "genotypes", "EUR503_1kG30x_GRCh38.bim"))):
    pos = {str(c): [] for c in range(1, 23)}
    for ch in pd.read_csv(bim, sep=r"\s+", header=None, usecols=[0, 3], names=["c", "p"], dtype={"c": str, "p": np.int64},
                          chunksize=5_000_000, engine="c"):
        ch = ch[ch.c.isin(pos)]
        for c, g in ch.groupby("c"):
            pos[c].append(g.p.to_numpy(np.int32))
    arr = {c: np.unique(np.concatenate(v)) for c, v in pos.items()}
    np.savez_compressed(os.path.join(out, f"positions_{build}.npz"), **arr)
    print(build, sum(len(a) for a in arr.values()), "positions")
