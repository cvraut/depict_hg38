"""Validate scripts/p3_null_gwas.py against plink2 --glm on one chromosome (phenotypes 1-3, MAF 0.0001 set).
Usage: python -P -E scripts/p3_null_gwas_check.py <project_root> <E_root> <test_out_dir> <chr>"""
import os, subprocess, sys, numpy as np, pandas as pd
root, E, T, c = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
PRE = os.path.join(E, "data_hg38", "genotypes", "EUR503_1kG30x_GRCh38")
fam = pd.read_csv(PRE + ".fam", sep=r"\s+", header=None, usecols=[0, 1], dtype=str); n = len(fam)
ph = fam.set_axis(["#FID", "IID"], axis=1)
for i in (1, 2, 3):
    ph[f"P{i}"] = np.random.default_rng(20261114000 + i).standard_normal(n)
pf = os.path.join(T, "pheno.tsv"); ph.to_csv(pf, sep="\t", index=False, float_format="%.17g")
subprocess.run([os.path.join(root, "tools", "plink2", "plink2.exe"), "--bfile", PRE, "--chr", c, "--extract",
                os.path.join(E, "data_hg38", "maf0.0001", "qc_variants.snplist"), "--pheno", pf, "--glm", "allow-no-covars",
                "cols=+a1freq", "--memory", "3000", "--threads", "4", "--out", os.path.join(T, "plink2")], check=True, capture_output=True)
rows = []
for i in (1, 2, 3):
    a = pd.read_csv(os.path.join(T, f"plink2.P{i}.glm.linear"), sep="\t", usecols=["ID", "P"])
    b = pd.read_csv(os.path.join(T, "maf0.0001", "null_gwas", f"eur503_null_{i}.tab.gz"), sep="\t")
    m = a.merge(b, left_on="ID", right_on="SNP", suffixes=("_plink2", "_ours"))
    rel = np.abs(np.log10(m.P_plink2) - np.log10(m.P_ours))
    rows.append((i, len(a), len(b), len(m), float(rel.max()), float(np.corrcoef(np.log10(m.P_plink2), np.log10(m.P_ours))[0, 1])))
for r in rows:
    print("pheno %d: plink2 %d ours %d matched %d; max |log10 p diff| %.2e; r(log10 p) %.8f" % r)
