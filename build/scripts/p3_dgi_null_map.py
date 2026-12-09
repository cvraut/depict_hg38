"""Phase 3: map the 500 original DGI null GWAS (hg19 bundle, top 500,000 variants each, columns SNP/P) to the GRCh38
EUR-503 panel IDs (user decision 2026-11-14: build backgrounds from both the original and the new EUR-503 null GWAS).

Mapping, per DGI variant ID:
  1. rsID present in the GRCh38 panel bim                              -> that panel variant
  2. otherwise: hg19 position from the original panel bim (noduplicates) -> UCSC hg19ToHg38 liftover (pyliftover)
     -> the panel variant at that GRCh38 chr:pos (positions are unique in the panel)
  3. otherwise: unmapped (counted)
Kept only if the panel variant is in the MAF>=0.01 QC set (the data set the DGI backgrounds are used with) and was not
already taken by another DGI variant in the same file (first = smallest P wins).
Output: <E>/data_hg38/maf0.01/null_gwas_dgi/dgi_1kg_grch38_null_{i}.tab.gz (SNP, P; original P values, sorted by P)
Mapping table: <E>/work/dgi_map/dgi_id_to_grch38.tsv.gz; summary: logs/p3_dgi_null_map.md
Usage: python -P -E scripts/p3_dgi_null_map.py <project_root> <E_root>
"""
import gzip, os, sys, time
import numpy as np, pandas as pd
from pyliftover import LiftOver

root, E = sys.argv[1], sys.argv[2]
NULLD = os.path.join(root, "original", "bundle", "DEPICT", "data", "backgrounds", "null_gwas")   # read only
BIM19 = os.path.join(root, "data_hg19", "genotype_data_plink",
                     "CEU_GBR_TSI_unrelated.phase1_release_v3.20101123.snps_indels_svs.genotypes_noduplicates.bim")
BIM38 = os.path.join(E, "data_hg38", "genotypes", "EUR503_1kG30x_GRCh38.bim")
QC = os.path.join(E, "data_hg38", "maf0.01", "qc_variants.snplist")
CHAIN = os.path.join(root, "downloads", "chain", "hg19ToHg38.over.chain.gz")
OUT = os.path.join(E, "data_hg38", "maf0.01", "null_gwas_dgi"); os.makedirs(OUT, exist_ok=True)
MAPD = os.path.join(E, "work", "dgi_map"); os.makedirs(MAPD, exist_ok=True)

t0 = time.time()
ids = set()
for i in range(1, 501):
    ids.update(pd.read_csv(os.path.join(NULLD, f"dgi_1kg_hg19_null_{i}.tab.gz"), sep="\t", usecols=["SNP"], dtype=str).SNP)
print(f"distinct DGI variant IDs over 500 files: {len(ids)} ({time.time()-t0:.0f}s)", flush=True)

b38 = pd.read_csv(BIM38, sep="\t", header=None, usecols=[0, 1, 3], names=["chr", "id", "pos"], dtype={"chr": np.int8, "id": str, "pos": np.int64})
qc = pd.read_csv(QC, header=None, dtype=str).iloc[:, 0]
b38 = b38[b38.id.isin(qc)]; del qc
rs38 = set(b38.id[b38.id.str.startswith("rs")])
pos38 = dict(zip(zip(b38.chr.astype(int), b38.pos), b38.id))
b19 = pd.read_csv(BIM19, sep="\t", header=None, usecols=[0, 1, 3], names=["chr", "id", "pos"], dtype={"chr": str, "id": str, "pos": np.int64})
b19 = b19[b19.id.isin(ids)].drop_duplicates("id").set_index("id")
lo = LiftOver(CHAIN)

how = {}; mapped = {}
for v in ids:
    if v in rs38:
        mapped[v] = v; how[v] = "rsid"; continue
    if v in b19.index:
        c, p = b19.at[v, "chr"], int(b19.at[v, "pos"])
        r = lo.convert_coordinate(f"chr{c}", p - 1)
        if r and len(r) == 1 and r[0][0] == f"chr{c}":
            k = (int(c), r[0][1] + 1)
            if k in pos38:
                mapped[v] = pos38[k]; how[v] = "liftover"; continue
            how[v] = "lifted_not_in_qc_panel"; continue
        how[v] = "liftover_failed"; continue
    how[v] = "no_rsid_match_no_hg19_pos"
pd.DataFrame({"dgi_id": list(how), "how": list(how.values()), "grch38_id": [mapped.get(v, "") for v in how]}).to_csv(
    os.path.join(MAPD, "dgi_id_to_grch38.tsv.gz"), sep="\t", index=False, compression="gzip")
cnt = pd.Series(how).value_counts()
print(cnt.to_string(), flush=True)

stats = []
for i in range(1, 501):
    d = pd.read_csv(os.path.join(NULLD, f"dgi_1kg_hg19_null_{i}.tab.gz"), sep="\t", dtype={"SNP": str})
    d = d.sort_values("P", kind="stable")
    d["SNP38"] = d.SNP.map(mapped)
    o = d.dropna(subset=["SNP38"]).drop_duplicates("SNP38")
    o[["SNP38", "P"]].rename(columns={"SNP38": "SNP"}).to_csv(os.path.join(OUT, f"dgi_1kg_grch38_null_{i}.tab.gz.tmp"), sep="\t",
                                                              index=False, compression="gzip", lineterminator="\n")
    os.replace(os.path.join(OUT, f"dgi_1kg_grch38_null_{i}.tab.gz.tmp"), os.path.join(OUT, f"dgi_1kg_grch38_null_{i}.tab.gz"))
    top = d[d.P <= 5e-4]
    stats.append((i, len(d), len(o), len(top), int(top.SNP38.notna().sum())))
s = pd.DataFrame(stats, columns=["null", "n_in", "n_out", "n_p5e4_in", "n_p5e4_mapped"])
with open(os.path.join(root, "logs", "p3_dgi_null_map.md"), "w", newline="\n") as f:
    f.write("# DGI null GWAS mapped to GRCh38 (scripts/p3_dgi_null_map.py)\n\n")
    f.write(f"Distinct DGI IDs: {len(ids)}\n\n| route | n | % |\n|---|---|---|\n")
    for k, v in cnt.items():
        f.write(f"| {k} | {v} | {100*v/len(ids):.2f} |\n")
    f.write(f"\nPer file (500): median kept {s.n_out.median():.0f} of {s.n_in.median():.0f} "
            f"({100*(s.n_out/s.n_in).median():.2f}%); variants with P<=5e-4 mapped: median "
            f"{100*(s.n_p5e4_mapped/s.n_p5e4_in).median():.2f}% (min {100*(s.n_p5e4_mapped/s.n_p5e4_in).min():.2f}%)\n")
print(f"done in {time.time()-t0:.0f}s", flush=True)
