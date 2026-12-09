"""Phase 2: GRCh38 DEPICT gene annotation from Ensembl release 76 (pinned).

Input : data_hg19/mapping_and_annotation_files/GPL570ProbeENSGInfo+HGNC_reformatted.txt (hg19, 19,987 genes)
        downloads/ensembl/genes_GRCh38_r76.tsv (gene records of Homo_sapiens.GRCh38.76.gtf.gz,
        MD5 ca58b4509acda9f50774730c5848f8fc, written by scripts/p1_ensembl_retention.py)
Output: <E>/data_hg38/common/mapping_and_annotation_files/GPL570ProbeENSGInfo+HGNC_reformatted_GRCh38_ens76.txt
        logs/p2_gene_annotation.md, logs/p2_genes_lost_ens76.tsv
Rules : same 7 columns and IDs; chr/start/end/strand from Ensembl 76 (X->23, Y->24); biotype + HGNC copied from the hg19
        file; genes absent from Ensembl 76 or not on chr1-22/X/Y are dropped (no liftover fallback, per user decision);
        sorted by (chr, midpoint) like the original.
Usage : python -P -E scripts/p2_gene_annotation.py <project_root> <E_root>
"""
import os, sys
from scipy.stats import spearmanr

root, E = sys.argv[1], sys.argv[2]
src = os.path.join(root, "data_hg19", "mapping_and_annotation_files", "GPL570ProbeENSGInfo+HGNC_reformatted.txt")
lines = open(src).read().splitlines()
hdr = lines[0]; old = {l.split("\t")[0]: l.split("\t") for l in lines[1:]}
ens = {}
for l in open(os.path.join(root, "downloads", "ensembl", "genes_GRCh38_r76.tsv")).read().splitlines()[1:]:
    g, c, s, e, st, bt, nm = l.split("\t"); ens[g] = (c, int(s), int(e), st, bt, nm)
code = {**{str(i): str(i) for i in range(1, 23)}, "X": "23", "Y": "24"}

new, lost = [], []
for g, p in old.items():
    if g not in ens:
        lost.append((g, p[5], p[6], p[2], p[3], p[4], "absent from Ensembl 76")); continue
    c, s, e, st, bt, nm = ens[g]
    if c not in code:
        lost.append((g, p[5], p[6], p[2], p[3], p[4], f"on non-primary sequence {c} in Ensembl 76")); continue
    new.append([g, st, str(s), str(e), p[4], p[5], code[c]])
new.sort(key=lambda r: (int(r[6]), (int(r[2]) + int(r[3])) / 2))

out_dir = os.path.join(E, "data_hg38", "common", "mapping_and_annotation_files"); os.makedirs(out_dir, exist_ok=True)
out = os.path.join(out_dir, "GPL570ProbeENSGInfo+HGNC_reformatted_GRCh38_ens76.txt")
with open(out, "w", newline="\n") as f:
    f.write(hdr + "\n")
    for r in new:
        f.write("\t".join(r) + "\n")
with open(os.path.join(root, "logs", "p2_genes_lost_ens76.tsv"), "w", newline="\n") as f:
    f.write("ensembl_id\tHGNC\thg19_chr\thg19_start\thg19_end\tbiotype\treason\n")
    for r in lost:
        f.write("\t".join(r) + "\n")

# ---- sanity metrics
shared = [r[0] for r in new]
same_coord = sum(1 for r in new if (old[r[0]][2], old[r[0]][3]) == (r[2], r[3]))
chr_change = sum(1 for r in new if old[r[0]][6] != r[6])
strand_change = sum(1 for r in new if old[r[0]][1] != r[1])
len_old = [int(old[g][3]) - int(old[g][2]) for g in shared]; len_new = [int(r[3]) - int(r[2]) for r in new]
len_same = sum(1 for a, b in zip(len_old, len_new) if a == b)
len_rho = spearmanr(len_old, len_new).correlation
# order preservation per chromosome: Spearman of hg19 midpoint vs hg38 midpoint rank, and fraction of adjacent pairs kept
rows = ["| chr | genes hg19 | genes hg38 | coords differ | order Spearman rho | adjacent hg38 pairs in same hg19 order |", "|---|---|---|---|---|---|"]
min_rho = 1.0
for c in [str(i) for i in range(1, 25)]:
    sub = [r for r in new if r[6] == c]
    if len(sub) < 3:
        continue
    m19 = [(int(old[r[0]][2]) + int(old[r[0]][3])) / 2 for r in sub]; m38 = [(int(r[2]) + int(r[3])) / 2 for r in sub]
    rho = spearmanr(m19, m38).correlation; min_rho = min(min_rho, rho) if int(c) <= 22 else min_rho
    adj = sum(1 for i in range(len(m19) - 1) if m19[i] <= m19[i + 1]) / (len(m19) - 1)
    diff = sum(1 for r in sub if (old[r[0]][2], old[r[0]][3]) != (r[2], r[3]))
    n19 = sum(1 for p in old.values() if p[6] == c)
    rows.append(f"| {c} | {n19} | {len(sub)} | {diff} ({100*diff/len(sub):.1f}%) | {rho:.5f} | {100*adj:.2f}% |")

lostc = {}
for r in lost:
    lostc[r[5]] = lostc.get(r[5], 0) + 1
rep = ["# Phase 2: GRCh38 gene annotation (Ensembl 76)", "",
       f"Output: `{out}`", "",
       "| metric | value |", "|---|---|",
       f"| genes in hg19 DEPICT annotation | {len(old)} |",
       f"| genes in GRCh38 annotation | {len(new)} |",
       f"| genes lost | {len(lost)} (list: logs/p2_genes_lost_ens76.tsv) |",
       f"| lost by reason | {', '.join(f'{k}: {v}' for k,v in {x[6]:sum(1 for y in lost if y[6]==x[6]) for x in lost}.items())} |",
       f"| lost by hg19 biotype (top) | {', '.join(f'{k}: {v}' for k,v in sorted(lostc.items(), key=lambda kv:-kv[1])[:6])} |",
       f"| shared genes with identical start+end in both builds | {same_coord} ({100*same_coord/len(new):.2f}%) |",
       f"| shared genes changing chromosome | {chr_change} |",
       f"| shared genes changing strand | {strand_change} |",
       f"| gene length identical hg19 vs hg38 | {len_same} ({100*len_same/len(new):.1f}%); Spearman rho of lengths {len_rho:.4f} |",
       f"| minimum autosomal order Spearman rho | {min_rho:.5f} |", "",
       "Per chromosome:", ""] + rows
open(os.path.join(root, "logs", "p2_gene_annotation.md"), "w", newline="\n").write("\n".join(rep) + "\n")
print("\n".join(rep))
