"""Compare two DEPICT result sets (loci, gene prioritization, gene sets, tissues).

Usage:
  python -I scripts/compare_depict_outputs.py <dirA> <labelA> <dirB> <labelB> <out.md> [--name-a A] [--name-b B]

Loci are matched by gene content (a locus pair matches if they share >=1 gene from
genes_in_locus or nearest_gene), so the comparison works across genome builds.
Writes a markdown report and prints a one-line JSON summary on stdout.
"""
import argparse, json, os, re, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ap = argparse.ArgumentParser()
ap.add_argument("dirA"); ap.add_argument("labelA"); ap.add_argument("dirB"); ap.add_argument("labelB"); ap.add_argument("out")
ap.add_argument("--name-a", default="A"); ap.add_argument("--name-b", default="B")
a = ap.parse_args()
A, B = a.name_a, a.name_b


def f(d, lab, suf):
    return os.path.join(d, f"{lab}_{suf}.txt")


def fdr_bin(s):
    s = str(s).replace(" ", "")
    m = re.match(r"([<>]=?)?([0-9.eE+-]+)", s)
    return s


def read(d, lab, suf):
    return pd.read_csv(f(d, lab, suf), sep="\t", dtype=str, keep_default_na=False)


summary = {}
lines = [f"# DEPICT output comparison: {A} vs {B}", "",
         f"- {A}: `{f(a.dirA, a.labelA, '*')}`", f"- {B}: `{f(a.dirB, a.labelB, '*')}`", ""]

# ---------- loci
la, lb = read(a.dirA, a.labelA, "loci"), read(a.dirB, a.labelB, "loci")


def genes(r):
    g = set(x for x in r["genes_in_locus"].split(";") if x)
    g |= set(x for x in r["nearest_gene"].split(";") if x)
    return g


ga = [genes(r) for _, r in la.iterrows()]; gb = [genes(r) for _, r in lb.iterrows()]
matchedA = sum(any(x & y for y in gb) for x in ga)
matchedB = sum(any(x & y for x in ga) for y in gb)
snpsA = set(s for v in la["snp_id"] for s in v.split(";")); snpsB = set(s for v in lb["snp_id"] for s in v.split(";"))
allgA = set().union(*ga) if ga else set(); allgB = set().union(*gb) if gb else set()
jac = len(allgA & allgB) / max(1, len(allgA | allgB))
summary.update(loci_A=len(la), loci_B=len(lb), loci_A_matched=matchedA, loci_B_matched=matchedB,
               lead_snp_overlap=len(snpsA & snpsB), locus_gene_jaccard=round(jac, 3))
lines += ["## Loci", "", "| metric | value |", "|---|---|",
          f"| loci in {A} | {len(la)} |", f"| loci in {B} | {len(lb)} |",
          f"| {A} loci sharing >=1 gene with a {B} locus | {matchedA} |",
          f"| {B} loci sharing >=1 gene with a {A} locus | {matchedB} |",
          f"| clumped SNP IDs: {A} / {B} / shared | {len(snpsA)} / {len(snpsB)} / {len(snpsA & snpsB)} |",
          f"| genes in loci: {A} / {B} / Jaccard | {len(allgA)} / {len(allgB)} / {jac:.3f} |", ""]


# ---------- generic ranked table comparison
def cmp(suf, key, pcol, fdrcol, title, topn=(10, 20)):
    da, db = read(a.dirA, a.labelA, suf), read(a.dirB, a.labelB, suf)
    da = da.drop_duplicates(key).set_index(key); db = db.drop_duplicates(key).set_index(key)
    pa = pd.to_numeric(da[pcol], errors="coerce"); pb = pd.to_numeric(db[pcol], errors="coerce")
    shared = pa.index.intersection(pb.index)
    rho = spearmanr(pa[shared], pb[shared]).correlation if len(shared) > 2 else float("nan")
    out = [f"## {title}", "", "| metric | value |", "|---|---|",
           f"| rows {A} / {B} / shared keys | {len(da)} / {len(db)} / {len(shared)} |",
           f"| Spearman rho of nominal P (shared) | {rho:.3f} |",
           f"| NaN-only columns {A} / {B} | {[c for c in da.columns if (da[c]=='').all() or (da[c].str.lower()=='nan').all()]} / {[c for c in db.columns if (db[c]=='').all() or (db[c].str.lower()=='nan').all()]} |"]
    res = {f"{suf}_rows_A": len(da), f"{suf}_rows_B": len(db), f"{suf}_spearman": None if np.isnan(rho) else round(float(rho), 3)}
    for n in topn:
        ta = set(pa.sort_values().index[:n]); tb = set(pb.sort_values().index[:n])
        out.append(f"| top-{n} overlap | {len(ta & tb)}/{n} |"); res[f"{suf}_top{n}_overlap"] = len(ta & tb)
    for cut in ("<0.01", "<0.05", "<0.20"):
        def sig(d):
            s = d[fdrcol].str.replace(" ", "").replace("<=0.01", "<0.01")   # gene prioritization writes "<=0.01"
            order = {"<0.01": ["<0.01"], "<0.05": ["<0.01", "<0.05"], "<0.20": ["<0.01", "<0.05", "<0.20"]}[cut]
            return set(d.index[s.isin(order)])
        sa, sb = sig(da), sig(db)
        out.append(f"| FDR {cut}: {A} / {B} / shared | {len(sa)} / {len(sb)} / {len(sa & sb)} |")
        res[f"{suf}_fdr{cut}_A"] = len(sa); res[f"{suf}_fdr{cut}_B"] = len(sb); res[f"{suf}_fdr{cut}_shared"] = len(sa & sb)
    out += ["", f"Top 10 by nominal P ({A} | {B}):", "", f"| rank | {A} | P | {B} | P |", "|---|---|---|---|---|"]
    sa_, sb_ = pa.sort_values().head(10), pb.sort_values().head(10)
    namecol = {"geneprioritization": "Gene symbol", "genesetenrichment": "Original gene set description", "tissueenrichment": "Name"}[suf]
    for i in range(10):
        ka = sa_.index[i] if i < len(sa_) else ""; kb = sb_.index[i] if i < len(sb_) else ""
        na = da.loc[ka, namecol] if ka else ""; nb = db.loc[kb, namecol] if kb else ""
        out.append(f"| {i+1} | {na} | {sa_.iloc[i] if ka else ''} | {nb} | {sb_.iloc[i] if kb else ''} |")
    out.append("")
    return out, res


for suf, key, pc, fc, t in [
    ("geneprioritization", "Ensembl gene ID", "Nominal P value", "False discovery rate", "Gene prioritization"),
    ("genesetenrichment", "Original gene set ID", "Nominal P value", "False discovery rate", "Gene set enrichment"),
    ("tissueenrichment", "MeSH term", "Nominal P value", "False discovery rate", "Tissue enrichment")]:
    if os.path.exists(f(a.dirA, a.labelA, suf)) and os.path.exists(f(a.dirB, a.labelB, suf)):
        o, r = cmp(suf, key, pc, fc, t); lines += o; summary.update(r)

with open(a.out, "w", newline="\n") as fh:
    fh.write("\n".join(lines) + "\n")
print(json.dumps(summary))
