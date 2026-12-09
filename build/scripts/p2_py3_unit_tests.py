"""Unit-level tests of the Python 3 DEPICT library (input parser, background generation, guards).

Usage:  python -P -E scripts/p2_py3_unit_tests.py
Works in work/py3_tests/unit (removed at the end). Uses the hg19 example panel (1692 SNPs) and
synthetic "null GWAS" made from the LDL example, so it runs in seconds. Prints PASS/FAIL per check;
exit status 1 if any check fails.
"""
import filecmp
import glob
import gzip
import os
import shutil
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "depict" / "src" / "python"))
import depict_library as L  # noqa: E402

W = ROOT / "work" / "py3_tests" / "unit"
GENO = str(ROOT / "data_hg19/genotype_data_plink/CEU_GBR_TSI_unrelated.phase1_release_v3.20101123.snps_indels_svs.genotypes_ldl_teslovich_nature2010")
BASE_TAB = ROOT / "baseline/hg19_example/ldl_teslovich_nature2010_depict.tab"
GWAS = ROOT / "depict/example/ldl_teslovich_nature2010.txt.gz"
PLINK = str(ROOT / "tools/plink1.9/plink.exe")
results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  [{detail}]" if detail else ""))


def main():
    if W.exists():
        shutil.rmtree(W)
    W.mkdir(parents=True)

    # ---- input parser
    lines = gzip.open(GWAS, "rt").read().splitlines()
    out = [lines[0]]
    for i, l in enumerate(lines[1:]):
        f = l.split("\t")
        f[1] = ("chr" if i % 3 == 0 else "Chr" if i % 3 == 1 else "") + f[1]
        out.append("\t".join(f))
    bad = ["rsX\tX\t1000\t1e-9", "rsX2\tchrX\t1001\t1e-9", "rs23\t23\t1002\t1e-9", "rsY\tY\t5\t1e-9", "rsMT\tchrMT\t5\t0.1",
           "rsBad\tfoo\t5\t0.1", "rsBadPos\t1\tabc\t0.1", "rsNA\t1\t12345\tNA", "rsEmpty\t2\t12345\t", "rsShort\t3"]
    out[5:5] = bad
    with gzip.open(W / "gwas.txt.gz", "wt") as fh:
        fh.write("\n".join(out) + "\n")
    log = L.write_plink_input(str(W), str(W / "gwas.txt.gz"), "t", None, "P", "Chr", "Pos", "tab", GENO, 5e-8)
    check("parser: chr/Chr-prefixed input + 10 bad rows gives _depict.tab identical to py27 baseline",
          filecmp.cmp(W / "t_depict.tab", BASE_TAB, shallow=False))
    counts = {k.split(":")[1].strip(): int(k.split()[1]) for k in log if k.startswith("Skipped")}
    check("parser: skipped rows counted and logged", counts == {"non-autosomal chromosome (X, Y, XY, MT, >22)": 5,
          "unparseable chromosome or position": 2, "non-numeric P value": 1, "too few columns": 2}, str(counts))
    with gzip.open(W / "gwas_m.txt.gz", "wt") as fh:
        fh.write("M\tP\n" + "\n".join("chr%s:%s\t%s" % tuple(l.split("\t")[1:4]) for l in lines[1:]) + "\n")
    L.write_plink_input(str(W), str(W / "gwas_m.txt.gz"), "m", "M", "P", None, None, "tab", GENO, 5e-8)
    check("parser: marker column 'chrN:pos' gives identical _depict.tab", filecmp.cmp(W / "m_depict.tab", BASE_TAB, shallow=False))
    pc = {s: L.parse_chromosome(s) for s in ["1", "chr22", "CHRX", "x", "23", "Y", "chrM", "MT", "XY", "foo", "chr"]}
    check("parse_chromosome", pc == {"1": 1, "chr22": 22, "CHRX": 23, "x": 23, "23": 23, "Y": 24, "chrM": 26, "MT": 26,
                                     "XY": 25, "foo": None, "chr": None}, str(pc))

    # ---- sex-chromosome filter (fixed logic)
    df = pd.DataFrame({"chr": [1, 22, 23, 24], "locus_start": [1] * 4, "locus_end": [2] * 4}, index=["a", "b", "c", "d"])
    idx, d = L.record_sex_chr_snps(df, {})
    check("record_sex_chr_snps flags only chr not in 1..22", list(idx) == [False, False, True, True], str(d))
    idx, d = L.record_sex_chr_snps(df.astype({"chr": str}), {})
    check("record_sex_chr_snps works with chr as str", list(idx) == [False, False, True, True])

    # ---- PLINK version check
    check("PLINK 1.9 version parsed", L.check_plink_version(PLINK).startswith("PLINK v1.9"), L.check_plink_version(PLINK))

    # ---- background generation (original per-run algorithm) on synthetic null GWAS
    g = pd.read_csv(GWAS, sep="\t").sort_values("P")
    (W / "null").mkdir()
    g[["SNP", "P"]].to_csv(W / "null/n_1.tab.gz", sep="\t", index=False)   # >= 45 loci at 5e-4
    g2 = g[["SNP", "P"]].copy()
    g2.iloc[150:, 1] = 0.002                                                # few loci at 5e-4 -> one x5 relaxation
    g2.to_csv(W / "null/n_2.tab.gz", sep="\t", index=False)
    coll = pd.read_csv(ROOT / "data_hg19/collections/ld0.5_collection_1000genomespilot_depict_150429.txt.gz", index_col=0, sep="\t", compression="gzip")
    gb = pd.read_csv(ROOT / "data_hg19/mapping_and_annotation_files/GPL570ProbeENSGInfo+HGNC_reformatted.txt", sep="\t", index_col=0, usecols=[0, 2, 3])
    kw = dict(collection=coll, gene_bounds={a: (b, c) for a, b, c in zip(gb.index, gb.ensembl_bp_start, gb.ensembl_bp_end)},
              mhc_start=25000000, mhc_end=35000000, plink_executable=PLINK, genotype_data_plink_prefix=GENO,
              plink_clumping_distance=500, plink_clumping_r2=0.1, background_plink_clumping_pvalue=0.0005,
              plink_clumping_snp_column_header="SNP", plink_clumping_pvalue_column_header="P")
    d = L.ensure_background_loci(45, str(W / "bg"), "suffix", 2, 1.0, str(W / "null/n"), "x", kw)
    perms = sorted(glob.glob(os.path.join(d, "permutation*.txt.gz")))
    ok = len(perms) == 2
    for f in perms:
        t = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)
        ok &= len(t) == 45 and t.gwas_pvalue.astype(float).is_monotonic_increasing
        ok &= all(t[c].str.fullmatch(r"\d+").all() for c in ["chr", "locus_start", "locus_end"])
        ok &= t.gwas_pvalue.str.fullmatch(r"[ ]*\d\.\d\de[-+]\d+").all() and (t.gwas_pvalue.str.len() >= 10).all()
    check("background: 2 permutation files, 45 rows, sorted by p, int coords, %10.2e p", bool(ok))
    p1 = [l.split()[1] for l in open(os.path.join(d, "2.log")) if l.strip().startswith("--clump-p1")]
    check("background: relaxation x5 used for run 2 (last --clump-p1 = 0.0025)", p1 == ["0.0025"], str(p1))
    check("background: complete dir passes check (count permutation*.txt.gz only)",
          L.check_background_loci(d, 2, 1.0, "x") == 2)
    open(os.path.join(d, "junk.gz"), "wb").close()
    check("background: other *.gz files not counted", L.count_background_files(d) == 2)

    # ---- guards
    try:
        L.ensure_background_loci(5000, str(W / "bg"), "suffix", 1, 1.0, str(W / "null/n"), "x", kw)
        check("background: unreachable N stops with clear error", False)
    except L.DepictError as e:
        check("background: unreachable N stops with clear error (no infinite loop)", "cannot build 5000" in str(e), str(e)[:120])
    try:
        L.ensure_background_loci(7, str(W / "bg2"), "suffix", 10, 0.9, str(W / "missing/n"), "x", kw)
        check("background: missing null GWAS -> error", False)
    except L.DepictError as e:
        check("background: missing null GWAS -> error, no directory created", not (W / "bg2").exists(), str(e)[:120])

    shutil.rmtree(W)
    print(f"\n{sum(results)}/{len(results)} checks passed")
    sys.exit(0 if all(results) else 1)


if __name__ == "__main__":
    main()
