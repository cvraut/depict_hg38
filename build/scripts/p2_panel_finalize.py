"""Phase 2: finalize the GRCh38 EUR-503 LD reference panel and the per-MAF QC variant lists.

Per chromosome (input <E>/work/panel_import/chr{c}_eur503.{pgen,pvar,psam}, <E>/work/rsid/chr{c}_rsid.tsv):
 1. allele frequencies in EUR-503 (plink2 --freq)
 2. one record per position (DEPICT maps GWAS chr:pos -> panel ID, so positions must be unique; the original
    'noduplicates' panel and the SNPsnap collection were likewise unique by chr:pos). Rule: keep the record with the
    highest EUR-503 MAF; ties -> SNV before indel/SV, then shorter alleles, then file order. Dropped records listed in
    <E>/work/panel_final/chr{c}_dropped_same_position.tsv.
 3. variant ID = dbSNP b157 rsID if that rsID maps to exactly one retained panel record genome-wide, otherwise
    '<chr>:<pos>:<ref>:<alt>' (alleles longer than 10 bp abbreviated as <first5>~<len> plus a 6-char md5 of ref|alt).
Memory: per-chromosome rsID maps; genome-wide rsID multiplicity via a numpy int64 array (not a 22M-key dict).
Then merge chr1-22 into one PLINK 1 binary fileset (DEPICT / PLINK 1.9 clumping input):
    <E>/data_hg38/genotypes/EUR503_1kG30x_GRCh38.{bed,bim,fam}
and write QC variant lists (EUR-503: --geno 0.1 --hwe 1e-6 --maf X; SNPsnap recipe) for X in 0.01, 0.001, 0.0001:
    <E>/data_hg38/maf{X}/qc_variants.snplist
Usage: python -P -E scripts/p2_panel_finalize.py <project_root> <E_root>
"""
import hashlib, os, subprocess, sys
from collections import Counter
import numpy as np

root, E = sys.argv[1], sys.argv[2]
PL2 = os.path.join(root, "tools", "plink2", "plink2.exe")
imp = os.path.join(E, "work", "panel_import"); rsd = os.path.join(E, "work", "rsid")
fin = os.path.join(E, "work", "panel_final"); os.makedirs(fin, exist_ok=True)
gdir = os.path.join(E, "data_hg38", "genotypes"); os.makedirs(gdir, exist_ok=True)
log = open(os.path.join(root, "logs", "p2_panel_finalize.log"), "a", newline="\n")


def say(*a):
    s = " ".join(map(str, a)); print(s, flush=True); log.write(s + "\n"); log.flush()


def free_mb():
    out = subprocess.run(["powershell.exe", "-NoProfile", "-Command",
                          "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1KB)"], capture_output=True, text=True).stdout
    return int("".join(ch for ch in out if ch.isdigit()) or 2000)


def plink2(args):
    mem = max(1500, min(4000, free_mb() - 1500))
    r = subprocess.run([PL2] + args + ["--memory", str(mem), "--threads", "4"], capture_output=True, text=True)
    if r.returncode != 0:
        say("PLINK2 FAILED:", " ".join(args), r.stdout[-2000:], r.stderr[-2000:]); sys.exit(1)


def short(a):
    return a if len(a) <= 10 else f"{a[:5]}~{len(a)}"


def rs_map(c):
    m = {}
    with open(os.path.join(rsd, f"chr{c}_rsid.tsv")) as f:
        for line in f:
            vid, rs = line.rstrip("\n").split("\t"); m[vid] = rs
    return m


stats = Counter(); kept_rs = []
# ---- pass 1: frequencies, one record per position
for c in range(1, 23):
    pre = os.path.join(imp, f"chr{c}_eur503")
    if not os.path.exists(os.path.join(fin, f"chr{c}.afreq")):
        plink2(["--pfile", pre, "--freq", "cols=chrom,pos,ref,alt,altfreq", "--out", os.path.join(fin, f"chr{c}")])
    recs = []
    with open(os.path.join(fin, f"chr{c}.afreq")) as f:
        next(f)
        for i, line in enumerate(f):
            ch, pos, vid, ref, alt, af = line.rstrip("\n").split("\t")
            af = float(af); recs.append((int(pos), vid, ref, alt, min(af, 1 - af), i))
    bypos = {}
    for r in recs:
        bypos.setdefault(r[0], []).append(r)
    keep, drop = [], []
    for pos, rs in bypos.items():
        if len(rs) == 1:
            keep.append(rs[0]); continue
        rs.sort(key=lambda r: (-r[4], 0 if (len(r[2]) == 1 and len(r[3]) == 1) else 1, len(r[2]) + len(r[3]), r[5]))
        keep.append(rs[0]); drop.extend(rs[1:])
    keep.sort(key=lambda r: r[5])
    rsm = rs_map(c)
    with open(os.path.join(fin, f"chr{c}.kept.tsv"), "w", newline="\n") as o:
        for r in keep:
            o.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.6f}\t{rsm.get(r[1], '')}\n")
    kept_rs.append(np.array([int(rsm[r[1]][2:]) for r in keep if r[1] in rsm], dtype=np.int64))
    with open(os.path.join(fin, f"chr{c}_dropped_same_position.tsv"), "w", newline="\n") as o:
        for r in drop:
            o.write(f"{c}\t{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.6f}\n")
    npos = sum(1 for v in bypos.values() if len(v) > 1)
    stats["records"] += len(recs); stats["dup_positions"] += npos; stats["dropped_same_pos"] += len(drop); stats["kept"] += len(keep)
    say(f"chr{c}: records {len(recs)}, positions with >1 record {npos}, dropped {len(drop)}, kept {len(keep)}")
    del recs, bypos, keep, drop, rsm

allrs = np.concatenate(kept_rs); u, cnt = np.unique(allrs, return_counts=True)
dup_rs = {f"rs{x}" for x in u[cnt > 1]}; del allrs, u, cnt, kept_rs
say(f"rsIDs on >1 retained record genome-wide (these get chr:pos:ref:alt IDs): {len(dup_rs)}")

# ---- pass 2: IDs, extract, per-chr final pgen
for c in range(1, 23):
    pre = os.path.join(imp, f"chr{c}_eur503")
    newid = {}; used = set()
    with open(os.path.join(fin, f"chr{c}.kept.tsv")) as f:
        for line in f:
            pos, vid, ref, alt, maf, rs = line.rstrip("\n").split("\t")
            if rs and rs not in dup_rs:
                nid = rs; stats["id_rs"] += 1
            else:
                nid = f"{c}:{pos}:{short(ref)}:{short(alt)}"
                if len(ref) > 10 or len(alt) > 10:
                    nid += ":" + hashlib.md5(f"{ref}|{alt}".encode()).hexdigest()[:6]
                stats["id_chrpos_rs_not_unique" if rs else "id_chrpos_no_rs"] += 1
            assert nid not in used, nid
            used.add(nid); newid[vid] = nid
    new_pvar = os.path.join(fin, f"chr{c}_newid.pvar")
    with open(pre + ".pvar") as f, open(new_pvar, "w", newline="\n") as o:
        for line in f:
            if line.startswith("#"):
                o.write(line); continue
            p = line.rstrip("\n").split("\t")
            p[2] = newid.get(p[2], "DROP_" + p[2])
            o.write("\t".join(p) + "\n")
    keep_ids = os.path.join(fin, f"chr{c}.keep_ids")
    with open(keep_ids, "w", newline="\n") as o:
        for v in newid.values():
            o.write(v + "\n")
    plink2(["--pgen", pre + ".pgen", "--pvar", new_pvar, "--psam", pre + ".psam", "--extract", keep_ids,
            "--make-pgen", "pvar-cols=", "--out", os.path.join(fin, f"chr{c}_final")])
    os.remove(new_pvar)
    say(f"chr{c}: final {len(newid)}")

with open(os.path.join(fin, "merge_list.txt"), "w", newline="\n") as o:
    for c in range(1, 23):
        o.write(os.path.join(fin, f"chr{c}_final") + "\n")
out = os.path.join(gdir, "EUR503_1kG30x_GRCh38")
plink2(["--pmerge-list", os.path.join(fin, "merge_list.txt"), "pfile", "--make-bed", "--out", out])
for thr in ("0.01", "0.001", "0.0001"):
    d = os.path.join(E, "data_hg38", f"maf{thr}"); os.makedirs(d, exist_ok=True)
    plink2(["--bfile", out, "--geno", "0.1", "--hwe", "1e-6", "--maf", thr, "--write-snplist", "--out", os.path.join(d, "qc_variants")])
    n = sum(1 for _ in open(os.path.join(d, "qc_variants.snplist")))
    stats[f"qc_maf{thr}"] = n; say(f"QC MAF>={thr}: {n} variants")
say("STATS", dict(stats))
