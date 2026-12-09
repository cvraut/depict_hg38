"""Phase 3: DEPICT/SNPsnap-style LD collection file on GRCh38 (EUR-503 30x panel), one MAF data set at a time.

Recipe (logs/p1_method_reconstruction.md section A/D1):
  variants   = <E>/data_hg38/maf{X}/qc_variants.snplist (EUR-503, --geno 0.1 --hwe 1e-6 --maf X; one per chr:pos)
  LD         = plink1.9 --r2 --ld-window-kb 1000 --ld-window 99999 --ld-window-r2 0.5 (genotype r^2, QC set only)
  bounds     = locus_start/end = min/max position over the SNP itself and all partners with r^2 >= 0.5
  genes      = DEPICT genes (GRCh38 Ensembl 76 annotation) by the SNPsnap strict-overlap rule:
               start strictly inside, or end strictly inside, or gene strictly spans the locus
  nearest    = nearest TSS among DEPICT genes (+ strand: start, - strand: end); first in annotation order on ties
Output: <E>/data_hg38/maf{X}/ld0.5_collection_EUR503_1kG30x_GRCh38_maf{X}.txt.gz (same 8 columns, chr:pos index).
Per-chromosome parts are cached in <E>/work/collection/maf{X}/chr{c}.tsv.gz (re-run safe). The PLINK .ld text goes
to SSD scratch (work/ld_tmp on C:) and is deleted after streaming. One chromosome at a time (memory, single E: writer).
Usage: python -P -E scripts/p3_collection.py <project_root> <E_root> <maf> [chr ...]
"""
import gzip, os, shutil, subprocess, sys, time
import numpy as np, pandas as pd

root, E, maf = sys.argv[1], sys.argv[2], sys.argv[3]
chroms = [int(c) for c in sys.argv[4:]] or list(range(1, 23))
PL1 = os.path.join(root, "tools", "plink1.9", "plink.exe")
BED = os.path.join(E, "data_hg38", "genotypes", "EUR503_1kG30x_GRCh38")
SNPL = os.path.join(E, "data_hg38", f"maf{maf}", "qc_variants.snplist")
ANN = os.path.join(E, "data_hg38", "common", "mapping_and_annotation_files", "GPL570ProbeENSGInfo+HGNC_reformatted_GRCh38_ens76.txt")
PART = os.path.join(E, "work", "collection", f"maf{maf}"); os.makedirs(PART, exist_ok=True)
TMP = os.path.join(root, "work", "ld_tmp"); os.makedirs(TMP, exist_ok=True)
OUT = os.path.join(E, "data_hg38", f"maf{maf}", f"ld0.5_collection_EUR503_1kG30x_GRCh38_maf{maf}.txt.gz")
LOG = open(os.path.join(root, "logs", f"p3_collection_maf{maf}.log"), "a", newline="\n")


def say(*a):
    s = time.strftime("%Y-%m-%d %H:%M:%S ") + " ".join(map(str, a)); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()


def free_mb():
    out = subprocess.run(["powershell.exe", "-NoProfile", "-Command",
                          "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1KB)"], capture_output=True, text=True).stdout
    return int("".join(ch for ch in out if ch.isdigit()) or 2000)


ann = pd.read_csv(ANN, sep="\t", dtype=str)
ann.columns = ["id", "strand", "s", "e", "bt", "hgnc", "chr"]
ann["s"] = ann.s.astype(np.int64); ann["e"] = ann.e.astype(np.int64)
ann["tss"] = np.where(ann.strand.astype(int) == 1, ann.s, ann.e)
bim = pd.read_csv(BED + ".bim", sep="\t", header=None, usecols=[0, 1, 3], names=["chr", "id", "pos"],
                  dtype={"chr": np.int8, "id": str, "pos": np.int64}, engine="c")
bim = bim[bim.chr.isin(chroms)]
# QC membership as a boolean column; the snplist itself is freed right away (memory: 23M IDs at MAF 0.0001)
_ql = pd.read_csv(SNPL, header=None, dtype=str).iloc[:, 0]
bim["qc"] = bim.id.isin(_ql); del _ql

for c in chroms:
    part = os.path.join(PART, f"chr{c}.tsv.gz")
    if os.path.exists(part):
        say(f"chr{c}: cached"); continue
    t0 = time.time()
    # variants of this chromosome in the QC set, from the bim (positions unique per chr by construction)
    v = bim[(bim.chr == c) & bim.qc].sort_values("pos").reset_index(drop=True)
    pos = v.pos.values; n = len(pos)
    assert np.all(np.diff(pos) > 0), "positions not unique"
    ext = os.path.join(TMP, f"maf{maf}_chr{c}.extract")
    v.id.to_csv(ext, index=False, header=False, lineterminator="\n")
    mem = max(2000, min(8000, free_mb() - 2000))
    pre = os.path.join(TMP, f"maf{maf}_chr{c}")
    r = subprocess.run([PL1, "--bfile", BED, "--chr", str(c), "--extract", ext, "--r2", "gz", "--ld-window-kb", "1000",
                        "--ld-window", "99999", "--ld-window-r2", "0.5", "--memory", str(mem), "--threads", "8",
                        "--out", pre], capture_output=True, text=True)
    if r.returncode != 0:
        say(f"chr{c}: PLINK FAILED rc={r.returncode}", r.stdout[-1500:]); sys.exit(1)
    t1 = time.time()
    lo = pos.copy(); hi = pos.copy(); npairs = 0
    for ch in pd.read_csv(pre + ".ld.gz", sep=r"\s+", usecols=["BP_A", "BP_B"], dtype=np.int64, chunksize=20_000_000, engine="c"):
        a = np.searchsorted(pos, ch.BP_A.values); b = np.searchsorted(pos, ch.BP_B.values)
        assert np.all(pos[a] == ch.BP_A.values) and np.all(pos[b] == ch.BP_B.values)
        np.minimum.at(lo, a, ch.BP_B.values); np.maximum.at(hi, a, ch.BP_B.values)
        np.minimum.at(lo, b, ch.BP_A.values); np.maximum.at(hi, b, ch.BP_A.values)
        npairs += len(ch)
    ldsize = os.path.getsize(pre + ".ld.gz")
    t2 = time.time()
    A = ann[ann.chr == str(c)]; S = A.s.values; Eg = A.e.values; ids = A.id.values; T = A.tss.values
    near, inl = [], []
    for p, u, d in zip(pos, lo, hi):
        near.append(ids[np.argmin(np.abs(T - p))] if len(T) else "")
        m = ((S > u) & (S < d)) | ((Eg > u) & (Eg < d)) | ((S < u) & (Eg > d))
        inl.append(";".join(ids[m]))
    key = [f"{c}:{p}" for p in pos]
    out = pd.DataFrame({"snpID": key, "snp_id": key, "chr": c, "pos": pos, "locus_start": lo, "locus_end": hi,
                        "nearest_gene": near, "genes_in_locus": inl})
    out.to_csv(part + ".tmp", sep="\t", index=False, compression="gzip", lineterminator="\n")
    os.replace(part + ".tmp", part)
    for f in os.listdir(TMP):
        if f.startswith(f"maf{maf}_chr{c}."):
            os.remove(os.path.join(TMP, f))
    w = hi - lo
    say(f"chr{c}: variants {n}, LD pairs {npairs}, ld.gz {ldsize/1e9:.2f} GB, plink {t1-t0:.0f}s, stream {t2-t1:.0f}s, "
        f"genes {time.time()-t2:.0f}s, total {time.time()-t0:.0f}s; single-point loci {np.mean(w == 0):.3f}, "
        f"median width {np.median(w):.0f}, empty genes_in_locus {np.mean([x == '' for x in inl]):.3f}")

if all(os.path.exists(os.path.join(PART, f"chr{c}.tsv.gz")) for c in range(1, 23)):
    with gzip.open(OUT + ".tmp", "wt", newline="\n") as o:
        for c in range(1, 23):
            with gzip.open(os.path.join(PART, f"chr{c}.tsv.gz"), "rt") as f:
                if c > 1:
                    next(f)
                shutil.copyfileobj(f, o)
    os.replace(OUT + ".tmp", OUT)
    say("wrote", OUT)
