"""Phase 3: 500 null GWAS on the EUR-503 GRCh38 panel (user decision 2026-11-14: panel samples, every variant that
passes each MAF threshold; no simulated cohort).

Model: phenotype i = 503 draws from N(0,1), numpy default_rng(SEED_BASE + i) in .fam order; additive linear regression
of the phenotype on allele dosage, no covariates (= plink2 --glm allow-no-covars). With no covariates the OLS t-statistic
is t = r*sqrt((n-2)/(1-r^2)) with r = Pearson correlation of dosage and phenotype, p = 2*T_{n-2}(-|t|). Because the
phenotype is Gaussian this test is exact for any allele frequency. Variants with missing calls (if any) use their
non-missing samples, as PLINK does. Validated against plink2 on chr22 (scripts/p3_null_gwas_check.py).

Modes:
  prep <root> <E> <prepdir> [chr]   -> compact variant tables (bed index, ID bytes, MAF-set flags) as .npy, shared by
                                       all workers via mmap; and (full genome only) the phenotype file
                                       <E>/data_hg38/null_gwas_eur503_phenotypes.tsv.gz (FID IID P1..P500)
  run  <root> <E> <prepdir> <outdir> <first> <last>
                                    -> <outdir>/maf{X}/null_gwas/eur503_null_{i}.tab.gz (SNP, P; genome order; every
                                       QC variant of set X) for phenotypes first..last (1-based)
The .bed is read from <root>/work/bed_cache if present (SSD copy), else from E:.
"""
import gzip, os, sys, time
import numpy as np, pandas as pd
from scipy.special import stdtr

mode, root, E = sys.argv[1], sys.argv[2], sys.argv[3]
SEED_BASE = 20261114000
N_PHENO = 500
MAFS = ("0.01", "0.001", "0.0001")
PRE = os.path.join(E, "data_hg38", "genotypes", "EUR503_1kG30x_GRCh38")
BED_SSD = os.path.join(root, "work", "bed_cache", "EUR503_1kG30x_GRCh38.bed")
CHUNK = 200_000
LOG = open(os.path.join(root, "logs", "p3_null_gwas.log"), "a", newline="\n")
fam = pd.read_csv(PRE + ".fam", sep=r"\s+", header=None, usecols=[0, 1], dtype=str)
n = len(fam); nb = (n + 3) // 4


def say(*a):
    s = time.strftime("%Y-%m-%d %H:%M:%S ") + " ".join(map(str, a)); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()


def phenotypes():
    Y = np.empty((n, N_PHENO))
    for i in range(N_PHENO):
        Y[:, i] = np.random.default_rng(SEED_BASE + i + 1).standard_normal(n)
    return Y


if mode == "prep":
    P = sys.argv[4]; only_chr = int(sys.argv[5]) if len(sys.argv) > 5 else None
    os.makedirs(P, exist_ok=True)
    bim = pd.read_csv(PRE + ".bim", sep="\t", header=None, usecols=[0, 1], names=["chr", "id"], dtype={"chr": np.int8, "id": str})
    bim["idx"] = np.arange(len(bim), dtype=np.int64)
    if only_chr is not None:
        bim = bim[bim.chr == only_chr]
    fl = {}
    for m in MAFS:
        s = pd.read_csv(os.path.join(E, "data_hg38", f"maf{m}", "qc_variants.snplist"), header=None, dtype=str).iloc[:, 0]
        fl[m] = bim.id.isin(s).values; del s
    keep = fl["0.01"] | fl["0.001"] | fl["0.0001"]
    bim = bim[keep]
    np.save(os.path.join(P, "idx.npy"), bim.idx.values)
    np.save(os.path.join(P, "chr.npy"), bim.chr.values)
    for m in MAFS:
        np.save(os.path.join(P, f"flag_{m}.npy"), fl[m][keep])
    ids = (bim.id + "\t").values
    lens = np.fromiter((len(x) for x in ids), dtype=np.int64, count=len(ids))
    np.save(os.path.join(P, "idlen.npy"), lens)
    np.save(os.path.join(P, "idcat.npy"), np.frombuffer("".join(ids).encode("ascii"), dtype=np.uint8))
    say(f"prep {P}: {len(bim)} variants; " + ", ".join(f"maf{m} {int(fl[m][keep].sum())}" for m in MAFS))
    ph_file = os.path.join(E, "data_hg38", "null_gwas_eur503_phenotypes.tsv.gz")
    if only_chr is None and not os.path.exists(ph_file):
        df = pd.concat([fam.set_axis(["FID", "IID"], axis=1),
                        pd.DataFrame(phenotypes(), columns=[f"P{i+1}" for i in range(N_PHENO)])], axis=1)
        df.to_csv(ph_file + ".tmp", sep="\t", index=False, compression="gzip", float_format="%.17g", lineterminator="\n")
        os.replace(ph_file + ".tmp", ph_file)
    sys.exit(0)

# ---------------- run
P, OUTR, p_first, p_last = sys.argv[4], sys.argv[5], int(sys.argv[6]), int(sys.argv[7])
Ys = phenotypes()[:, p_first - 1:p_last]
Yc = Ys - Ys.mean(0); Yc /= np.sqrt((Yc ** 2).sum(0)); 
idx_all = np.load(os.path.join(P, "idx.npy"), mmap_mode="r")
lens_all = np.load(os.path.join(P, "idlen.npy"), mmap_mode="r")
idcat_all = np.load(os.path.join(P, "idcat.npy"), mmap_mode="r")
flags = {m: np.load(os.path.join(P, f"flag_{m}.npy"), mmap_mode="r") for m in MAFS}
idoff_all = np.concatenate(([0], np.cumsum(lens_all)))
code = np.array([2.0, np.nan, 1.0, 0.0], dtype=np.float32)       # .bed: 00 hom A1, 01 missing, 10 het, 11 hom A2
LUT = np.array([[code[(b >> (2 * k)) & 3] for k in range(4)] for b in range(256)], dtype=np.float32)
bed = np.memmap(BED_SSD if os.path.exists(BED_SSD) else PRE + ".bed", dtype=np.uint8, mode="r")
assert bytes(bed[:3]) == b"\x6c\x1b\x01"


ND = 8                       # mantissa decimals -> 9 significant digits (few ties; PLINK clump order depends on ties)
PW = ND + 6                  # 'd.' + ND digits + 'e-XX'


def fmt_p(p):
    """p (float64) -> fixed PW-byte ASCII 'd.<ND digits>e-XX'; vectorised."""
    p = np.clip(p, 1e-99, 1.0)
    e = np.floor(np.log10(p)).astype(np.int64)
    mant = np.rint(p / 10.0 ** e * 10 ** ND).astype(np.int64)
    over = mant >= 10 ** (ND + 1); mant[over] //= 10; e[over] += 1
    out = np.empty((len(p), PW), dtype=np.uint8)
    out[:, 0] = 48 + mant // 10 ** ND; out[:, 1] = 46
    for k in range(ND):
        out[:, 2 + k] = 48 + (mant // 10 ** (ND - 1 - k)) % 10
    ae = np.abs(e)
    out[:, ND + 2] = 101; out[:, ND + 3] = np.where(e < 0, 45, 43); out[:, ND + 4] = 48 + ae // 10; out[:, ND + 5] = 48 + ae % 10
    return out


outs = {}
for m in MAFS:
    d = os.path.join(OUTR, f"maf{m}", "null_gwas"); os.makedirs(d, exist_ok=True)
    for j in range(Ys.shape[1]):
        f = gzip.open(os.path.join(d, f"eur503_null_{p_first + j}.tab.gz.part"), "wb", compresslevel=1)
        f.write(b"SNP\tP\n"); outs[(m, j)] = f

t0 = time.time(); nmiss = 0; nv = len(idx_all)
for s in range(0, nv, CHUNK):
    e_ = min(nv, s + CHUNK)
    idx = np.asarray(idx_all[s:e_])
    raw = np.asarray(bed[3 + idx[:, None] * nb + np.arange(nb)[None, :]])
    G = LUT[raw].reshape(len(idx), nb * 4)[:, :n]
    miss = np.isnan(G).any(1)
    G[np.isnan(G)] = 0.0
    Gc = G - G.mean(1, keepdims=True); Gc /= np.sqrt((Gc ** 2).sum(1, keepdims=True))
    R = Gc.astype(np.float64) @ Yc               # float64: p to 9 significant digits
    dfree = np.full(R.shape, n - 2, dtype=np.float64)
    for r_i in np.where(miss)[0]:                                    # exact path for variants with missing calls
        nmiss += 1
        g = LUT[raw[r_i]].reshape(-1)[:n]; ok = ~np.isnan(g)
        gc = g[ok] - g[ok].mean(); yc = Ys[ok] - Ys[ok].mean(0)
        R[r_i] = (gc @ yc) / np.sqrt((gc ** 2).sum() * (yc ** 2).sum(0)); dfree[r_i] = ok.sum() - 2
    R = np.clip(R, -0.999999999999, 0.999999999999)
    Pv = 2 * stdtr(dfree, -np.abs(R * np.sqrt(dfree / (1 - R ** 2))))
    lens = np.asarray(lens_all[s:e_]); idcat = np.asarray(idcat_all[idoff_all[s]:idoff_all[e_]])
    for m in MAFS:
        f = np.asarray(flags[m][s:e_])
        if not f.any():
            continue
        L = lens[f]; ib = idcat[np.repeat(f, lens)]
        line_start = np.concatenate(([0], np.cumsum(L + PW + 1)[:-1]))
        dest_id = np.repeat(line_start - (np.cumsum(L) - L), L) + np.arange(len(ib))
        dest_p = (line_start + L)[:, None] + np.arange(PW)[None, :]
        nl = line_start + L + PW
        total = int(L.sum() + (PW + 1) * len(L))
        buf = np.empty(total, dtype=np.uint8); buf[dest_id] = ib; buf[nl] = 10
        for j in range(R.shape[1]):
            buf[dest_p] = fmt_p(Pv[f, j])
            outs[(m, j)].write(buf.tobytes())
    if (s // CHUNK) % 20 == 0:
        say(f"[{p_first}-{p_last}] {e_}/{nv} variants, {time.time() - t0:.0f}s")
for (m, j), f in outs.items():
    f.close()
    pth = os.path.join(OUTR, f"maf{m}", "null_gwas", f"eur503_null_{p_first + j}.tab.gz")
    os.replace(pth + ".part", pth)
say(f"[{p_first}-{p_last}] done {nv} variants in {time.time() - t0:.0f}s; variants with missing calls {nmiss}")
