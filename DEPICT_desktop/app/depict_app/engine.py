"""DEPICT desktop app, engine (no GUI code): read a SNP list, detect its genome build, lift hg19 to GRCh38, write a
DEPICT config from config_hg38_template.cfg, run DEPICT (scripts/run_depict.py) and report progress with an estimated
time remaining, then draw the tissue plots with tissue_plot.R.

Every analysis runs on GRCh38 (EUR-503 panel, PLINK2 clumping, unphased r^2). hg19 input is lifted with the pinned
UCSC hg19ToHg38 chain (as scripts/p4_lift_teslovich.py).
"""
import glob, json, math, os, re, subprocess, sys, time
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

# ROOT is the app's install folder: the project checkout, or the shared copy made by scripts/app_deploy.py
# (R:/Speliotes-Lab/Chinmay/depict_hg38_data/DEPICT_desktop). Every path below is relative to it, so the shared copy
# works for any user, through the R: drive letter or the UNC path.
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SETTINGS_FILE = os.path.join(ROOT, "app", "settings.json")
IS_CHECKOUT = os.path.isdir(os.path.join(ROOT, ".git"))


def _default_data_root():
    up = os.path.dirname(ROOT)              # shared copy: DEPICT_desktop sits inside the data folder
    if os.path.isdir(os.path.join(up, "data_hg38")):
        return up.replace("\\", "/")
    return "R:/Speliotes-Lab/Chinmay/depict_hg38_data"


DATA_ROOT = _default_data_root()
DEFAULTS = {
    "data_root": DATA_ROOT,
    "rscript": f"{DATA_ROOT}/tools/R-4.2.1/bin/x64/Rscript.exe",
    "python": sys.executable.replace("pythonw.exe", "python.exe"),
    # the checkout keeps results in runs/app; the shared copy gives every user their own folder
    "output_root": (os.path.join(ROOT, "runs", "app") if IS_CHECKOUT else
                    os.path.join(os.path.expanduser("~"), "Documents", "DEPICT_results")).replace("\\", "/"),
}
TOOLS = {"java_executable": os.path.join(ROOT, "tools", "jdk", "jdk8u512-b09", "bin", "java.exe"),
         "plink2_executable": os.path.join(ROOT, "tools", "plink2", "plink2.exe"),
         "plink_executable": os.path.join(ROOT, "tools", "plink1.9", "plink.exe")}
CHAIN = os.path.join(ROOT, "downloads", "chain", "hg19ToHg38.over.chain.gz")
TEMPLATE = os.path.join(ROOT, "config_hg38_template.cfg")
PLOT_R = os.path.join(ROOT, "app", "plotting", "tissue_plot.R")
PLOT_PNG_R = os.path.join(ROOT, "app", "plotting", "tissue_multiplot_png.R")
N_REPS = 50          # DEPICT Java repetitions per analysis


def settings():
    s = dict(DEFAULTS)
    if os.path.exists(SETTINGS_FILE):
        s.update(json.load(open(SETTINGS_FILE)))
    return s


class InputError(Exception):
    pass


# --------------------------------------------------------------------------------------------- input
CHR_NAMES = {"chr", "chrom", "chromosome", "#chrom", "#chr", "chr_name", "chromosome_name", "chrom_name", "hg19chrc", "chr_id"}
P_NAMES = {"p", "pval", "p-value", "p_value", "pvalue", "p.value", "p_val", "p-val", "pval_nominal", "p_bolt_lmm", "p_bolt_lmm_inf"}


def _is_num(s):
    try:
        float(s); return True
    except ValueError:
        return False


@dataclass
class SnpTable:
    df: pd.DataFrame            # columns Chr (int), Pos (int), P (float)
    n_lines: int
    dropped: dict = field(default_factory=dict)
    header_hint: str = None     # "hg19" / "hg38" from the position column name, if any
    columns: tuple = None


def parse_snps(text):
    """Parse a SNP list (tab, comma, semicolon or space separated) with chromosome, position and P value columns.
    A header is optional; without one the first three columns are chromosome, position, P."""
    lines = [l.strip() for l in text.replace("\r", "\n").split("\n") if l.strip() and not l.startswith("##")]
    if not lines:
        raise InputError("No SNPs given.")
    sep = "\t" if "\t" in lines[0] else ("," if "," in lines[0] else (";" if ";" in lines[0] else None))
    rows = [l.split(sep) if sep else l.split() for l in lines]
    rows = [[c.strip().strip('"') for c in r] for r in rows]
    head = rows[0]
    has_header = not (_is_num(head[-1]) or (len(head) >= 3 and _is_num(head[1]) and _is_num(head[2])))
    hint = None
    if has_header:
        low = [h.lower() for h in head]
        ci = next((i for i, h in enumerate(low) if h in CHR_NAMES or h.startswith("chr")), None)
        pi = next((i for i, h in enumerate(low) if h in P_NAMES), None)
        if pi is None:
            pi = next((i for i, h in enumerate(low) if h.startswith("p") and ("val" in h or h == "p")), None)
        qi = next((i for i, h in enumerate(low) if i not in (ci, pi) and
                   any(k in h for k in ("pos", "bp", "position", "base_pair", "start"))), None)
        if None in (ci, qi, pi):
            raise InputError("Could not find chromosome, position and P value columns in the header "
                             f"({', '.join(head)}). Use e.g. Chr, Pos, P-value.")
        posname = low[qi]
        if re.search(r"hg19|grch37|b37|hg37", posname):
            hint = "hg19"
        elif re.search(r"hg38|grch38|b38", posname):
            hint = "hg38"
        cols = (head[ci], head[qi], head[pi]); body = rows[1:]
    else:
        ci, qi, pi = 0, 1, 2; cols = ("column 1", "column 2", "column 3"); body = rows
    if not body:
        raise InputError("The list has a header but no SNPs.")
    width = max(ci, qi, pi) + 1
    body = [r for r in body if len(r) >= width]
    d = pd.DataFrame({"Chr": [r[ci] for r in body], "Pos": [r[qi] for r in body], "P": [r[pi] for r in body]})
    return _clean(d, cols, hint)


def _clean(d, cols, hint):
    """d: columns Chr, Pos, P as strings -> cleaned SnpTable."""
    n = len(d); dropped = {}
    d["Chr"] = d.Chr.str.strip().str.replace(r"^chr", "", regex=True, flags=re.I)
    auto = d.Chr.isin([str(c) for c in range(1, 23)])
    if (~auto).sum():
        dropped["not on an autosome (DEPICT uses chromosomes 1-22)"] = int((~auto).sum())
    d = d[auto]
    d["Pos"] = pd.to_numeric(d.Pos, errors="coerce"); d["P"] = pd.to_numeric(d.P, errors="coerce")
    bad = d.Pos.isna() | d.P.isna() | (d.P > 1) | (d.P < 0)
    if bad.sum():
        dropped["position or P value missing / not a number / outside 0-1"] = int(bad.sum())
    d = d[~bad].copy()
    zero = d.P == 0
    d.loc[zero, "P"] = 1e-300
    if zero.sum():
        dropped["P = 0 set to 1e-300 (kept)"] = int(zero.sum())
    d["Chr"] = d.Chr.astype(int); d["Pos"] = d.Pos.astype(np.int64)
    nd = len(d)
    d = d.sort_values("P").drop_duplicates(["Chr", "Pos"]).sort_values(["Chr", "Pos"]).reset_index(drop=True)
    if nd - len(d):
        dropped["duplicate chr:pos (smallest P kept)"] = nd - len(d)
    if d.empty:
        raise InputError("No usable SNPs after cleaning (see the dropped counts).")
    return SnpTable(d, n, dropped, hint, cols)


def parse_file(path):
    """Small files go through parse_snps; large summary-statistics files (> 20 MB) are read with pandas, keeping only
    the chromosome, position and P value columns found from the header."""
    if os.path.getsize(path) <= 20e6 and not path.endswith(".gz"):
        return parse_snps(open(path, errors="replace").read())
    import gzip
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", errors="replace") as fh:
        head = fh.readline().rstrip("\n\r")
        first = fh.readline()
    if not first:
        raise InputError("The file has fewer than two lines.")
    sep = "\t" if "\t" in head else ("," if "," in head else (";" if ";" in head else r"\s+"))
    probe = parse_snps(head + "\n" + first)          # finds the columns (or raises)
    if probe.columns[0] == "column 1":
        raise InputError("Large files need a header line (e.g. Chr, Pos, P-value).")
    d = pd.read_csv(path, sep=sep, usecols=list(probe.columns), dtype=str, engine="c" if sep != r"\s+" else "python")
    d = d[list(probe.columns)].fillna("")
    d.columns = ["Chr", "Pos", "P"]
    return _clean(d, probe.columns, probe.header_hint)


# --------------------------------------------------------------------------------------------- build detection
_POS = {}


def _positions(build):
    if build not in _POS:
        p = os.path.join(settings()["data_root"], "data_hg38", "app", f"positions_{build}.npz")
        if not os.path.exists(p):
            raise InputError(f"Position index missing: {p}. Run scripts/app_build_position_index.py first.")
        z = np.load(p); _POS[build] = {k: z[k] for k in z.files}
    return _POS[build]


def in_panel(df, build, pos_col="Pos"):
    idx = _positions(build); hit = np.zeros(len(df), bool)
    for c, g in df.groupby("Chr"):
        a = idx.get(str(c))
        if a is not None:
            p = g[pos_col].to_numpy(np.int64)
            j = np.searchsorted(a, p); j[j >= len(a)] = len(a) - 1
            hit[g.index.to_numpy()] = a[j] == p
    return hit


@dataclass
class BuildCall:
    build: str            # "hg19", "hg38" or None (undecided)
    frac_hg19: float
    frac_hg38: float
    hint: str
    note: str


def detect_build(t: SnpTable):
    """Match positions against both LD panels. A real SNP list matches its own build almost completely; positions
    from the other build hit a panel variant only by chance (about 1% for hg19 and GRCh38 here)."""
    f19 = float(in_panel(t.df, "hg19").mean()); f38 = float(in_panel(t.df, "hg38").mean())
    hi, lo = max(f19, f38), min(f19, f38); b = "hg19" if f19 > f38 else "hg38"
    if hi >= 0.2 and hi >= 2 * lo + 0.05:
        note = f"{b} ({100*hi:.0f}% of positions are in the {b} panel vs {100*lo:.0f}% in the other build)."
        if t.header_hint and t.header_hint != b:
            note += f" The column name suggests {t.header_hint}; the positions decide."
        if len(t.df) < 10:
            note += f" Only {len(t.df)} SNPs: check that this is right."
        return BuildCall(b, f19, f38, t.header_hint, note)
    note = (f"Could not tell the build from the positions (hg19 panel {100*f19:.0f}%, GRCh38 panel {100*f38:.0f}%).")
    return BuildCall(None, f19, f38, t.header_hint, note)


def lift_to_hg38(df):
    from pyliftover import LiftOver
    lo = LiftOver(CHAIN)
    out = []; nf = nc = 0
    for r in df.itertuples(index=False):
        res = lo.convert_coordinate(f"chr{r.Chr}", int(r.Pos) - 1)
        if not res:
            nf += 1; continue
        c, p = res[0][0], res[0][1] + 1
        if c != f"chr{r.Chr}":
            nc += 1; continue
        out.append((r.Chr, p, r.P))
    d = pd.DataFrame(out, columns=["Chr", "Pos", "P"])
    d = d.sort_values("P").drop_duplicates(["Chr", "Pos"]).sort_values(["Chr", "Pos"]).reset_index(drop=True)
    return d, {"not lifted (no GRCh38 position)": nf, "lifted to another chromosome (dropped)": nc}


# --------------------------------------------------------------------------------------------- options / config
@dataclass
class Options:
    label: str
    out_dir: str
    cutoff: str = "5e-8"
    genesets: str = "full"        # full | example
    nulls: str = "eur"            # eur | dgi
    maf: str = "0.01"
    threads: int = 12
    seed: str = "1"               # fixed random seed for the Java step ("" = different each run)
    perms: int = 500              # nr_permutations: random background locus sets per P value (DEPICT default 500)
    reps: int = 50                # nr_repititions: null replicates for the FDR (DEPICT default 50)


def paths_for(o: Options):
    D = settings()["data_root"] + "/data_hg38"
    gs = f"{D}/common/reconstituted_genesets/" + ("reconstituted_genesets_150901.binary" if o.genesets == "full"
                                                   else "reconstituted_genesets_example.txt")
    if o.nulls == "dgi":
        if o.maf != "0.01":
            raise InputError("The DGI null GWAS exist for the MAF 0.01 set only.")
        nulls = {"null_gwas_prefix": f"{D}/maf0.01/null_gwas_dgi/dgi_1kg_grch38_null",
                 "background_data_path": f"{D}/maf0.01/backgrounds_dgi"}
    else:
        nulls = {"null_gwas_prefix": f"{D}/maf{o.maf}/null_gwas/eur503_null",
                 "background_data_path": f"{D}/maf{o.maf}/backgrounds"}
    if not _writable(nulls["background_data_path"]):
        # read-only lab members can use the shared backgrounds' location only to read; build new ones in their own folder
        sub = os.path.basename(nulls["background_data_path"])
        nulls["background_data_path"] = f"{settings()['output_root']}/_backgrounds/maf{o.maf}/{sub}"
        os.makedirs(nulls["background_data_path"], exist_ok=True)
    return dict(reconstituted_genesets_file=gs,
                collection_file=f"{D}/maf{o.maf}/ld0.5_collection_EUR503_1kG30x_GRCh38_maf{o.maf}.txt.gz", **nulls)


_WRITABLE = {}


def _writable(d):
    """Can this user create files in d? (the lab share gives some members read-only access)"""
    if d not in _WRITABLE:
        try:
            t = os.path.join(d, f".write_test_{os.getpid()}")
            open(t, "w").close(); os.remove(t); _WRITABLE[d] = True
        except OSError:
            _WRITABLE[d] = False
    return _WRITABLE[d]


def free_memory_gb():
    """Free physical memory (Windows), or None."""
    try:
        import ctypes

        class MS(ctypes.Structure):
            _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong), ("ullTotalPhys", ctypes.c_ulonglong),
                        ("ullAvailPhys", ctypes.c_ulonglong), ("ullTotalPageFile", ctypes.c_ulonglong),
                        ("ullAvailPageFile", ctypes.c_ulonglong), ("ullTotalVirtual", ctypes.c_ulonglong),
                        ("ullAvailVirtual", ctypes.c_ulonglong), ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]
        m = MS(); m.dwLength = ctypes.sizeof(MS)
        ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
        return m.ullAvailPhys / 2**30
    except Exception:
        return None


def check_options(o: Options):
    try:
        c = float(o.cutoff)
    except ValueError:
        raise InputError(f"P value cutoff '{o.cutoff}' is not a number.")
    if not 0 < c <= 0.05:
        raise InputError("P value cutoff must be > 0 and <= 0.05.")
    if o.nulls == "dgi" and c > 5e-4:
        raise InputError("The DGI null GWAS stop at P ~0.056 and only support strict cutoffs (e.g. 5e-8); use EUR-503 nulls.")
    if o.seed and not re.fullmatch(r"-?\d{1,18}", o.seed):
        raise InputError("Random seed: a whole number (e.g. 1), or leave it empty for a different random draw each run.")
    if not 100 <= o.perms <= 20000:
        raise InputError("Permutations: a whole number from 100 to 20,000 (DEPICT default 500).")
    if not 10 <= o.reps <= 1000:
        raise InputError("FDR repetitions: a whole number from 10 to 1,000 (DEPICT default 50).")
    if not re.fullmatch(r"[A-Za-z0-9_.-]{1,60}", o.label):
        raise InputError("Label: use letters, digits, '_', '-' or '.' (no spaces), at most 60 characters.")


def heap_mb(o: Options):
    return 12000 if o.genesets == "full" else 3000


def write_config(o: Options, gwas_file):
    s = open(TEMPLATE, encoding="utf-8").read()
    kv = dict(analysis_path=o.out_dir.replace("\\", "/"), label_for_output_files=o.label,
              gwas_summary_statistics_file=gwas_file.replace("\\", "/"), association_pvalue_cutoff=o.cutoff,
              pvalue_col_name="P", chr_col_name="Chr", pos_col_name="Pos_hg38", separator="tab",
              heap_size_in_mb=str(heap_mb(o)), number_of_threads=str(o.threads), random_seed=o.seed,
              nr_permutations=str(o.perms), nr_repititions=str(o.reps),
              **{k: v.replace("\\", "/") for k, v in TOOLS.items() if os.path.isfile(v)}, **paths_for(o))
    for k, v in kv.items():
        s, n = re.subn(rf"(?m)^{re.escape(k)}:.*$", f"{k}: {v}", s)
        if n != 1:
            raise RuntimeError(f"template key {k} found {n} times")
    p = os.path.join(o.out_dir, f"{o.label}.cfg")
    open(p, "w", encoding="utf-8", newline="\n").write("# written by the DEPICT desktop app from config_hg38_template.cfg\n" + s)
    return p


@dataclass
class Prepared:
    table: SnpTable
    call: BuildCall
    build_used: str
    hg38: pd.DataFrame
    lift: dict
    frac_in_panel: float
    n_sig: int
    report: str


def prepare(t: SnpTable, build, o: Options):
    """build: 'hg19' or 'hg38' (from detect_build or chosen by the user)."""
    lift = {}
    if build == "hg19":
        d38, lift = lift_to_hg38(t.df)
    else:
        d38 = t.df.copy()
    if d38.empty:
        raise InputError("No SNP could be placed on GRCh38.")
    inp = in_panel(d38, "hg38"); n_sig = int((d38.P <= float(o.cutoff)).sum())
    lines = [f"SNPs read: {t.n_lines:,}; usable: {len(t.df):,} (columns {', '.join(t.columns)})"]
    lines += [f"  {v:,} {k}" for k, v in t.dropped.items() if v]
    if build == "hg19":
        lines.append(f"Lifted hg19 -> GRCh38: {len(d38):,} of {len(t.df):,}")
        lines += [f"  {v:,} {k}" for k, v in lift.items() if v]
    lines.append(f"In the GRCh38 EUR-503 panel: {int(inp.sum()):,} of {len(d38):,} ({100*inp.mean():.1f}%)")
    lines.append(f"At P <= {o.cutoff}: {n_sig:,} SNPs")
    return Prepared(t, None, build, d38, lift, float(inp.mean()), n_sig, "\n".join(lines))


# --------------------------------------------------------------------------------------------- run + progress
@dataclass
class Stage:
    key: str
    title: str
    est: float              # estimated seconds
    frac: float = 0.0
    state: str = "pending"  # pending | running | done | skipped
    t0: float = None


class Run:
    """Start DEPICT for a prepared input and poll its progress with poll()."""

    def __init__(self, prep: Prepared, o: Options):
        self.o, self.prep = o, prep
        os.makedirs(o.out_dir, exist_ok=True)
        self.gwas = os.path.join(o.out_dir, f"{o.label}_input_hg38.txt")
        prep.hg38.rename(columns={"Pos": "Pos_hg38"}).to_csv(self.gwas, sep="\t", index=False, float_format="%.6g", lineterminator="\n")
        open(os.path.join(o.out_dir, f"{o.label}_input_check.txt"), "w", newline="\n").write(prep.report + "\n")
        self.cfg = write_config(o, self.gwas)
        self.bg_path = paths_for(o)["background_data_path"]
        self.f = lambda suf: os.path.join(o.out_dir, f"{o.label}_{suf}")
        full = o.genesets == "full"
        self.stages = [Stage("loci", "Clumping and DEPICT loci", 50 + 1e-5 * len(prep.hg38)),
                       Stage("background", "Background loci (null GWAS)", 840),
                       Stage("genesets", "Gene prioritization and gene set enrichment", 560 if full else 30),
                       Stage("tissues", "Tissue enrichment", 25),
                       Stage("plot", "Tissue plots (R)", 15)]
        self.genes = None; self.nloci = None; self.rep_seen = {}
        self.log = os.path.join(o.out_dir, f"{o.label}_app_run.log")
        for old in glob.glob(os.path.join(o.out_dir, f"{o.label}_*enrichment.txt")) + \
                glob.glob(os.path.join(o.out_dir, f"{o.label}_geneprioritization.txt")) + \
                glob.glob(os.path.join(o.out_dir, f"{o.label}_loci.txt")):
            os.remove(old)          # a re-run in the same folder must not see the previous results
        self.t_start = time.time()
        flags = subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0
        self.proc = subprocess.Popen([settings()["python"], "-P", "-E", os.path.join(ROOT, "scripts", "run_depict.py"), self.cfg],
                                     cwd=ROOT, stdout=open(self.log, "w"), stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                     creationflags=flags)
        self.plot_proc = None; self.done = False; self.error = None; self.cancelled = False
        self.st("loci").state = "running"; self.st("loci").t0 = self.t_start

    def st(self, k):
        return next(s for s in self.stages if s.key == k)

    def _java_text(self):
        p = os.path.join(self.o.out_dir, "depict_java_stdout.tmp")
        try:
            return open(p, errors="replace").read() if os.path.exists(p) else ""
        except OSError:
            return ""

    def _start(self, k, now):
        s = self.st(k)
        if s.state == "pending":
            s.state, s.t0 = "running", now

    def _finish(self, k, now):
        s = self.st(k)
        if s.state in ("pending", "running"):
            if s.state == "running" and s.t0:
                s.est = max(now - s.t0, 1)
            s.state, s.frac = "done", 1.0

    def _reps(self, k, text, now):
        """Progress from 'Running repetition: N' lines; rate measured from the repetitions seen so far."""
        reps = [int(x) for x in re.findall(r"Running repetition:\s*(\d+)", text)]
        s = self.st(k)
        if not reps:
            return
        r = max(reps)
        first = self.rep_seen.setdefault(k, (r, now))
        n = self.o.reps
        s.frac = r / n
        if r > first[0]:
            per = (now - first[1]) / (r - first[0])
            s.est = (now - s.t0) + per * (n - r)

    def poll(self):
        now = time.time()
        if self.done:
            return self.status(now)
        rc = self.proc.poll()
        if os.path.exists(self.f("loci.txt")) and os.path.getsize(self.f("loci.txt")) > 0 and self.nloci is None:
            loci = pd.read_csv(self.f("loci.txt"), sep="\t", dtype=str)
            self.nloci = len(loci)
            self.genes = len(set(";".join(loci.genes_in_locus.dropna()).split(";")) - {""})
            full = self.o.genesets == "full"
            # permutation work scales with nr_permutations x (nr_repititions + 1); timings were measured at 500 x 51
            w = (self.o.perms / 500) * ((self.o.reps + 1) / (N_REPS + 1))
            self.st("genesets").est = (530 + 0.63 * self.genes * w) if full else (20 + 0.01 * self.genes * w)
            self.st("tissues").est = 20 + 0.018 * self.genes * w
            self._finish("loci", now)
            bg = glob.glob(os.path.join(self.bg_path, f"nloci{self.nloci}_*maf{self.o.maf}_clump-plink2-unphased"))
            if bg and os.path.getmtime(bg[0]) < self.t_start:
                self.st("background").state = "skipped"; self.st("background").est = 0; self.st("background").frac = 1
            else:
                self._start("background", now)
        b = self.st("background")
        if b.state == "running":
            bg = glob.glob(os.path.join(self.bg_path, f"nloci{self.nloci}_*maf{self.o.maf}_clump-plink2-unphased"))
            if bg:
                n = len(glob.glob(os.path.join(bg[0], "permutation*.txt.gz")))
                b.frac = min(n / 500, 1)
                if n >= 10:
                    b.est = (now - b.t0) / b.frac
        jt = self._java_text()
        if "Performing tissue" in jt:
            for k in ("loci", "background", "genesets"):
                self._finish(k, now)
            self._start("tissues", now); self._reps("tissues", jt, now)
        elif "Performing" in jt or "DEPICT run from" in jt:
            for k in ("loci", "background"):
                self._finish(k, now)
            self._start("genesets", now); self._reps("genesets", jt, now)
        if rc is not None and self.plot_proc is None and not self.cancelled:
            if rc != 0 or not os.path.exists(self.f("tissueenrichment.txt")):
                self.error = self._error_text(rc); self.done = True
                return self.status(now)
            for k in ("loci", "background", "genesets", "tissues"):
                self._finish(k, now)
            self._start("plot", now)
            self.plot_proc = start_plot(self.f("tissueenrichment.txt"), self.o.label, self.o.out_dir)
        if self.plot_proc is not None and self.plot_proc.poll() is not None and not self.done:
            self._finish("plot", now); self.done = True
            if self.plot_proc.returncode != 0:
                self.error = "DEPICT finished, but the R tissue plot failed:\n" + tail(os.path.join(self.o.out_dir, "plots", "plot.log"), 15)
            tab = self.f("depict.tab")
            if os.path.exists(tab) and os.path.getsize(tab) > 50e6:
                os.remove(tab)      # intermediate copy of the input, large for genome-wide files
        return self.status(now)

    def _error_text(self, rc):
        t = tail(self.log, 25)
        return f"DEPICT stopped (exit code {rc}). Last lines of {self.log}:\n{t}"

    def cancel(self):
        self.cancelled = True
        for p in (self.proc, self.plot_proc):
            if p is not None and p.poll() is None:
                subprocess.run(["taskkill", "/T", "/F", "/PID", str(p.pid)], capture_output=True)
        self.done = True; self.error = "Cancelled."

    def status(self, now):
        def stage_frac(s):      # measured progress, or time-based (capped) for stages that report none
            if s.state == "done":
                return 1.0
            if s.state == "running":
                return max(s.frac, min((now - s.t0) / s.est, 0.95))
            return 0.0
        tot = sum(s.est for s in self.stages if s.state != "skipped")
        doneish = sum(s.est * stage_frac(s) for s in self.stages if s.state != "skipped")
        cur = next((s for s in self.stages if s.state == "running"), None)
        remaining = 0.0
        for s in self.stages:
            if s.state == "pending":
                remaining += s.est
            elif s.state == "running":     # est is updated from the measured rate once repetitions / files appear
                remaining += max(s.est - (now - s.t0), 5)
        return {"elapsed": now - self.t_start, "eta": None if self.done else remaining,
                "overall": 1.0 if self.done and not self.error else (doneish / tot if tot else 0),
                "stage": cur.title if cur else ("Finished" if self.done and not self.error else ""),
                "stage_frac": cur.frac if cur else 0, "done": self.done, "error": self.error,
                "nloci": self.nloci, "genes": self.genes,
                "stages": [(s.title, s.state, s.frac) for s in self.stages]}


def tail(p, n):
    try:
        return "\n".join(open(p, errors="replace").read().replace("\r", "\n").splitlines()[-n:])
    except OSError:
        return "(no log)"


def start_plot(tissue_file, label, out_dir):
    """tissue_plot.R (unchanged copy of the lab script) writes the PDFs into the working directory; the PNG wrapper
    sources it and saves the System / Cells / Tissues multiplot as a PNG for the app."""
    pd_ = os.path.join(out_dir, "plots"); os.makedirs(pd_, exist_ok=True)
    flags = subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0
    return subprocess.Popen([settings()["rscript"], PLOT_PNG_R, PLOT_R, tissue_file, label], cwd=pd_,
                            stdout=open(os.path.join(pd_, "plot.log"), "w"), stderr=subprocess.STDOUT,
                            stdin=subprocess.DEVNULL, creationflags=flags)


def fmt_time(s):
    if s is None:
        return "-"
    s = int(round(s))
    if s < 60:
        return f"{s} s"
    if s < 3600:
        return f"{s // 60} min {s % 60:02d} s"
    return f"{s // 3600} h {(s % 3600) // 60:02d} min"


def load_results(out_dir, label, n=30):
    """Top rows of each DEPICT result file (sorted by nominal P as written by DEPICT)."""
    res = {}
    for key, suf, cols in (("tissues", "tissueenrichment", ["Name", "MeSH first level term", "Nominal P value", "False discovery rate"]),
                           ("genesets", "genesetenrichment", ["Original gene set ID", "Original gene set description", "Nominal P value", "False discovery rate"]),
                           ("genes", "geneprioritization", ["Gene symbol", "Locus", "Nominal P value", "False discovery rate"])):
        p = os.path.join(out_dir, f"{label}_{suf}.txt")
        if os.path.exists(p):
            d = pd.read_csv(p, sep="\t", dtype=str)
            d["_p"] = pd.to_numeric(d["Nominal P value"], errors="coerce")
            res[key] = d.sort_values("_p")[[c for c in cols if c in d]].head(n)
    return res
