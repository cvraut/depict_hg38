"""Build the Zenodo distribution of DEPICT-GRCh38 (user request 2026-12-04): the exact software of this port, a Windows
runtime, and the GRCh38 data DEPICT needs, as zip files that unpack into one folder `depict_hg38/`.

Usage (from the checkout, any Python 3.11):
    python -P -E scripts/zenodo_package.py [--target DIR] [--parts software,runtime_win64,...] [--force]
Log: logs/zenodo_package.log

Output in --target (default R:/Speliotes-Lab/Chinmay/Claude/depict_hg38_zenodo):
  upload/depict_hg38_<part>_v<VERSION>.zip   the files to upload; every zip unpacks into depict_hg38/
  upload/SHA256SUMS.txt                      SHA-256 of the zips
  depict_hg38/                               the software part unpacked = the git repository depict_hg38
                                             (code + docs; .git is kept when the software part is rebuilt)
  upload/.parts/<part>.tsv                   per-part file lists (sha256, size, path) for MANIFEST.sha256

Parts (install layout = the shared lab copy made by scripts/app_deploy.py, data_hg38/ next to DEPICT_desktop/):
  software       DEPICT_desktop/{app, depict (Python driver, Java source, patched Depict.jar), scripts/run_depict.py,
                 scripts/setup_install.py, config_hg38_template.cfg.in, downloads/chain, selftest_reference,
                 DEPICT_desktop.bat}, build/ (scripts that built the data and the jar, provenance logs), docs, MANIFEST
  runtime_win64  DEPICT_desktop/python (Python 3.11.9 + pinned packages), DEPICT_desktop/tools/{jdk, plink2, plink1.9},
                 tools/R-4.2.1
  data_common    data_hg38/common (gene sets, tissue expression, annotation), data_hg38/app (build detection),
                 LD panel .pgen/.pvar/.psam/.fam, the 500 null-GWAS phenotypes
  data_maf<X>    LD collection + clump caches (unphased) of the EUR-503 null GWAS (+ the DGI null GWAS for 0.01)

Left out to keep the upload small; each is rebuilt exactly from what is shipped (checked 2026-12-04, BUILD_DATA.md):
  - the null GWAS files themselves (53, 90 and 121 GB for the three MAF sets): DEPICT reads only their clump caches; regenerate with
    build/scripts/p3_null_gwas.py (seeds 20261114000 + i) when clumps above p = 0.0625 are needed;
  - the LD panel .bim (setup_install.py: plink2 --make-just-bim, byte-identical) and .bed (--with-bed, byte-identical);
  - qc_variants.snplist (plink2 --geno 0.1 --hwe 1e-6 --maf X --write-snplist, byte-identical);
  - Java's *.Coexpression.dat caches (DEPICT writes them on first use), phased clump caches (built on demand),
    background loci (built on demand from the caches).
"""
import argparse, datetime, hashlib, os, re, shutil, subprocess, sys, zipfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
VERSION = "1.0.0"
LAB = "R:/Speliotes-Lab/Chinmay/depict_hg38_data"
DATA = LAB + "/data_hg38"
DEPLOYED_PY = LAB + "/DEPICT_desktop/python"         # self-contained Python 3.11.9 + app/requirements_app.txt (read only)
R_HOME = LAB + "/tools/R-4.2.1"
PREFIX = "depict_hg38/"
MAFS = ("0.01", "0.001", "0.0001")
STORE_EXT = (".gz", ".zip", ".npz", ".jar", ".png", ".jpg", ".pdf")
PARTS = ["data_maf0.01", "data_maf0.001", "data_maf0.0001", "data_common", "runtime_win64", "software"]

BUILD_SCRIPTS = [  # data and jar build steps, in pipeline order (README sections of BUILD_DATA.md)
    "p0_download_bundle.py", "p0_verify.py", "original_manifest.py", "segdl.py", "p1_ensembl_retention.py",
    "p2_download.sh", "p2_panel_pipeline.py", "p2_panel_import.sh", "p2_rsid_annotate.py", "p2_panel_finalize.py",
    "p2_gene_annotation.py", "p3_collection.py", "p3_null_gwas.py", "p3_null_gwas_run.py", "p3_null_gwas_check.py",
    "p3_dgi_null_map.py", "p3_clump_cache_build.py", "p3_rebuild_on_r.sh", "app_build_position_index.py",
    "p4_patch_jar.py", "p5_seed_jar.py", "p8_permcache_jar.py", "p10_sorted_listing_jar.py", "app_deploy.py", "p2_py3_unit_tests.py",
    "compare_depict_outputs.py", "zenodo_package.py", "zenodo_selftest_reference.py"]
PROVENANCE_LOGS = ["p0_bundle_checksums.txt", "p1_method_reconstruction.md", "p1_source_audit.md", "p2_gene_annotation.md",
                   "p3_dgi_null_map.md", "p3_ld_gap_tests.md", "p3_null_gwas_check.log", "p4_patch_jar.md",
                   "p5_seed_jar.md", "p8_permcache_jar.md", "p10_sorted_listing_jar.md",
                   "sanity_checks.md"]

LOG = open(os.path.join(ROOT, "logs", "zenodo_package.log"), "a", encoding="utf-8")


def log(s=""):
    s = f"{datetime.datetime.now():%Y-%m-%d %H:%M:%S} {s}"
    print(s, flush=True); LOG.write(s + "\n"); LOG.flush()


def walk(src, rel, skip=lambda rel_path: False):
    """(source path, install-relative path) for every file under src, minus skip(rel_path)."""
    out = []
    for dp, dns, fns in os.walk(src):
        dns[:] = sorted(d for d in dns if d != "__pycache__")
        for f in sorted(fns):
            p = os.path.join(dp, f)
            r = (rel + "/" + os.path.relpath(p, src).replace("\\", "/")).lstrip("/")
            if not skip(r) and not f.endswith(".pyc"):
                out.append((p, r))
    return out


def portable_template():
    s = open(os.path.join(ROOT, "config_hg38_template.cfg"), encoding="utf-8").read()
    s = s.replace(DATA, "@DATA@")
    s = s.replace("C:/Users/craut/Documents/depict_hg38port_wgs/tools/", "@APP@/tools/")
    s = re.sub(r"(?m)^analysis_path: .*$", "analysis_path: @RESULTS@/my_analysis", s)
    s = s.replace("# Run:  python scripts/run_depict.py config_hg38_template.cfg",
                  "# Run:  python\\python.exe -E -s scripts\\run_depict.py my_analysis.cfg   (from DEPICT_desktop; INSTALL.md)\n"
                  "# @DATA@, @APP@, @RESULTS@ are filled in by scripts/setup_install.py, which writes config_hg38_template.cfg")
    left = [l for l in s.splitlines() if re.search(r"[A-Z]:/(Users|Speliotes)|Speliotes|craut", l)]
    if left:
        sys.exit(f"lab paths left in the portable template: {left}")
    return s


def files_for(part, staged):
    if part.startswith("data_maf"):
        m = part[len("data_maf"):]
        f = [(f"{DATA}/maf{m}/ld0.5_collection_EUR503_1kG30x_GRCh38_maf{m}.txt.gz",
              f"data_hg38/maf{m}/ld0.5_collection_EUR503_1kG30x_GRCh38_maf{m}.txt.gz")]
        nulls = ["null_gwas"] + (["null_gwas_dgi"] if m == "0.01" else [])
        for n in nulls:
            sub = f"maf{m}/{n}/clump_cache/EUR503_1kG30x_GRCh38_kb500_r20.1_unphased"
            f += walk(f"{DATA}/{sub}", f"data_hg38/{sub}", skip=lambda r: not r.endswith(".clumps.tsv.gz"))
        return f
    if part == "data_common":
        f = walk(f"{DATA}/common", "data_hg38/common", skip=lambda r: r.endswith(".Coexpression.dat"))
        f += walk(f"{DATA}/app", "data_hg38/app")
        for e in (".pgen", ".pvar", ".psam", ".fam"):
            f.append((f"{DATA}/genotypes/EUR503_1kG30x_GRCh38{e}", f"data_hg38/genotypes/EUR503_1kG30x_GRCh38{e}"))
        for n in ("null_gwas_eur503_phenotypes.tsv.gz", "common_md5_source.txt"):
            f.append((f"{DATA}/{n}", f"data_hg38/{n}"))
        return f
    if part == "runtime_win64":
        py_skip = lambda r: bool(re.search(r"^DEPICT_desktop/python/(Lib/test/|Lib/idlelib/|Lib/site-packages/[^/]+/(.*/)?tests/)", r))
        f = walk(DEPLOYED_PY, "DEPICT_desktop/python", skip=py_skip)
        f += walk(os.path.join(ROOT, "tools", "jdk"), "DEPICT_desktop/tools/jdk",
                  skip=lambda r: r.endswith("/src.zip") or "/sample/" in r or "/demo/" in r)
        f += walk(os.path.join(ROOT, "tools", "plink2"), "DEPICT_desktop/tools/plink2")
        f += walk(os.path.join(ROOT, "tools", "plink1.9"), "DEPICT_desktop/tools/plink1.9")
        f += walk(R_HOME, "tools/R-4.2.1")
        return f
    if part == "software":
        A = "DEPICT_desktop"
        # app/README.md is the lab's guide to the shared copy (network share, access groups); INSTALL.md replaces it
        f = walk(os.path.join(ROOT, "app"), f"{A}/app", skip=lambda r: r.endswith(("/settings.json", "app/README.md")))
        f += walk(os.path.join(ROOT, "depict"), f"{A}/depict", skip=lambda r: "/src/java/build/" in r)
        f += [(os.path.join(ROOT, "scripts", "run_depict.py"), f"{A}/scripts/run_depict.py"),
              (os.path.join(ROOT, "zenodo", "setup_install.py"), f"{A}/scripts/setup_install.py"),
              (os.path.join(ROOT, "zenodo", "DEPICT_desktop.bat"), f"{A}/DEPICT_desktop.bat"),
              (os.path.join(ROOT, "downloads", "chain", "hg19ToHg38.over.chain.gz"), f"{A}/downloads/chain/hg19ToHg38.over.chain.gz"),
              (staged["template"], f"{A}/config_hg38_template.cfg.in"),
              (staged["version"], f"{A}/VERSION.txt")]
        f += walk(os.path.join(ROOT, "zenodo", "selftest_reference"), f"{A}/selftest_reference")
        for d in ("README.md", "INSTALL.md", "BUILD_DATA.md", "THIRD_PARTY.md", "CITATION.cff", ".gitignore",
                  ".gitattributes", "get_data.ps1", "get_data.bat", "ZENODO_RECORD.txt"):
            f.append((os.path.join(ROOT, "zenodo", d), d))
        f.append((os.path.join(ROOT, "depict", "LICENSE"), "LICENSE"))
        f.append((os.path.join(ROOT, "validation_report.md"), "docs/validation_report.md"))
        f.append((os.path.join(ROOT, "README.md"), "docs/development_notes.md"))
        f += [(os.path.join(ROOT, "scripts", s), f"build/scripts/{s}") for s in BUILD_SCRIPTS]
        f += [(os.path.join(ROOT, "logs", s), f"build/logs/{s}") for s in PROVENANCE_LOGS]
        return f
    raise ValueError(part)


def build_zip(part, files, upload, force):
    zpath = os.path.join(upload, f"depict_hg38_{part}_v{VERSION}.zip")
    tsv = os.path.join(upload, ".parts", f"{part}.tsv")
    if os.path.isfile(zpath) and os.path.isfile(tsv) and not force:
        log(f"{part}: kept {os.path.basename(zpath)} (exists; --force to rebuild)")
        return
    missing = [s for s, _ in files if not os.path.isfile(s)]
    if missing:
        sys.exit(f"{part}: missing source files: {missing[:5]}")
    log(f"{part}: {len(files)} files, {sum(os.path.getsize(s) for s, _ in files) / 1e9:.2f} GB -> {zpath}")
    rows = []
    tmp = zpath + ".tmp"
    with zipfile.ZipFile(tmp, "w", allowZip64=True) as z:
        for src, rel in files:
            h = hashlib.sha256()
            store = rel.lower().endswith(STORE_EXT)
            zi = zipfile.ZipInfo.from_file(src, PREFIX + rel)
            zi.compress_type = zipfile.ZIP_STORED if store else zipfile.ZIP_DEFLATED
            with open(src, "rb") as fi, z.open(zi, "w", force_zip64=True) as fo:
                for b in iter(lambda: fi.read(1 << 22), b""):
                    h.update(b); fo.write(b)
            rows.append(f"{h.hexdigest()}  {os.path.getsize(src)}  {part}  {rel}")
    os.replace(tmp, zpath)
    os.makedirs(os.path.dirname(tsv), exist_ok=True)
    open(tsv, "w", encoding="utf-8", newline="\n").write("\n".join(rows) + "\n")
    log(f"{part}: done, {os.path.getsize(zpath) / 1e9:.2f} GB")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", default="R:/Speliotes-Lab/Chinmay/Claude/depict_hg38_zenodo")
    ap.add_argument("--parts", default=",".join(PARTS))
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--private-snps", action="append", default=[],
                    help="tab-separated SNP list (header; Chr, position, P) that must not be in the software part; the "
                         "build stops if 20%% or more of its positions (at least 3) appear in any one file of the "
                         "package. Can be given more than once (e.g. the hg19 and GRCh38 positions of one list)")
    a = ap.parse_args()
    upload = os.path.join(a.target, "upload"); stage = os.path.join(a.target, ".stage")
    os.makedirs(upload, exist_ok=True); os.makedirs(stage, exist_ok=True)
    commit = subprocess.run(["git", "-C", ROOT, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "-C", ROOT, "status", "--porcelain", "--", "app", "depict", "scripts/run_depict.py",
                            "config_hg38_template.cfg", "zenodo"], capture_output=True, text=True).stdout.strip()
    log(f"===== zenodo package v{VERSION}: commit {commit}{' + uncommitted changes' if dirty else ''} -> {a.target}")
    staged = {"template": os.path.join(stage, "config_hg38_template.cfg.in"), "version": os.path.join(stage, "VERSION.txt")}
    open(staged["template"], "w", encoding="utf-8", newline="\n").write(portable_template())
    open(staged["version"], "w", encoding="utf-8", newline="\n").write(
        f"DEPICT-GRCh38 v{VERSION} (Zenodo package), built {datetime.date.today()} from git commit {commit}"
        f"{' with uncommitted changes (the files in this package are the reference)' if dirty else ''}\n")
    parts = a.parts.split(",")
    for part in [p for p in PARTS if p in parts and p != "software"]:
        build_zip(part, files_for(part, staged), upload, a.force)
    if "software" in parts:
        # MANIFEST.sha256 lists every file of every part, plus the panel files setup_install.py generates
        rows = ["# DEPICT-GRCh38 v%s: <sha256>  <size>  <part>  <path in depict_hg38/>; part 'generated' = made by "
                "DEPICT_desktop/scripts/setup_install.py" % VERSION]
        for p in PARTS[:-1]:
            t = os.path.join(upload, ".parts", f"{p}.tsv")
            if not os.path.isfile(t):
                sys.exit(f"build part {p} first (its file list {t} is missing)")
            rows += open(t, encoding="utf-8").read().splitlines()
        sw = files_for("software", staged)
        for src, rel in sw:
            rows.append(f"{sha256(src)}  {os.path.getsize(src)}  software  {rel}")
        for e in (".bim", ".bed"):
            g = f"{DATA}/genotypes/EUR503_1kG30x_GRCh38{e}"
            rows.append(f"{sha256(g)}  {os.path.getsize(g)}  generated  data_hg38/genotypes/EUR503_1kG30x_GRCh38{e}")
        for ps in a.private_snps:
            pos = {l.split(chr(9))[1].strip() for l in open(ps, encoding="utf-8").read().splitlines()[1:] if l.strip()}
            need = max(3, int(0.2 * len(pos) + 0.999))
            hits = []
            for src, rel in sw:
                if os.path.getsize(src) > 50_000_000:
                    continue
                b = open(src, "rb").read()
                if b[:2] == bytes([0x1f, 0x8b]):
                    import gzip; b = gzip.decompress(b)
                words = set(re.findall(rb"\d{5,9}", b))
                n = sum(x.encode() in words for x in pos)
                if n >= need:
                    hits.append(f"{rel} ({n} of {len(pos)})")
            if hits:
                sys.exit("software part contains positions of a private SNP list: " + "; ".join(hits))
            log(f"software: no file contains {need}+ of the {len(pos)} positions of a private SNP list")
        man = os.path.join(stage, "MANIFEST.sha256")
        open(man, "w", encoding="utf-8", newline="\n").write("\n".join(rows) + "\n")
        build_zip("software", sw + [(man, "MANIFEST.sha256")], upload, force=True)
        # the git repository depict_hg38 (code + docs, = the software zip): replace the files of the previous
        # software build, keep .git and anything else git ignores or does not track
        src_dir = os.path.join(a.target, "depict_hg38")
        old_tsv = os.path.join(upload, ".parts", "software.prev.tsv")
        if os.path.isfile(old_tsv):
            for line in open(old_tsv, encoding="utf-8"):
                q = os.path.join(src_dir, line.rstrip("\n").split("  ", 3)[3])
                if os.path.isfile(q):
                    os.remove(q)
        with zipfile.ZipFile(os.path.join(upload, f"depict_hg38_software_v{VERSION}.zip")) as z:
            z.extractall(a.target)
        for dp, dns, fns in os.walk(src_dir, topdown=False):              # folders emptied by removed files
            if ".git" not in dp.replace("\\", "/").split("/") and not dns and not fns:
                os.rmdir(dp)
        shutil.copy(os.path.join(upload, ".parts", "software.tsv"), old_tsv)
        log(f"software: unpacked to {src_dir}")
    zips = sorted(f for f in os.listdir(upload) if f.endswith(f"_v{VERSION}.zip"))
    with open(os.path.join(upload, "SHA256SUMS.txt"), "w", encoding="utf-8", newline="\n") as fh:
        for z in zips:
            fh.write(f"{sha256(os.path.join(upload, z))}  {z}\n")
    tot = sum(os.path.getsize(os.path.join(upload, z)) for z in zips)
    log(f"upload: {len(zips)} zips, {tot / 1e9:.2f} GB; SHA256SUMS.txt written")


if __name__ == "__main__":
    main()
