"""Phase 0 sanity checks: bundle integrity, config-referenced files, tool versions.
Writes logs/p0_verify.tsv (one row per check). Usage: python -I scripts/p0_verify.py <project_root>
"""
import configparser, gzip, os, subprocess, sys

root = os.path.abspath(sys.argv[1])
bundle = os.path.join(root, "original", "bundle", "DEPICT")
rows = []


def check(name, expected, observed, ok):
    rows.append((name, expected, observed, "PASS" if ok else "FAIL"))
    print(rows[-1], flush=True)


# 1. checksum log + size
ck = dict(l.rstrip("\n").split("\t", 1) for l in open(os.path.join(root, "logs", "p0_bundle_checksums.txt")))
check("bundle bytes == Content-Length", ck["content_length_header"], ck["bytes_received"],
      ck["content_length_header"] == ck["bytes_received"])
check("bundle gzip/tar stream fully decoded", "no error, sha256 recorded", ck["sha256"][:16] + "...", len(ck["sha256"]) == 64)

# 2. every extracted regular file exists with listed size
missing, badsize, nfiles = [], [], 0
for line in open(os.path.join(root, "logs", "p0_bundle_listing.tsv")):
    t, size, name = line.rstrip("\n").split("\t", 2)
    if t != "f":
        continue
    nfiles += 1
    p = os.path.join(root, "original", "bundle", name)
    if not os.path.isfile(p):
        missing.append(name)
    elif os.path.getsize(p) != int(size):
        badsize.append(name)
check("extracted files present with tar-listed sizes", f"{nfiles} files", f"missing {len(missing)}, size mismatch {len(badsize)}",
      not missing and not badsize)

# 3. gzip members decompress fully
bad = []
for dp, _, fs in os.walk(bundle):
    for f in fs:
        if f.endswith(".gz"):
            try:
                with gzip.open(os.path.join(dp, f), "rb") as g:
                    while g.read(2**24):
                        pass
            except Exception as e:  # noqa
                bad.append(f"{f}: {e}")
check("all .gz files in bundle decompress", "0 errors", f"{len(bad)} errors {bad[:3]}", not bad)

# 4. files referenced by original example config exist in bundle
cfgs = [os.path.join(bundle, "example", "ldl_teslovich_nature2010.cfg")]
cfgs = [c for c in cfgs if os.path.exists(c)] or [os.path.join(root, "original", "depict", "example", "ldl_teslovich_nature2010.cfg")]
cp = configparser.ConfigParser(interpolation=None)
cp.read(cfgs[0])
miss = []
keys = ["collection_file", "reconstituted_genesets_file", "tissue_expression_file", "tissue_mapping_file",
        "depict_gene_annotation_file", "background_data_path", "go_mapping_file", "mgi_mapping_file",
        "inweb_mapping_file", "eqtl_mapping_file", "eqtl_file"]
for sec in cp.sections():
    for k, v in cp.items(sec):
        if k in keys:
            if not os.path.exists(os.path.join(bundle, v.strip())):
                miss.append(f"{k}={v.strip()}")
        if k == "genotype_data_plink_prefix":
            for ext in (".bed", ".bim", ".fam"):
                if not os.path.exists(os.path.join(bundle, v.strip() + ext)):
                    miss.append(v.strip() + ext)
        if k == "gwas_summary_statistics_file":
            if not os.path.exists(os.path.join(bundle, "example", os.path.basename(v.strip()))):
                miss.append(v.strip())
check(f"files referenced by {os.path.relpath(cfgs[0], root)} exist in bundle", "0 missing", f"{len(miss)} missing {miss}", not miss)


# 5. tools
def ver(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    return (r.stdout + r.stderr).strip().splitlines()[0]


t = os.path.join(root, "tools")
for name, cmd, exp in [
    ("PLINK 1.9", [os.path.join(t, "plink1.9", "plink.exe"), "--version"], "PLINK v1.90b7.2"),
    ("PLINK 2.0", [os.path.join(t, "plink2", "plink2.exe"), "--version"], "PLINK v2.0.0-b.1.4"),
    ("Java", [os.path.join(t, "jdk", "jdk8u512-b09", "bin", "java.exe"), "-version"], "1.8.0_512"),
    ("Python", [sys.executable, "--version"], "Python 3.11"),
]:
    v = ver(cmd)
    check(f"{name} runs and reports version", exp, v, exp in v)

with open(os.path.join(root, "logs", "p0_verify.tsv"), "w", newline="\n") as f:
    f.write("check\texpected\tobserved\tresult\n")
    for r in rows:
        f.write("\t".join(map(str, r)) + "\n")
