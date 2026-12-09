"""Set up DEPICT-GRCh38 after unzipping the Zenodo files (run once; re-run after moving the folder).

Run from the install folder with the bundled Python:
    DEPICT_desktop\\python\\python.exe -E -s DEPICT_desktop\\scripts\\setup_install.py [--verify] [--with-bed] [--selftest]

What it does:
  1. checks that the files of every installed part are present (MANIFEST.sha256 in the install folder) and reports
     which MAF data sets are installed; --verify also checks every SHA-256 (reads ~9 GB, a few minutes);
  2. writes DEPICT_desktop/config_hg38_template.cfg from config_hg38_template.cfg.in with this folder's paths;
  3. makes the LD panel .bim from the shipped .pgen/.pvar with PLINK2 (byte-identical to the one used to build the
     data; checked against MANIFEST.sha256). --with-bed also writes the .bed/.fam, needed only for the PLINK 1.9
     clumping engine and for rebuilding the data (BUILD_DATA.md);
  4. creates the background folders DEPICT fills on demand;
  5. --selftest: runs the bundled example (49 LDL lead SNPs from Teslovich 2010 in hg19, lifted to GRCh38; example gene sets; MAF 0.01; EUR-503
     nulls; seed 1) through the desktop app's engine and compares the result tables with the reference shipped in
     selftest_reference/ (identical bytes expected). Takes ~15-20 min the first time (it builds the background loci).
Log: setup_install.log in the install folder.
"""
import argparse, hashlib, os, re, subprocess, sys, time

APP = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))          # .../depict_hg38/DEPICT_desktop
TOP = os.path.dirname(APP)                                                   # .../depict_hg38
DATA = os.path.join(TOP, "data_hg38")
GENO = os.path.join(DATA, "genotypes", "EUR503_1kG30x_GRCh38")
PLINK2 = os.path.join(APP, "tools", "plink2", "plink2.exe")
MAFS = ("0.01", "0.001", "0.0001")
LOG = open(os.path.join(TOP, "setup_install.log"), "a", encoding="utf-8")


def say(s=""):
    print(s, flush=True); LOG.write(s + "\n"); LOG.flush()


def fail(s):
    say("ERROR: " + s); sys.exit(1)


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def manifest():
    """MANIFEST.sha256 lines: <sha256>  <size>  <part>  <relative path> (part 'generated' = made by this script)."""
    p = os.path.join(TOP, "MANIFEST.sha256")
    if not os.path.isfile(p):
        fail(f"{p} not found: unzip depict_hg38_software_*.zip into the same folder as the other zips")
    rows = []
    for line in open(p, encoding="utf-8"):
        if line.strip() and not line.startswith("#"):
            h, size, part, rel = line.rstrip("\n").split("  ", 3)
            rows.append((h, int(size), part, rel))
    return rows


def check_files(rows, verify):
    parts = {}
    for h, size, part, rel in rows:
        if part == "generated":
            continue
        p = os.path.join(TOP, rel)
        st = parts.setdefault(part, {"n": 0, "missing": 0, "bad": 0})
        st["n"] += 1
        if not os.path.isfile(p):
            st["missing"] += 1
        elif os.path.getsize(p) != size or (verify and sha256(p) != h):
            st["bad"] += 1
            say(f"  differs from the manifest: {rel}")
    for part, st in sorted(parts.items()):
        state = ("installed" if not st["missing"] and not st["bad"] else
                 "NOT installed" if st["missing"] == st["n"] else
                 f"INCOMPLETE ({st['missing']} missing, {st['bad']} differ)")
        say(f"  {part:16s} {st['n']:6d} files  {state}")
    for need in ("software", "runtime_win64", "data_common"):
        if need not in parts or parts[need]["missing"] or parts[need]["bad"]:
            fail(f"part '{need}' is required; unzip depict_hg38_{need}_*.zip into {TOP}")
    for part, st in parts.items():
        if st["bad"] or 0 < st["missing"] < st["n"]:
            fail(f"part '{part}' is incomplete or damaged; unzip it again")
    return [m for m in MAFS if f"data_maf{m}" in parts and not parts[f"data_maf{m}"]["missing"]]


def write_config():
    s = open(os.path.join(APP, "config_hg38_template.cfg.in"), encoding="utf-8").read()
    s = s.replace("@DATA@", DATA.replace("\\", "/")).replace("@APP@", APP.replace("\\", "/"))
    s = s.replace("@RESULTS@", os.path.join(os.path.expanduser("~"), "Documents", "DEPICT_results").replace("\\", "/"))
    if re.search(r"@[A-Z]+@", s):
        fail("unfilled placeholder in config_hg38_template.cfg.in")
    open(os.path.join(APP, "config_hg38_template.cfg"), "w", encoding="utf-8", newline="\n").write(s)
    say(f"  wrote DEPICT_desktop/config_hg38_template.cfg (data: {DATA})")


def make_panel_files(rows, with_bed):
    want = {os.path.basename(rel): h for h, _, part, rel in rows if part == "generated"}
    todo = [".bim"] + ([".bed", ".fam"] if with_bed else [])
    if all(os.path.isfile(GENO + e) and os.path.getsize(GENO + e) > 0 for e in todo):
        say("  LD panel files present: " + ", ".join(os.path.basename(GENO) + e for e in todo))
    else:
        cmd = [PLINK2, "--pfile", GENO, "--make-bed" if with_bed else "--make-just-bim", "--threads", "4",
               "--memory", "4000", "--out", GENO]
        say("  " + " ".join(cmd))
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode:
            fail("PLINK2 failed:\n" + r.stdout[-2000:] + r.stderr[-2000:])
    for e in todo:
        name = os.path.basename(GENO) + e
        if name in want:
            if sha256(GENO + e) != want[name]:
                fail(f"{name} differs from the one the data were built with (MANIFEST.sha256)")
            say(f"  {name}: SHA-256 matches the reference")


def selftest():
    sys.path.insert(0, os.path.join(APP, "app"))
    from depict_app import engine as E
    ref = os.path.join(APP, "selftest_reference")
    label = "selftest_example"
    out = os.path.join(TOP, "selftest", label)
    t = E.parse_file(os.path.join(APP, "app", "example", "example_snps_hg19.txt"))
    call = E.detect_build(t)
    say(f"  build detected: {call.build} ({call.note})")
    o = E.Options(label=label, out_dir=out, cutoff="5e-8", genesets="example", nulls="eur", maf="0.01", threads=4,
                  seed="1", perms=500, reps=50)
    E.check_options(o)
    p = E.prepare(t, call.build, o); p.call = call
    run = E.Run(p, o)
    t0 = time.time(); last = ""
    while True:
        st = run.poll()
        if st["done"]:
            break
        msg = " | ".join(f"{s.title}: {s.state}" for s in run.stages)
        if msg != last:
            say(f"  [{time.time() - t0:5.0f} s] {msg}"); last = msg
        time.sleep(10)
    if st.get("error"):
        fail(f"self-test run failed: {st['error'][:800]} (log: {run.log})")
    bad = 0
    for suf in ("loci.txt", "geneprioritization.txt", "genesetenrichment.txt", "tissueenrichment.txt"):
        a, b = os.path.join(out, f"{label}_{suf}"), os.path.join(ref, f"{label}_{suf}")
        same = os.path.isfile(a) and open(a, "rb").read() == open(b, "rb").read()
        bad += not same
        say(f"  {suf:28s} {'identical to the reference' if same else 'DIFFERS from the reference'}")
    if bad:
        fail(f"self-test: {bad} result table(s) differ from selftest_reference/ (results in {out})")
    say(f"  self-test passed in {time.time() - t0:.0f} s; results and tissue plot in {out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--verify", action="store_true", help="check the SHA-256 of every file (slow)")
    ap.add_argument("--with-bed", action="store_true", help="also write the PLINK 1 .bed/.fam of the LD panel (2.9 GB)")
    ap.add_argument("--selftest", action="store_true", help="run the bundled example and compare with the reference")
    a = ap.parse_args()
    say(f"\n===== setup {time.strftime('%Y-%m-%d %H:%M:%S')} in {TOP}")
    if sys.version_info[:2] != (3, 11):
        say(f"  note: running with Python {sys.version.split()[0]}; the tested one is DEPICT_desktop/python (3.11.9)")
    rows = manifest()
    say("1. files" + (" (with SHA-256)" if a.verify else " (presence and size; --verify for SHA-256)"))
    mafs = check_files(rows, a.verify)
    if not mafs:
        fail("no MAF data set installed: unzip at least depict_hg38_data_maf0.01_*.zip")
    say(f"  MAF data sets installed: {', '.join(mafs)}")
    say("2. config template"); write_config()
    say("3. LD panel"); make_panel_files(rows, a.with_bed)
    say("4. background folders")
    for m in mafs:
        os.makedirs(os.path.join(DATA, f"maf{m}", "backgrounds"), exist_ok=True)
    if os.path.isdir(os.path.join(DATA, "maf0.01", "null_gwas_dgi")):
        os.makedirs(os.path.join(DATA, "maf0.01", "backgrounds_dgi"), exist_ok=True)
    say("  ok")
    if a.selftest:
        if "0.01" not in mafs:
            fail("the self-test needs the MAF 0.01 data set")
        say("5. self-test"); selftest()
    say("Setup complete. Start the app with DEPICT_desktop\\DEPICT_desktop.bat; command line: see INSTALL.md.")


if __name__ == "__main__":
    main()
