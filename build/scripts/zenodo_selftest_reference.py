"""Make zenodo/selftest_reference/ from the bundled example (app/example/example_snps_hg19.txt) with exactly the
options of setup_install.py --selftest, using the lab app copy's engine and data. Re-runnable.
Usage: <lab app python> -E -s scripts/zenodo_selftest_reference.py
"""
import os, shutil, sys, time
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
APP = "R:/Speliotes-Lab/Chinmay/depict_hg38_data/DEPICT_desktop"
sys.path.insert(0, os.path.join(APP, "app"))
from depict_app import engine as E  # noqa: E402
label = "selftest_example"
out = os.path.join(ROOT, "work", "selftest_ref", label)
shutil.rmtree(out, ignore_errors=True)
t = E.parse_file(os.path.join(ROOT, "app", "example", "example_snps_hg19.txt"))
call = E.detect_build(t); print("build:", call.build, call.note, flush=True)
o = E.Options(label=label, out_dir=out, cutoff="5e-8", genesets="example", nulls="eur", maf="0.01", threads=4,
              seed="1", perms=500, reps=50)
E.check_options(o)
p = E.prepare(t, call.build, o); p.call = call
run = E.Run(p, o); t0 = time.time()
while not (st := run.poll())["done"]:
    time.sleep(10)
if st.get("error"):
    sys.exit(f"failed: {st['error'][:800]}")
ref = os.path.join(ROOT, "zenodo", "selftest_reference")
for f in os.listdir(ref):
    os.remove(os.path.join(ref, f))
for suf in ("loci.txt", "geneprioritization.txt", "genesetenrichment.txt", "tissueenrichment.txt"):
    shutil.copyfile(os.path.join(out, f"{label}_{suf}"), os.path.join(ref, f"{label}_{suf}"))
png = os.path.join(out, "plots", f"tissue_plot_{label}_genenetwork_multiplot.png")
shutil.copyfile(png, os.path.join(ref, os.path.basename(png)))
print(f"done in {time.time() - t0:.0f} s; {st.get('nloci')} loci; reference in {ref}")
