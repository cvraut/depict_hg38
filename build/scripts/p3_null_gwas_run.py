"""Phase 3 orchestrator for the 500 EUR-503 null GWAS (scripts/p3_null_gwas.py).

- copies the panel .bed to SSD (work/bed_cache) once; builds the compact variant tables (prep) once
- runs up to W workers (groups of G phenotypes) writing to SSD staging (work/null_stage); a worker starts only if
  free RAM > 2.5 GB
- this process is the only writer to E:: finished groups are moved there one file at a time
  -> <E>/data_hg38/maf{X}/null_gwas/eur503_null_{i}.tab.gz
Re-run safe (skips phenotypes whose three files are on E:). Single instance (lock). Log: logs/p3_null_gwas_run.log
Usage: python -P -E scripts/p3_null_gwas_run.py <project_root> <E_root> [workers=3] [group=10]
"""
import os, shutil, subprocess, sys, time

root, E = os.path.abspath(sys.argv[1]), sys.argv[2]
W = int(sys.argv[3]) if len(sys.argv) > 3 else 3
G = int(sys.argv[4]) if len(sys.argv) > 4 else 10
MAFS = ("0.01", "0.001", "0.0001")
PY = [sys.executable, "-P", "-E", os.path.join(root, "scripts", "p3_null_gwas.py")]
PREP = os.path.join(root, "work", "null_prep"); STG = os.path.join(root, "work", "null_stage")
CACHE = os.path.join(root, "work", "bed_cache"); LOCK = os.path.join(root, "work", "p3_null_gwas_run.lock")
LOG = open(os.path.join(root, "logs", "p3_null_gwas_run.log"), "a", newline="\n")
for d in (PREP, STG, CACHE):
    os.makedirs(d, exist_ok=True)


def say(*a):
    s = time.strftime("%Y-%m-%d %H:%M:%S ") + " ".join(map(str, a)); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()


def free_mb():
    out = subprocess.run(["powershell.exe", "-NoProfile", "-Command",
                          "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1KB)"], capture_output=True, text=True).stdout
    return int("".join(ch for ch in out if ch.isdigit()) or 0)


def retry(fn, *a, tries=10):
    for i in range(tries):
        try:
            return fn(*a)
        except PermissionError:
            if i == tries - 1:
                raise
            time.sleep(10)


if os.path.exists(LOCK):
    pid = int(open(LOCK).read().strip() or 0)
    if str(pid) in subprocess.run(["tasklist", "/FI", f"PID eq {pid}"], capture_output=True, text=True).stdout:
        sys.exit(f"another instance is running (pid {pid})")
open(LOCK, "w").write(str(os.getpid()))

src = os.path.join(E, "data_hg38", "genotypes", "EUR503_1kG30x_GRCh38.bed"); dst = os.path.join(CACHE, os.path.basename(src))
if not os.path.exists(dst) or os.path.getsize(dst) != os.path.getsize(src):
    say("copying .bed to SSD"); shutil.copyfile(src, dst + ".tmp"); os.replace(dst + ".tmp", dst)
if not os.path.exists(os.path.join(PREP, "idcat.npy")):
    say("prep"); subprocess.run(PY[:4] + ["prep", root, E, PREP], check=True)


def final(m, i):
    return os.path.join(E, "data_hg38", f"maf{m}", "null_gwas", f"eur503_null_{i}.tab.gz")


groups = [(a, min(500, a + G - 1)) for a in range(1, 501, G)]
groups = [g for g in groups if not all(os.path.exists(final(m, i)) for m in MAFS for i in range(g[0], g[1] + 1))]
say(f"{len(groups)} groups of up to {G} phenotypes to run, {W} workers")
running = {}; failed = []
while groups or running:
    while groups and len(running) < W and free_mb() > 2500:
        g = groups.pop(0)
        lg = open(os.path.join(root, "logs", f"p3_null_gwas_worker_{g[0]}.log"), "w", newline="\n")
        running[g] = (subprocess.Popen(PY[:4] + ["run", root, E, PREP, STG, str(g[0]), str(g[1])], stdout=lg, stderr=subprocess.STDOUT), lg)
        say(f"start {g}")
        time.sleep(20)
    time.sleep(30)
    for g, (p, lg) in list(running.items()):
        if p.poll() is None:
            continue
        lg.close(); del running[g]
        if p.returncode != 0:
            say(f"FAILED {g} rc={p.returncode} (see logs/p3_null_gwas_worker_{g[0]}.log)"); failed.append(g); continue
        for m in MAFS:
            os.makedirs(os.path.dirname(final(m, 1)), exist_ok=True)
            for i in range(g[0], g[1] + 1):
                s = os.path.join(STG, f"maf{m}", "null_gwas", f"eur503_null_{i}.tab.gz")
                retry(shutil.copyfile, s, final(m, i) + ".tmp"); retry(os.replace, final(m, i) + ".tmp", final(m, i)); retry(os.remove, s)
        say(f"moved {g} to the data root")
say("ALL DONE" if not failed else f"DONE WITH FAILURES {failed}")
os.remove(LOCK)
