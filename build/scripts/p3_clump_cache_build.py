"""Phase 3: precompute the PLINK2 clump caches (depict_library.get_null_clumps) for every null GWAS set and r^2 mode,
so DEPICT runs build background loci for any N without running PLINK (except for N needing p1 > 0.0625).

Sets: EUR-503 null GWAS for MAF 0.01 / 0.001 / 0.0001 and the DGI null GWAS mapped to GRCh38 (MAF 0.01); r^2 modes
phased and unphased; clumping --clump-kb 500 --clump-r2 0.1 (DEPICT defaults) on the EUR-503 panel (.pgen read from
an SSD copy in work/bed_cache with the same basename, so cache directory names equal the ones DEPICT uses with E:).

E: is a USB SMR disk that returned I/O errors on 2026-11-15 (chkdsk /spotfix repaired 4 directory indexes; an
unreadable sector sat in a Recycle Bin index). So only the main process touches E:, one file at a time: it copies a
null GWAS file to the SSD stage (work/cache_stage), W workers clump it there (both modes), and the main process writes
each finished cache file to E: right away and deletes the SSD copy (C: never accumulates caches). Watchdog: the build
stops at the first new Windows 'disk' hardware/paging error event (154/51) or E: I/O error; IO-retried warnings (153)
are logged only; it pauses if C: < 28 GB free.
Re-run safe: (set, null) pairs whose two cache files exist on E: or on the stage are skipped.
Usage: python -P -E scripts/p3_clump_cache_build.py <project_root> <E_root> [workers=3] [build|publish]
  build (default): as above
  publish: copy any caches left on the stage to E: one file at a time with read-back
       (internal) ... --worker <stage null prefix> <i>
"""
import os, shutil, subprocess, sys, time
root, E = os.path.abspath(sys.argv[1]), sys.argv[2]
sys.path.insert(0, os.path.join(root, "depict", "src", "python"))
D = os.path.join(E, "data_hg38")
SETS = {"eur503_maf0.01": os.path.join(D, "maf0.01", "null_gwas", "eur503_null"),
        "eur503_maf0.001": os.path.join(D, "maf0.001", "null_gwas", "eur503_null"),
        "eur503_maf0.0001": os.path.join(D, "maf0.0001", "null_gwas", "eur503_null"),
        "dgi_maf0.01": os.path.join(D, "maf0.01", "null_gwas_dgi", "dgi_1kg_grch38_null")}
MODES = ("phased", "unphased")
# DGI null GWAS skipped on purpose (user decision 2026-11-16): the ORIGINAL hg19 files dgi_1kg_hg19_null_{57,69,71,171,182}
# contain negative P values (15,178 / 88,504 / 84,019 / 17,967 / 89,140 of 500,000 rows; e.g. -9.4e-17, -6.2e-7) that
# PLINK 1.9 and PLINK2 both reject. Original DEPICT skips them too ("PLINK problems with null GWAS ... ignoring"); its
# shipped backgrounds (data/backgrounds/nloci*) have 495 permutations, missing exactly these five.
SKIP = {"dgi_maf0.01": {57, 69, 71, 171, 182}}
PL2 = os.path.join(root, "tools", "plink2", "plink2.exe")
CACHE = os.path.join(root, "work", "bed_cache"); GENO = os.path.join(CACHE, "EUR503_1kG30x_GRCh38")
STAGE = os.path.join(root, "work", "cache_stage")
LOG = os.path.join(root, "logs", "p3_clump_cache_build.log")
LOCK = os.path.join(root, "work", "p3_clump_cache_build.lock")


def say(*a):
    s = time.strftime("%Y-%m-%d %H:%M:%S ") + " ".join(map(str, a)); print(s, flush=True)
    with open(LOG, "a", newline="\n") as f:
        f.write(s + "\n")


if "--worker" in sys.argv:
    k = sys.argv.index("--worker"); prefix, i = sys.argv[k + 1], int(sys.argv[k + 2])
    import depict_library as dl
    for mode in MODES:
        t = time.time()
        dl.set_clumping_engine("plink2", PL2, mode, 2500)
        cl = dl.get_null_clumps(prefix, i, 0.0625, GENO, 500, 0.1, "SNP", "P")
        say(f"{os.path.basename(os.path.dirname(prefix))} {mode} null {i}: {len(cl)} index variants at p1<=0.0625 ({time.time()-t:.0f}s)")
    sys.exit(0)

import depict_library as dl
MODE_ARG = sys.argv[4] if len(sys.argv) > 4 else "build"


def cache_paths(prefix, i):
    out = []
    for mode in MODES:
        dl.set_clumping_engine("plink2", PL2, mode, 2500)
        out.append(dl.clump_cache_file(prefix, i, GENO, 500, 0.1))
    return out                          # [(dir, file) phased, (dir, file) unphased]


def stage_prefix(name):
    return os.path.join(STAGE, name, os.path.basename(SETS[name]))


def notify(msg):
    try:
        subprocess.run([os.path.join(os.environ.get("APPDATA", ""), "Python", "Python311", "Scripts", "whecho.exe"), "-m", msg],
                       timeout=60, capture_output=True)
    except Exception:
        pass


if os.path.exists(LOCK):
    sys.exit(f"lock file {LOCK} exists (another build running?)")
open(LOCK, "w").write(str(os.getpid()))
try:
    W = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    if MODE_ARG == "publish":
        # Copy finished stage caches to E: one file at a time, verifying each copy by reading it back. Run only after the
        # E: volume has been checked/repaired (chkdsk). Stops at the first E: error.
        n = 0
        for name in SETS:
            for i in range(1, 501):
                for (sd, sf), (ed, ef) in zip(cache_paths(stage_prefix(name), i), cache_paths(SETS[name], i)):
                    if not os.path.isfile(sf):
                        continue
                    os.makedirs(ed, exist_ok=True)
                    shutil.copyfile(sf, ef + ".tmp"); os.replace(ef + ".tmp", ef)
                    with open(sf, "rb") as a, open(ef, "rb") as b:
                        if a.read() != b.read():
                            raise IOError(f"read-back mismatch {ef}")
                    n += 1; time.sleep(0.2)
        say(f"PUBLISHED {n} cache files to the data root (stage copies kept; delete work/cache_stage after a final check)")
        sys.exit(0)

    # build: one process touches E: (copy a null GWAS file to the SSD, write each finished cache file to E:), W workers
    # clump on the SSD copy. Watchdog: stop at the first new Windows 'disk' error event (51/153/154) or E: I/O error,
    # and pause while C: has < C_FLOOR_GB free.
    C_FLOOR_GB = 28
    T0 = time.strftime("%Y-%m-%dT%H:%M:%S")

    def disk_events():
        # Returns (hard, retried): hard = ids 51/154 (paging / hardware error) -> stop; retried = id 153 (IO retried and
        # completed) -> logged only (user decision 2026-11-16, after 3 recovered read retries stopped the 2026-11-15 run).
        ps = ("$e=@(Get-WinEvent -FilterHashtable @{LogName='System';ProviderName='disk';StartTime=[datetime]'%s'} "
              "-ErrorAction SilentlyContinue); \"$(@($e|?{$_.Id -ne 153}).Count) $(@($e|?{$_.Id -eq 153}).Count)\"" % T0)
        out = subprocess.run(["powershell", "-NoProfile", "-Command", ps], capture_output=True, text=True).stdout.split()
        return (int(out[0]), int(out[1])) if len(out) == 2 else (0, 0)

    for ext in (".pgen", ".pvar", ".psam"):
        if not os.path.exists(GENO + ext):
            sys.exit(f"missing SSD panel copy {GENO + ext}")
    todo = []
    for name, eprefix in SETS.items():
        for i in range(1, 501):
            if i in SKIP.get(name, ()):
                continue
            if not all(os.path.isfile(f) for _, f in cache_paths(eprefix, i)):
                todo.append((name, i))
    say("skipped on purpose (invalid P values in the original files, as in original DEPICT): "
        + "; ".join(f"{k} nulls {sorted(v)}" for k, v in SKIP.items()))
    say(f"build: {len(todo)} (set, null) pairs to do, {W} workers; caches written to the data root as they finish; C: floor {C_FLOOR_GB} GB")
    running, nfail, abort, n_pub, last_check, n_retry_seen = [], 0, None, 0, 0.0, 0

    def publish(name, i):
        global n_pub
        for (sd, sf), (ed, ef) in zip(cache_paths(stage_prefix(name), i), cache_paths(SETS[name], i)):
            if os.path.isfile(ef) and not os.path.isfile(sf):
                continue                                    # already on E: (earlier run)
            os.makedirs(ed, exist_ok=True)
            shutil.copyfile(sf, ef + ".tmp"); os.replace(ef + ".tmp", ef)
            if os.path.getsize(ef) != os.path.getsize(sf):
                raise OSError(f"size mismatch after copy {ef}")
            os.remove(sf); n_pub += 1

    # caches left on the stage by earlier runs go to E: first
    for name in SETS:
        for i in range(1, 501):
            if all(os.path.isfile(f) for _, f in cache_paths(stage_prefix(name), i)):
                publish(name, i)
                if (name, i) in todo:
                    todo.remove((name, i))
    say(f"published {n_pub} caches left on the stage; {len(todo)} pairs to do")
    while (todo and not abort) or running:
        if time.time() - last_check > 30:
            last_check = time.time(); ne, nr = disk_events()
            if nr > n_retry_seen:
                say(f"note: {nr} Windows disk IO-retried (153) warning(s) since start; continuing"); n_retry_seen = nr
            if ne:
                abort = f"{ne} new Windows disk error event(s) (51/154) on the system log"; say("ABORT", abort)
        while todo and not abort and len(running) < W:
            if shutil.disk_usage(root).free / 2**30 < C_FLOOR_GB:
                say(f"C: below {C_FLOOR_GB} GB free; waiting"); time.sleep(300); break
            name, i = todo[0]; eprefix = SETS[name]; sprefix = stage_prefix(name)
            os.makedirs(os.path.dirname(sprefix), exist_ok=True)
            src = dl.null_gwas_file(eprefix, i); dst = os.path.join(os.path.dirname(sprefix), os.path.basename(src))
            try:
                shutil.copyfile(src, dst + ".tmp"); os.replace(dst + ".tmp", dst)
            except OSError as e:
                abort = f"E: read failed on {src}: {e}"; say("ABORT", abort)
                if os.path.exists(dst + ".tmp"):
                    os.remove(dst + ".tmp")
                break
            todo.pop(0); time.sleep(1)
            err = open(os.path.join(root, "logs", f"p3_clump_cache_{name}_{i}.err"), "w")
            running.append((name, i, dst, err,
                            subprocess.Popen([sys.executable, "-P", "-E", __file__, root, E, "--worker", sprefix, str(i)],
                                             stdout=subprocess.DEVNULL, stderr=err)))
        time.sleep(5)
        for r in list(running):
            name, i, dst, errh, p = r
            if p.poll() is None:
                continue
            running.remove(r); errh.close()
            if p.returncode == 0:
                os.remove(errh.name)
                if not abort:
                    try:
                        publish(name, i)
                    except OSError as e:
                        abort = f"E: write failed for {name} null {i}: {e}"; say("ABORT", abort)
            else:
                nfail += 1; say(f"FAILED {name} null {i} (exit {p.returncode}); see {errh.name}")
            os.remove(dst)
    if abort:
        say(f"STOPPED: {abort}; {len(todo)} pairs left; {n_pub} cache files written to the data root this run")
        notify("DEPICT hg38: cache build STOPPED - " + abort[:160] + ". Unpublished caches stay in work/cache_stage.")
        sys.exit(2)
    say(f"ALL DONE ({nfail} failed); {n_pub} cache files written to the data root this run")
    notify(f"DEPICT hg38: clump-cache build done ({nfail} failed); caches on the data root.")
finally:
    os.remove(LOCK)
