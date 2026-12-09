"""Make DEPICT's Java step reproducible with an optional fixed random seed (user request 2026-11-24).

Why: DEPICT draws null loci at random with Math.random() (unseeded): 500 permutation sets give the mean and SD that turn
each gene set / tissue / gene score into a nominal P value, and 50 repetitions give the FDR. Two identical runs
therefore differ slightly in P values and FDR bins.

What: java -Ddepict.seed=<integer> -jar Depict.jar ... makes a run exactly reproducible. Without the property the
behaviour is as before (a new random stream per run). Two changes, built on the Phase 4 jar (5,000 -> 20,000 patch):
  1. depict/PerformPathwayAnalysisSusceptibilityLoci.class: the shipped class was not compiled from any source we have
     (the repo source and the rel194 bundle source both differ from it), so it is patched, not rebuilt. Its single
     constant-pool Methodref java/lang/Math.random()D gets a new class, depict/DepictRandom, appended to the constant
     pool: every Math.random() call (null-locus draws, main thread only) now calls DepictRandom.random(), which has
     the same signature. No instruction changes; javap must show only those call targets changed.
  2. depict/PerformNetworkAnalysisSusceptibilityLociPermutationTask.class: recompiled from the repo source (which
     compiles to exactly the shipped class, checked here) after one edit: its Math.random() call, made from worker
     threads in a run-dependent order, now uses a per-task java.util.Random from DepictRandom.forTask(...).
  3. depict/DepictRandom.class: new (depict/src/java/src/depict/DepictRandom.java).
Compiled for Java 6 class files (major 50), like the shipped jar.

Usage: python -P -E scripts/p5_seed_jar.py            Log: logs/p5_seed_jar.md (re-run safe: starts from original/)
"""
import hashlib, os, re, shutil, struct, subprocess, sys, tempfile, zipfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
J = os.path.join(ROOT, "tools", "jdk", "jdk8u512-b09", "bin")
OUT = os.path.join(ROOT, "depict", "src", "java", "dist", "Depict.jar")
LIB = os.path.join(ROOT, "depict", "src", "java", "dist", "lib")
SRC = os.path.join(ROOT, "depict", "src", "java", "src", "depict")
MAIN = "depict/PerformPathwayAnalysisSusceptibilityLoci.class"
TASK = "depict/PerformNetworkAnalysisSusceptibilityLociPermutationTask.class"
RAND = "depict/DepictRandom.class"
md5 = lambda b: hashlib.md5(b).hexdigest()
log_lines = ["# Depict.jar: optional fixed random seed (scripts/p5_seed_jar.py)", ""]


def log(s=""):
    print(s, flush=True); log_lines.append(s)


def run(cmd, **kw):
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode:
        sys.exit(f"failed: {cmd}\n{r.stdout}\n{r.stderr}")
    return r.stdout


def javap(path):
    out = run([os.path.join(J, "javap.exe"), "-c", "-p", path])
    return [re.sub(r"#\d+(, *\d+)?", "", l) for l in out.splitlines()]


# ---- constant pool helpers (class file format, JVMS 4.4)
SIZES = {7: 2, 8: 2, 3: 4, 4: 4, 9: 4, 10: 4, 11: 4, 12: 4, 15: 3, 16: 2, 18: 4, 5: 8, 6: 8}


def read_pool(d):
    n = struct.unpack(">H", d[8:10])[0]
    pos, i, pool = 10, 1, {}
    while i < n:
        tag = d[pos]
        if tag == 1:
            ln = struct.unpack(">H", d[pos + 1:pos + 3])[0]
            pool[i] = (tag, pos, d[pos + 3:pos + 3 + ln].decode("utf-8")); pos += 3 + ln
        else:
            pool[i] = (tag, pos, bytes(d[pos + 1:pos + 1 + SIZES[tag]])); pos += 1 + SIZES[tag]
        i += 2 if tag in (5, 6) else 1
    return n, pos, pool


def patch_main(d):
    n, end, pool = read_pool(d)
    utf = lambda i: pool[i][2]
    cls_name = lambda i: utf(struct.unpack(">H", pool[i][2][:2])[0])
    refs = []
    for i, (tag, pos, b) in pool.items():
        if tag == 10:
            ci, nti = struct.unpack(">HH", b)
            ni, ti = struct.unpack(">HH", pool[nti][2])
            if cls_name(ci) == "java/lang/Math" and utf(ni) == "random" and utf(ti) == "()D":
                refs.append((i, pos))
    assert len(refs) == 1, f"expected one Math.random Methodref, found {refs}"
    name = b"depict/DepictRandom"
    new_utf, new_cls = n, n + 1
    add = bytes([1]) + struct.pack(">H", len(name)) + name + bytes([7]) + struct.pack(">H", new_utf)
    out = bytearray(d[:end]) + add + bytearray(d[end:])
    out[8:10] = struct.pack(">H", n + 2)
    mpos = refs[0][1]
    out[mpos + 1:mpos + 3] = struct.pack(">H", new_cls)            # Methodref.class_index -> depict/DepictRandom
    return bytes(out)


def main():
    log(f"run: {__import__('datetime').datetime.now():%Y-%m-%d %H:%M}")
    # 1. the Phase 4 jar (5,000 -> 20,000 genes patch) as committed in 6e98787 (p4_patch_jar.py re-packs with new
    #    timestamps, so the committed blob is used to keep the base byte-identical)
    base = subprocess.run(["git", "-C", ROOT, "show", "6e98787:depict/src/java/dist/Depict.jar"], capture_output=True).stdout
    assert md5(base) == "3889e036e0a59fa6202ab98ba999fcb8", "unexpected Phase 4 jar"
    log(f"- base: Phase 4 jar MD5 {md5(base)} (git 6e98787, scripts/p4_patch_jar.py)")
    w = tempfile.mkdtemp(dir=os.path.join(ROOT, "work"))
    try:
        basejar = os.path.join(w, "base.jar"); open(basejar, "wb").write(base)
        with zipfile.ZipFile(basejar) as z:
            entries = [(i, z.read(i.filename)) for i in z.infolist()]
        orig = {i.filename: b for i, b in entries}
        for rel in (MAIN, TASK):
            p = os.path.join(w, "orig", rel); os.makedirs(os.path.dirname(p), exist_ok=True); open(p, "wb").write(orig[rel])
        # 2. compile DepictRandom + task (Java 6 class files, like the jar); first check the unedited task source matches
        cp = ";".join([basejar] +[os.path.join(LIB, f) for f in sorted(os.listdir(LIB))])
        jc = lambda dest, files: os.makedirs(dest, exist_ok=True) or run([os.path.join(J, "javac.exe"), "-nowarn", "-source", "1.6", "-target", "1.6",
                                      "-encoding", "ISO-8859-1", "-cp", cp, "-d", dest] + files)
        pristine_task = os.path.join(ROOT, "original", "depict", "src", "java", "src", "depict",
                                     "PerformNetworkAnalysisSusceptibilityLociPermutationTask.java")
        tdir = os.path.join(w, "pristine_src", "depict"); os.makedirs(tdir)
        shutil.copy(pristine_task, tdir)
        jc(os.path.join(w, "pristine"), [os.path.join(tdir, os.path.basename(pristine_task))])
        same = javap(os.path.join(w, "pristine", TASK)) == javap(os.path.join(w, "orig", TASK))
        assert same, "repo task source does not compile to the shipped class"
        log("- check: unedited repo source of the permutation task compiles to the shipped class (javap identical)")
        jc(os.path.join(w, "new"), [os.path.join(SRC, "DepictRandom.java"),
                                    os.path.join(SRC, "PerformNetworkAnalysisSusceptibilityLociPermutationTask.java")])
        new_task = open(os.path.join(w, "new", TASK), "rb").read()
        new_rand = open(os.path.join(w, "new", RAND), "rb").read()
        # 3. patch the main class constant pool
        new_main = patch_main(orig[MAIN])
        pm = os.path.join(w, "patched", MAIN); os.makedirs(os.path.dirname(pm)); open(pm, "wb").write(new_main)
        a, b = javap(os.path.join(w, "orig", MAIN)), javap(pm)
        assert len(a) == len(b), "instruction listing changed length"
        diff = [(x, y) for x, y in zip(a, b) if x != y]
        assert diff and all("java/lang/Math.random:()D" in x and "depict/DepictRandom.random:()D" in y for x, y in diff), diff[:3]
        log(f"- main class: {len(diff)} call sites Math.random() -> DepictRandom.random(); no other javap difference")
        ta, tb = javap(os.path.join(w, "orig", TASK)), javap(os.path.join(w, "new", TASK))
        log(f"- permutation task: recompiled with a per-task Random ({len(tb) - len(ta):+d} javap lines)")
        # 4. write the jar: same entries and order, two replaced, one added
        tmp = os.path.join(w, "Depict.jar")
        with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
            for info, data in entries:
                data = {MAIN: new_main, TASK: new_task}.get(info.filename, data)
                z.writestr(info, data)
            z.writestr(zipfile.ZipInfo(RAND, date_time=entries[-1][0].date_time), new_rand)
        shutil.copy(tmp, OUT)
    finally:
        shutil.rmtree(w, ignore_errors=True)
    log(f"- output: depict/src/java/dist/Depict.jar MD5 {md5(open(OUT, 'rb').read())}")
    open(os.path.join(ROOT, "logs", "p5_seed_jar.md"), "w", encoding="utf-8", newline="\n").write("\n".join(log_lines) + "\n")


if __name__ == "__main__":
    main()
