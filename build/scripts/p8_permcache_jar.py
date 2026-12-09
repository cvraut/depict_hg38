"""Speed up DEPICT's gene set / tissue enrichment: cache the background (permutation) z-scores (user request 2026-12-03).

Why: for every gene set / tissue, DEPICT turns the score of the real loci into a P value with the mean and SD of the same
score over nr_permutations random null-locus sets. Those null sets and the gene set matrix are identical in the real
analysis and in each of the nr_repititions FDR repetitions, yet the main class recomputes all of them nr_repititions + 1
times. depict/PerformPathwayAnalysisSusceptibilityLociPermutationTask now caches each (permutation, gene set) value the
first time and returns the same double afterwards, so results are bit-identical and that work drops to 1/(reps + 1).
Gene prioritization is unchanged (its null depends on the genes of each repetition's loci, so nothing repeats).

What: recompiles only that task class from the repo source (the unedited source compiles to the shipped class; checked
2026-12-03) and replaces it, plus its new inner class, in depict/src/java/dist/Depict.jar. Everything else in the jar
(the bytecode-patched main class, the seed support of scripts/p5_seed_jar.py) is copied unchanged.
-Ddepict.permcache=false switches the cache off; it also switches off when it would need > 40% of the Java heap.

Usage: python -P -E scripts/p8_permcache_jar.py       Log: logs/p8_permcache_jar.md
The jar before this change is kept as work/p8_permcache/Depict_before_permcache.jar (re-run safe: always builds from it).
"""
import hashlib, os, shutil, subprocess, sys, tempfile, zipfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
J = os.path.join(ROOT, "tools", "jdk", "jdk8u512-b09", "bin")
JAR = os.path.join(ROOT, "depict", "src", "java", "dist", "Depict.jar")
LIB = os.path.join(ROOT, "depict", "src", "java", "dist", "lib")
SRC = os.path.join(ROOT, "depict", "src", "java", "src", "depict", "PerformPathwayAnalysisSusceptibilityLociPermutationTask.java")
WORK = os.path.join(ROOT, "work", "p8_permcache"); os.makedirs(WORK, exist_ok=True)
BEFORE = os.path.join(WORK, "Depict_before_permcache.jar")
EXPECT_BEFORE = "e774dd1a09e85e454798ee91dfce8818"          # seed jar of scripts/p5_seed_jar.py
PREFIX = "depict/PerformPathwayAnalysisSusceptibilityLociPermutationTask"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
lines = ["# Depict.jar: cached permutation z-scores for gene set / tissue enrichment (scripts/p8_permcache_jar.py)", ""]
def log(s=""): print(s, flush=True); lines.append(s)

if not os.path.exists(BEFORE):
    if md5(JAR) != EXPECT_BEFORE:
        sys.exit(f"{JAR} is not the expected seed jar ({md5(JAR)}); refusing to build on an unknown jar")
    shutil.copy2(JAR, BEFORE)
log(f"run: {__import__('datetime').datetime.now():%Y-%m-%d %H:%M}")
log(f"- base: {os.path.relpath(BEFORE, ROOT)} MD5 {md5(BEFORE)}")
with tempfile.TemporaryDirectory() as w:
    cp = os.pathsep.join([BEFORE] + [os.path.join(LIB, f) for f in os.listdir(LIB) if f.endswith(".jar")])
    r = subprocess.run([os.path.join(J, "javac.exe"), "-nowarn", "-source", "1.6", "-target", "1.6", "-cp", cp, "-d", w, SRC],
                       capture_output=True, text=True)
    if r.returncode:
        sys.exit("javac failed:\n" + r.stdout + r.stderr)
    new = {}
    for dp, _, fs in os.walk(os.path.join(w, "depict")):
        for f in fs:
            new["depict/" + f] = open(os.path.join(dp, f), "rb").read()
    log(f"- compiled: {', '.join(sorted(new))}")
    tmp = JAR + ".tmp"
    with zipfile.ZipFile(BEFORE) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for it in zin.infolist():
            if it.filename.startswith(PREFIX) and it.filename.endswith(".class"):
                continue                                    # replaced below
            zout.writestr(it, zin.read(it.filename))
        for name, data in sorted(new.items()):
            zout.writestr(name, data)
    os.replace(tmp, JAR)
log(f"- output: {os.path.relpath(JAR, ROOT)} MD5 {md5(JAR)}")
open(os.path.join(ROOT, "logs", "p8_permcache_jar.md"), "a", encoding="utf-8").write("\n".join(lines) + "\n\n")
