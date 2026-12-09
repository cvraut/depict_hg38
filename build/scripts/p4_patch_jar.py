"""Phase 4: patch DEPICT's Java gene-prioritization limit of 5,000 genes in loci (found 2026-11-18).

Original bug (original/depict/src/java/src/depict/PerformPathwayAnalysisSusceptibilityLoci.java:774):
    int nrRepsYDim = 5000;  double[][] repPValues = new double[nrReps][nrRepsYDim];
stores one null p-value per gene in loci and repetition. With more than 5,000 genes in the loci (e.g. ~3,700 loci at
association_pvalue_cutoff 0.05) Java throws ArrayIndexOutOfBoundsException: 5000 (line 1226/1229), and the JVM then
never exits (its thread pool is not shut down).
Patch: the single `sipush 5000` in that class (bytecode offset 5487, the nrRepsYDim initialiser) becomes
`sipush 20000` (> 19,987 DEPICT genes; same size as the existing nrRepsOutsideYDim array). Same instruction length,
nothing else changes. Results below 5,000 genes are unchanged: unused slots hold 1.01 and are never counted as <= a
P value (the FDR loop compares repPValues <= pValues, P <= 1).
Builds depict/src/java/dist/Depict.jar from the pristine original/depict/src/java/dist/Depict.jar (re-run safe) and
checks with javap that exactly that constant changed.
Usage: python -P -E scripts/p4_patch_jar.py <project_root>        Log: logs/p4_patch_jar.md
"""
import hashlib, os, re, shutil, subprocess, sys, tempfile

root = sys.argv[1]
J = os.path.join(root, "tools", "jdk", "jdk8u512-b09", "bin")
ORIG = os.path.join(root, "original", "depict", "src", "java", "dist", "Depict.jar")
OUT = os.path.join(root, "depict", "src", "java", "dist", "Depict.jar")
CLS = "depict/PerformPathwayAnalysisSusceptibilityLoci.class"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
assert md5(ORIG) == "8cdd9509ad7c8a8001a6922cebccc096", "unexpected original jar"

w = tempfile.mkdtemp(dir=os.path.join(root, "work"))
try:
    shutil.copy(ORIG, os.path.join(w, "Depict.jar"))
    subprocess.run([os.path.join(J, "jar.exe"), "xf", "Depict.jar", CLS], cwd=w, check=True)
    p = os.path.join(w, CLS); d = bytearray(open(p, "rb").read())
    old, new = bytes([0x11, 0x13, 0x88]), bytes([0x11, 0x4E, 0x20])      # sipush 5000 -> sipush 20000
    hits = [m.start() for m in re.finditer(re.escape(old), d)]
    assert len(hits) == 1, hits
    before = subprocess.run([os.path.join(J, "javap.exe"), "-c", "-p", p], capture_output=True, text=True).stdout
    d[hits[0]:hits[0] + 3] = new; open(p, "wb").write(d)
    after = subprocess.run([os.path.join(J, "javap.exe"), "-c", "-p", p], capture_output=True, text=True).stdout
    diff = [(a, b) for a, b in zip(before.splitlines(), after.splitlines()) if a != b]
    assert len(before.splitlines()) == len(after.splitlines()) and len(diff) == 1, diff
    assert "sipush        5000" in diff[0][0] and "sipush        20000" in diff[0][1], diff
    subprocess.run([os.path.join(J, "jar.exe"), "uf", "Depict.jar", CLS], cwd=w, check=True)
    shutil.copy(os.path.join(w, "Depict.jar"), OUT)
finally:
    shutil.rmtree(w, ignore_errors=True)
with open(os.path.join(root, "logs", "p4_patch_jar.md"), "w", newline="\n") as fh:
    fh.write("# Depict.jar patch: gene-prioritization limit 5,000 -> 20,000 genes (scripts/p4_patch_jar.py)\n\n"
             f"- original jar MD5 {md5(ORIG)} (original/, untouched)\n- patched working jar MD5 {md5(OUT)} (depict/src/java/dist/Depict.jar)\n"
             f"- class {CLS}: byte offset {hits[0]} in the class file; javap difference (the only one):\n"
             f"  - before: `{diff[0][0].strip()}`\n  - after:  `{diff[0][1].strip()}`\n")
print(open(os.path.join(root, "logs", "p4_patch_jar.md")).read())
