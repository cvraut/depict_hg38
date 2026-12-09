"""Make seeded DEPICT runs independent of the storage the background files are on (user request 2026-12-04).

Why: PerformPathwayAnalysisSusceptibilityLoci pools the background files (permutation*.txt.gz) in the order
File.listFiles() returns them, and the seeded null-locus draws (scripts/p5_seed_jar.py) pick from that pool. Local NTFS
disks list a folder alphabetically, but the lab NAS (R:) lists it in a different, name-hashed order, so the same seed
gave slightly different P values / FDR bins on R: than on C: (found 2026-12-04 while testing the Zenodo package;
listing orders in logs/background_order/). All seeded GRCh38 analyses so far used backgrounds on local NTFS.

What: the main class's single call dir.listFiles() becomes depict.DepictFiles.listFiles(dir), which returns the same
files sorted the way NTFS sorts names (depict/src/java/src/depict/DepictFiles.java). Results on NTFS are therefore
unchanged (checked by the package self-test, whose reference was made on NTFS) and any other storage gives the NTFS
results. The main class is not compiled from any source we have, so, as in p5_seed_jar.py, it is patched, not rebuilt:
four constant-pool entries are appended (class depict/DepictFiles, a NameAndType and the Methodref
listFiles:(Ljava/io/File;)[Ljava/io/File;) and the one call site changes from invokevirtual #<File.listFiles> to
invokestatic #<DepictFiles.listFiles> (same length, same stack effect: File in, File[] out). javap must show only that
line changed. Everything else in the jar (20k genes, seed, permutation cache) is copied unchanged.

Usage: python -P -E scripts/p10_sorted_listing_jar.py        Log: logs/p10_sorted_listing_jar.md
The jar before this change is kept as work/p10_sorted_listing/Depict_before_sorted.jar (re-run safe: builds from it).
"""
import datetime, hashlib, os, re, shutil, struct, subprocess, sys, tempfile, zipfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
J = os.path.join(ROOT, "tools", "jdk", "jdk8u512-b09", "bin")
JAR = os.path.join(ROOT, "depict", "src", "java", "dist", "Depict.jar")
LIB = os.path.join(ROOT, "depict", "src", "java", "dist", "lib")
SRC = os.path.join(ROOT, "depict", "src", "java", "src", "depict", "DepictFiles.java")
WORK = os.path.join(ROOT, "work", "p10_sorted_listing"); os.makedirs(WORK, exist_ok=True)
BEFORE = os.path.join(WORK, "Depict_before_sorted.jar")
EXPECT_BEFORE = "8897997b0bd4a5c50e76f8c0d004f9f1"          # permutation-cache jar of scripts/p8_permcache_jar.py
MAIN = "depict/PerformPathwayAnalysisSusceptibilityLoci.class"
md5 = lambda b: hashlib.md5(b).hexdigest()
lines = ["# Depict.jar: background files read in a fixed (NTFS) order (scripts/p10_sorted_listing_jar.py)", ""]


def log(s=""):
    print(s, flush=True); lines.append(s)


def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"failed: {cmd}\n{r.stdout}\n{r.stderr}")
    return r.stdout


def javap(path):
    return [re.sub(r"#\d+(, *\d+)?", "", l) for l in run([os.path.join(J, "javap.exe"), "-c", "-p", path]).splitlines()]


SIZES = {7: 2, 8: 2, 3: 4, 4: 4, 9: 4, 10: 4, 11: 4, 12: 4, 15: 3, 16: 2, 18: 4, 5: 8, 6: 8}


def read_pool(d):
    n = struct.unpack(">H", d[8:10])[0]
    pos, i, pool = 10, 1, {}
    while i < n:
        tag = d[pos]
        if tag == 1:
            ln = struct.unpack(">H", d[pos + 1:pos + 3])[0]
            pool[i] = (tag, d[pos + 3:pos + 3 + ln].decode("utf-8")); pos += 3 + ln
        else:
            pool[i] = (tag, bytes(d[pos + 1:pos + 1 + SIZES[tag]])); pos += 1 + SIZES[tag]
        i += 2 if tag in (5, 6) else 1
    return n, pos, pool


def patch_main(d):
    n, end, pool = read_pool(d)
    utf = lambda i: pool[i][1]
    cls = lambda i: utf(struct.unpack(">H", pool[i][1])[0])
    old = []
    for i, (tag, b) in pool.items():
        if tag == 10:
            ci, nti = struct.unpack(">HH", b)
            ni, ti = struct.unpack(">HH", pool[nti][1])
            if cls(ci) == "java/io/File" and utf(ni) == "listFiles" and utf(ti) == "()[Ljava/io/File;":
                old.append(i)
    assert len(old) == 1, f"expected one File.listFiles() Methodref, found {old}"
    call = bytes([0xB6]) + struct.pack(">H", old[0])                      # invokevirtual #old
    assert d.count(call) == 1, f"expected one invokevirtual File.listFiles() call, found {d.count(call)}"
    u = lambda s: bytes([1]) + struct.pack(">H", len(s)) + s
    add = (u(b"depict/DepictFiles")                                       # n
           + bytes([7]) + struct.pack(">H", n)                            # n+1 Class
           + u(b"listFiles")                                              # n+2
           + u(b"(Ljava/io/File;)[Ljava/io/File;")                        # n+3
           + bytes([12]) + struct.pack(">HH", n + 2, n + 3)               # n+4 NameAndType
           + bytes([10]) + struct.pack(">HH", n + 1, n + 4))              # n+5 Methodref
    out = bytearray(d)
    at = out.find(call)
    assert at > end
    out[at:at + 3] = bytes([0xB8]) + struct.pack(">H", n + 5)            # invokestatic #new
    out = out[:end] + add + out[end:]
    out[8:10] = struct.pack(">H", n + 6)
    return bytes(out)


def main():
    if not os.path.exists(BEFORE):
        if md5(open(JAR, "rb").read()) != EXPECT_BEFORE:
            sys.exit(f"{JAR} is not the expected permutation-cache jar; refusing to build on an unknown jar")
        shutil.copy2(JAR, BEFORE)
    log(f"run: {datetime.datetime.now():%Y-%m-%d %H:%M}")
    log(f"- base: {os.path.relpath(BEFORE, ROOT)} MD5 {md5(open(BEFORE, 'rb').read())}")
    w = tempfile.mkdtemp(dir=WORK)
    try:
        with zipfile.ZipFile(BEFORE) as z:
            entries = [(i, z.read(i.filename)) for i in z.infolist()]
        orig = dict((i.filename, b) for i, b in entries)
        assert not any(f.startswith("depict/DepictFiles") for f in orig), "base jar already has DepictFiles"
        cp = os.pathsep.join([BEFORE] + [os.path.join(LIB, f) for f in sorted(os.listdir(LIB)) if f.endswith(".jar")])
        os.makedirs(os.path.join(w, "new"))
        run([os.path.join(J, "javac.exe"), "-nowarn", "-source", "1.6", "-target", "1.6", "-encoding", "ISO-8859-1",
             "-cp", cp, "-d", os.path.join(w, "new"), SRC])
        new = {}
        for f in sorted(os.listdir(os.path.join(w, "new", "depict"))):
            new["depict/" + f] = open(os.path.join(w, "new", "depict", f), "rb").read()
        log(f"- compiled: {', '.join(new)}")
        new_main = patch_main(orig[MAIN])
        for tag, data in (("orig", orig[MAIN]), ("patched", new_main)):
            p = os.path.join(w, tag, MAIN); os.makedirs(os.path.dirname(p)); open(p, "wb").write(data)
        a, b = javap(os.path.join(w, "orig", MAIN)), javap(os.path.join(w, "patched", MAIN))
        diff = [(x, y) for x, y in zip(a, b) if x != y]
        assert len(a) == len(b) and len(diff) == 1, diff[:3]
        x, y = diff[0]
        assert "invokevirtual" in x and "java/io/File.listFiles:()[Ljava/io/File;" in x, x
        assert "invokestatic" in y and "depict/DepictFiles.listFiles:(Ljava/io/File;)[Ljava/io/File;" in y, y
        log(f"- main class: one call site changed, no other javap difference:\n    {x.strip()}\n    {y.strip()}")
        tmp = os.path.join(w, "Depict.jar")
        with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
            for info, data in entries:
                z.writestr(info, new_main if info.filename == MAIN else data)
            for name, data in new.items():
                z.writestr(zipfile.ZipInfo(name, date_time=entries[-1][0].date_time), data)
        # the patched class must pass the bytecode verifier, and the new order must be the NTFS order
        chk = os.path.join(w, "Check.java")
        open(chk, "w").write("public class Check { public static void main(String[] a) throws Exception {"
                             " Class.forName(\"depict.PerformPathwayAnalysisSusceptibilityLoci\");"
                             " java.io.File[] f = depict.DepictFiles.listFiles(new java.io.File(a[0]));"
                             " for (java.io.File x : f) System.out.println(x.getName()); } }")
        run([os.path.join(J, "javac.exe"), "-nowarn", "-cp", tmp, "-d", w, chk])
        tdir = os.path.join(w, "listing"); os.makedirs(tdir)
        names = ["permutation10.txt.gz", "permutation2.txt.gz", "Permutation3.txt.gz", "permutation1.txt.gz",
                 "clump_levels.txt", "permutation100.txt.gz"]
        for f in names:
            open(os.path.join(tdir, f), "w").close()
        got = run([os.path.join(J, "java.exe"), "-Xverify:all", "-cp", os.pathsep.join([w, tmp, cp]), "Check",
                   tdir]).split()
        ntfs = run(["cmd", "/c", "dir", "/b", tdir]).split()      # unsorted listing = NTFS directory order (local disk)
        assert got == ntfs, (got, ntfs)
        log(f"- check: main class passes -Xverify:all; DepictFiles order = NTFS order on {len(names)} test names")
        shutil.copy(tmp, JAR)
    finally:
        shutil.rmtree(w, ignore_errors=True)
    log(f"- output: depict/src/java/dist/Depict.jar MD5 {md5(open(JAR, 'rb').read())}")
    open(os.path.join(ROOT, "logs", "p10_sorted_listing_jar.md"), "a", encoding="utf-8", newline="\n").write(
        "\n".join(lines) + "\n\n")


if __name__ == "__main__":
    main()
