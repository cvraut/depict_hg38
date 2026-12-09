"""Phase 2 orchestrator: download (to SSD) -> verify -> PLINK2 import (SSD scratch) -> move to E: (sequential).

Why: E: is a USB SMR hard disk; concurrent writers make it collapse (<1 MB/s). This single process owns all E:
writes: downloads go to C:\\...\\work\\staging (2 files in parallel, scripts/segdl.py, MD5 vs official manifest);
one importer thread runs PLINK2 per chromosome reading the verified VCF (from staging or E:), writes to SSD scratch,
then moves results and the VCF to E: one file at a time. dbSNP b157 is downloaded last, alone.
Raw record counts come from the tabix index (meta pseudo-bin 37450; equals PLINK's full count, checked on chr1).
Import: EUR-503 (--keep), polymorphic in EUR (--mac 1), chr coded 1..22 (--output-chr 26); pvar keeps only
CHROM/POS/ID/REF/ALT (pvar-cols=), dropping the long NYGC INFO field.
Single instance (lock file). Re-run safe. Log: logs/p2_panel_pipeline.log
Usage: python -P -E scripts/p2_panel_pipeline.py <project_root> <E_root>
"""
import gzip, hashlib, os, queue, shutil, struct, subprocess, sys, threading, time

root, E = os.path.abspath(sys.argv[1]), sys.argv[2]
PL2 = os.path.join(root, "tools", "plink2", "plink2.exe")
SEG = [sys.executable, "-P", "-E", os.path.join(root, "scripts", "segdl.py")]
BASE = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/"
DBSNP = "https://ftp.ncbi.nih.gov/snp/archive/b157/VCF/GCF_000001405.40.gz"
V = os.path.join(E, "downloads", "panel_30x"); O = os.path.join(E, "work", "panel_import")
STG = os.path.join(root, "work", "staging"); TMP = os.path.join(root, "work", "tmp_import"); PARTS = os.path.join(root, "work", "parts")
for d in (V, O, STG, TMP, PARTS):
    os.makedirs(d, exist_ok=True)
LOG = open(os.path.join(root, "logs", "p2_panel_pipeline.log"), "a", newline="\n")
LOCK = os.path.join(root, "work", "p2_panel_pipeline.lock")
lk = threading.Lock()


def say(*a):
    s = time.strftime("%H:%M:%S ") + " ".join(map(str, a))
    with lk:
        print(s, flush=True); LOG.write(s + "\n"); LOG.flush()


# --- single instance
if os.path.exists(LOCK):
    pid = int(open(LOCK).read().strip() or 0)
    alive = subprocess.run(["tasklist", "/FI", f"PID eq {pid}"], capture_output=True, text=True).stdout
    if str(pid) in alive and "python" in alive.lower():
        sys.exit(f"another instance is running (pid {pid})")
open(LOCK, "w").write(str(os.getpid()))
MAN = {l.split()[0]: l.split()[1] for l in open(os.path.join(E, "downloads", "samples", "20220804_manifest.txt")) if l.strip()}


def fname(c, suf="vcf.gz"):
    return f"1kGP_high_coverage_Illumina.chr{c}.filtered.SNV_INDEL_SV_phased_panel.{suf}"


def md5_file(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def verified(p, md5):
    if os.path.exists(p + ".md5ok"):
        return True
    if os.path.exists(p) and md5_file(p) == md5:
        open(p + ".md5ok", "w").write(md5 + "\n"); return True
    return False


def retry(fn, *a, tries=10):
    """Retry on transient Windows sharing/permission errors (e.g. antivirus scanning a freshly written file)."""
    for i in range(tries):
        try:
            return fn(*a)
        except PermissionError:
            if i == tries - 1:
                raise
            time.sleep(10)


def tbi_count(path):
    d = retry(lambda p: gzip.open(p).read(), path); assert d[:4] == b"TBI\x01"
    n_ref, _, _, _, _, _, _, l_nm = struct.unpack("<8i", d[4:36]); off = 36 + l_nm; total = 0
    for _ in range(n_ref):
        n_bin, = struct.unpack("<i", d[off:off + 4]); off += 4
        for _ in range(n_bin):
            b, n_chunk = struct.unpack("<Ii", d[off:off + 8]); off += 8
            if b == 37450:
                total += struct.unpack("<4Q", d[off:off + 32])[2]
            off += 16 * n_chunk
        n_intv, = struct.unpack("<i", d[off:off + 4]); off += 4 + 8 * n_intv
    return total


def move_to_E(src, dst):
    retry(shutil.copyfile, src, dst + ".tmp"); retry(os.replace, dst + ".tmp", dst); retry(os.remove, src)


def free_mb():
    out = subprocess.run(["powershell.exe", "-NoProfile", "-Command", "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1KB)"],
                         capture_output=True, text=True).stdout
    return int("".join(ch for ch in out if ch.isdigit()) or 2000)


ready = queue.Queue()   # chromosomes with a verified VCF (location, chr)
todo_dl = []
for c in range(1, 23):
    if os.path.exists(os.path.join(O, f"chr{c}.done")):
        continue
    ve, vs = os.path.join(V, fname(c)), os.path.join(STG, fname(c))
    if verified(ve, MAN[fname(c)]):
        ready.put(("E", c))
    elif os.path.exists(vs + ".md5ok"):
        ready.put(("STG", c))
    else:
        todo_dl.append(c)
say("start; to import from E:", list(ready.queue), "to download:", todo_dl)
# index files (small) straight to E:
for c in range(1, 23):
    t = os.path.join(V, fname(c, "vcf.gz.tbi"))
    if not os.path.exists(t + ".md5ok"):
        subprocess.run(SEG + [BASE + fname(c, "vcf.gz.tbi"), t, MAN[fname(c, "vcf.gz.tbi")], "1"], check=True)
dlq = queue.Queue()
for c in todo_dl:
    dlq.put(c)


def downloader():
    env = {**os.environ, "SEGDL_PARTDIR": PARTS}
    while True:
        try:
            c = dlq.get_nowait()
        except queue.Empty:
            return
        dst = os.path.join(STG, fname(c))
        for attempt in range(4):
            r = subprocess.run(SEG + [BASE + fname(c), dst, MAN[fname(c)], "8"], capture_output=True, text=True, env=env)
            say(f"download chr{c} attempt {attempt+1}:", (r.stdout.strip().splitlines() or ["?"])[-1])
            if r.returncode == 0 and os.path.exists(dst + ".md5ok"):
                ready.put(("STG", c)); break
            if attempt == 1:   # repeated MD5 mismatch from range requests (bad cached range at EBI): try plain curl
                subprocess.run(["curl.exe", "-sS", "-o", dst, BASE + fname(c)])
                if verified(dst, MAN[fname(c)]):
                    say(f"download chr{c}: sequential curl OK"); ready.put(("STG", c)); break
        else:
            say(f"download chr{c} FAILED")


dls = [threading.Thread(target=downloader) for _ in range(2)]
for t in dls:
    t.start()

n_target = 22 - sum(os.path.exists(os.path.join(O, f"chr{c}.done")) for c in range(1, 23))
n_done = 0
while n_done < n_target:
    try:
        loc, c = ready.get(timeout=60)
    except queue.Empty:
        if not any(t.is_alive() for t in dls) and ready.empty():
            say("no more chromosomes available; stopping importer"); break
        continue
    vcf = os.path.join(V if loc == "E" else STG, fname(c))
    mem = max(1500, min(4000, free_mb() - 2000))
    say(f"import chr{c} from {loc} (plink2 --memory {mem})")
    out = os.path.join(TMP, f"chr{c}_eur503")
    r = subprocess.run([PL2, "--vcf", vcf, "--keep", os.path.join(E, "work", "samples", "eur503.keep"), "--mac", "1",
                        "--output-chr", "26", "--vcf-half-call", "m", "--make-pgen", "pvar-cols=", "--memory", str(mem), "--threads", "4",
                        "--out", out], capture_output=True, text=True)
    nvar = sum(1 for l in open(out + ".pvar") if l[0] != "#") if os.path.exists(out + ".pvar") else 0
    if r.returncode != 0 or nvar == 0:
        say(f"import chr{c} FAILED rc={r.returncode}: {r.stdout[-500:]}"); n_done += 1; continue
    raw = tbi_count(os.path.join(V, fname(c, "vcf.gz.tbi")))
    for ext in (".pgen", ".pvar", ".psam", ".log"):
        move_to_E(out + ext, os.path.join(O, f"chr{c}_eur503{ext}"))
    if loc == "STG":
        move_to_E(vcf, os.path.join(V, fname(c))); move_to_E(vcf + ".md5ok", os.path.join(V, fname(c)) + ".md5ok")
    open(os.path.join(O, f"chr{c}.done"), "w", newline="\n").write(f"{c}\t{raw}\t{nvar}\n")
    say(f"chr{c} done raw={raw} eur503_mac1={nvar}"); n_done += 1
for t in dls:
    t.join()
# dbSNP last, alone (parts stay on E:, only writer)
dst = os.path.join(E, "downloads", "dbsnp", "GCF_000001405.40.gz")
md5 = open(dst + ".md5").read().split()[0]
if not os.path.exists(dst + ".md5ok"):
    for attempt in range(4):
        r = subprocess.run(SEG + [DBSNP, dst, md5, "6"], capture_output=True, text=True)
        say("dbSNP attempt", attempt + 1, (r.stdout.strip().splitlines() or ["?"])[-1])
        if os.path.exists(dst + ".md5ok"):
            break
say("ALL DONE")
os.remove(LOCK)
