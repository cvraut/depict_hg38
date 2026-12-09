"""Chunked, resumable, parallel HTTP downloader with MD5 verification (HDD-friendly, no shared state races).

usage: python -P -E scripts/segdl.py <url> <dest> <md5> [nthreads=8] [chunk_mb=32]
       env SEGDL_PARTDIR=<dir>: keep part files there instead of next to <dest>

- The file is cut into fixed chunks (default 32 MB). Worker threads take chunks from a queue; each chunk is downloaded
  with one HTTP Range request into its own file <dest>.parts/<start>.part (sequential writes only: E: is a USB HDD
  and sparse high-offset writes make NTFS zero-fill gigabytes). A chunk is complete when its part file has exactly
  the chunk length; incomplete chunks are re-requested from their current size (resume, also across runs).
- At the end the parts are concatenated in order while computing the MD5. On match: <dest>.md5ok, parts removed.
  On mismatch: everything deleted, exit code 2.
"""
import hashlib, os, queue, sys, threading, time, urllib.request

url, dest, md5 = sys.argv[1], sys.argv[2], sys.argv[3]
nthreads = int(sys.argv[4]) if len(sys.argv) > 4 else 8
chunk = (int(sys.argv[5]) if len(sys.argv) > 5 else 32) << 20
if os.path.exists(dest + ".md5ok"):
    print("skip (verified)", os.path.basename(dest)); sys.exit(0)
UA = {"User-Agent": "depict-port-downloader"}
total = int(urllib.request.urlopen(urllib.request.Request(url, method="HEAD", headers=UA), timeout=60).headers["Content-Length"])
pdir = (os.path.join(os.environ["SEGDL_PARTDIR"], os.path.basename(dest) + ".parts") if os.environ.get("SEGDL_PARTDIR")
        else dest + ".parts")  # parts may live on a faster disk than dest
os.makedirs(pdir, exist_ok=True)
chunks = [(s, min(s + chunk, total)) for s in range(0, total, chunk)]
q = queue.Queue()


def pf(c):
    return os.path.join(pdir, f"{c[0]:015d}.part")


def have(c):
    return os.path.getsize(pf(c)) if os.path.exists(pf(c)) else 0


for c in chunks:
    if have(c) > c[1] - c[0]:
        os.remove(pf(c))
    if have(c) < c[1] - c[0]:
        q.put(c)


def work():
    while True:
        try:
            c = q.get_nowait()
        except queue.Empty:
            return
        while have(c) < c[1] - c[0]:
            start = c[0] + have(c)
            try:
                req = urllib.request.Request(url, headers={**UA, "Range": f"bytes={start}-{c[1]-1}"})
                with urllib.request.urlopen(req, timeout=120) as resp:
                    if resp.status != 206:
                        raise IOError(f"HTTP {resp.status} (range not honoured)")
                    data = resp.read()
                if len(data) > c[1] - start:
                    raise IOError(f"got {len(data)} bytes for {c[1]-start}-byte range")
                with open(pf(c), "ab") as f:
                    f.write(data)
            except Exception as e:  # noqa
                print(f"{time.strftime('%H:%M:%S')} {os.path.basename(dest)} chunk {c[0]}: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
                time.sleep(5)


t0 = time.time()
ths = [threading.Thread(target=work) for _ in range(nthreads)]
for t in ths:
    t.start()
for t in ths:
    t.join()
assert all(have(c) == c[1] - c[0] for c in chunks), "incomplete chunks"
h = hashlib.md5()
with open(dest, "wb") as out:
    for c in chunks:
        with open(pf(c), "rb") as f:
            b = f.read(); h.update(b); out.write(b)
for c in chunks:
    os.remove(pf(c))
os.rmdir(pdir)
if h.hexdigest() == md5:
    open(dest + ".md5ok", "w").write(md5 + "\n")
    print(f"{time.strftime('%H:%M:%S')} OK {os.path.basename(dest)} {total} bytes md5 {md5} {total/1e6/(time.time()-t0):.1f} MB/s", flush=True)
else:
    print(f"{time.strftime('%H:%M:%S')} MD5 MISMATCH {os.path.basename(dest)} got {h.hexdigest()} expected {md5}; deleted", flush=True)
    os.remove(dest); sys.exit(2)
