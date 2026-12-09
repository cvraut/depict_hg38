"""Phase 0: stream-download the official DEPICT v1 rel194 data bundle and extract it
into original/bundle/ without storing the 8.85 GB tarball (C: is short on space).

SHA-256 and MD5 of the compressed stream are computed on the fly and written to
logs/p0_bundle_checksums.txt; a full member listing goes to logs/p0_bundle_listing.tsv.
Aborts if free disk drops below MIN_FREE_GB.

Usage: python -I scripts/p0_download_bundle.py <project_root>
"""
import hashlib, os, shutil, sys, tarfile, time, urllib.request

URL = ("https://drive.usercontent.google.com/download?id=0B3TrbUOwncN-NG9nTFdDbC1rNXc"
       "&resourcekey=0-Jts51YpkcZcGpvsOP29Kfw&export=download&confirm=t")
SOURCE_NOTE = ("Google Drive link from perslab/depict README (DEPICT_v1_rel194.tar.gz); "
               "legacy Broad URL https://data.broadinstitute.org/mpg/depict/depict_download/"
               "bundles/DEPICT_v1_rel194.tar.gz returns HTTP 502")
MIN_FREE_GB = 3.0

root = os.path.abspath(sys.argv[1])
dest = os.path.join(root, "original", "bundle")
logs = os.path.join(root, "logs")
os.makedirs(dest, exist_ok=True)
os.makedirs(logs, exist_ok=True)


class HashingReader:
    def __init__(self, raw):
        self.raw, self.sha, self.md5, self.n, self.t0 = raw, hashlib.sha256(), hashlib.md5(), 0, time.time()
        self.last = 0

    def read(self, size=-1):
        b = self.raw.read(size)
        self.sha.update(b); self.md5.update(b); self.n += len(b)
        if self.n - self.last > 500 * 2**20:
            self.last = self.n
            free = shutil.disk_usage(root).free / 2**30
            print(f"{time.strftime('%H:%M:%S')} {self.n/2**30:.2f} GiB read, "
                  f"{self.n/2**20/(time.time()-self.t0):.1f} MiB/s, C: free {free:.1f} GiB", flush=True)
            if free < MIN_FREE_GB:
                raise SystemExit(f"ABORT: free disk {free:.1f} GiB < {MIN_FREE_GB}")
        return b


req = urllib.request.Request(URL, headers={"User-Agent": "Mozilla/5.0 depict-port"})
resp = urllib.request.urlopen(req, timeout=120)
expected = int(resp.headers.get("Content-Length", -1))
print("Content-Length", expected, flush=True)
hr = HashingReader(resp)
listing = open(os.path.join(logs, "p0_bundle_listing.tsv"), "w", newline="\n")
listing.write("type\tsize\tname\n")
total = 0
with tarfile.open(fileobj=hr, mode="r|gz") as tf:
    for m in tf:
        if m.issym() or m.islnk():
            # bundle contains links to absolute Broad-cluster paths; not extractable on Windows
            listing.write(f"{'s' if m.issym() else 'h'}\t0\t{m.name} -> {m.linkname}\n")
            continue
        listing.write(f"{'d' if m.isdir() else 'f'}\t{m.size}\t{m.name}\n")
        total += m.size
        tf.extract(m, dest, filter="data")
# drain any trailing padding so the hash covers the full stream
while hr.read(2**20):
    pass
listing.close()
with open(os.path.join(logs, "p0_bundle_checksums.txt"), "w", newline="\n") as f:
    f.write(f"url\t{URL}\nsource\t{SOURCE_NOTE}\nfilename\tDEPICT_v1_rel194.tar.gz\n"
            f"content_length_header\t{expected}\nbytes_received\t{hr.n}\n"
            f"sha256\t{hr.sha.hexdigest()}\nmd5\t{hr.md5.hexdigest()}\n"
            f"uncompressed_total_bytes\t{total}\ndownloaded\t{time.strftime('%Y-%m-%d %H:%M:%S')}\n")
print("DONE bytes", hr.n, "expected", expected, "sha256", hr.sha.hexdigest(), flush=True)
if expected > 0 and hr.n != expected:
    raise SystemExit("SIZE MISMATCH")
