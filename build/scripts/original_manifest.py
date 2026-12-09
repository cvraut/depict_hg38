"""Snapshot / verify that original/ is unmodified.

  python -I scripts/original_manifest.py <root> snapshot   -> logs/original_manifest.tsv
  python -I scripts/original_manifest.py <root> verify     -> exit 1 on any difference

Records size + mtime for every file, SHA-256 for files > 1 MB. original/depict/.git is skipped
(git status covers it).
"""
import hashlib, os, sys

root = os.path.abspath(sys.argv[1]); mode = sys.argv[2]
base = os.path.join(root, "original")
out = os.path.join(root, "logs", "original_manifest.tsv")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(2**22), b""):
            h.update(b)
    return h.hexdigest()


def scan():
    rows = {}
    for dp, dns, fns in os.walk(base):
        dns[:] = [d for d in dns if d != ".git"]
        for fn in fns:
            p = os.path.join(dp, fn); st = os.stat(p)
            rel = os.path.relpath(p, base).replace("\\", "/")
            rows[rel] = (str(st.st_size), str(int(st.st_mtime)), sha(p) if st.st_size > 2**20 else "-")
    return rows


cur = scan()
if mode == "snapshot":
    with open(out, "w", newline="\n") as f:
        f.write("path\tsize\tmtime\tsha256\n")
        for k in sorted(cur):
            f.write(k + "\t" + "\t".join(cur[k]) + "\n")
    print(f"snapshot: {len(cur)} files")
else:
    old = {}
    for line in open(out):
        if line.startswith("path\t"):
            continue
        k, s, m, h = line.rstrip("\n").split("\t")
        old[k] = (s, m, h)
    added = sorted(set(cur) - set(old)); removed = sorted(set(old) - set(cur))
    changed = sorted(k for k in set(cur) & set(old) if cur[k] != old[k])
    print(f"files {len(cur)}; added {len(added)}; removed {len(removed)}; changed {len(changed)}")
    for k in (added + removed + changed)[:20]:
        print("  ", k)
    sys.exit(1 if (added or removed or changed) else 0)
