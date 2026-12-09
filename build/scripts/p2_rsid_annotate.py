"""Phase 2: assign dbSNP b157 rsIDs to EUR-503 panel variants (GRCh38).

Streams dbSNP b157 VCF (GCF_000001405.40.gz, RefSeq contig names) once, sequentially by chromosome.
For each chromosome only the panel's (pos, ref, alt) keys are held in memory.
Match rule: same chromosome, POS, REF, and ALT contained in dbSNP's ALT list (exact strings; both files are
left-normalised VCF). One panel variant may match several rs (merged/duplicate records): the lowest rs number is used
and the event is counted.
Input : <E>/work/panel_import/chr{c}_eur503.pvar
Output: <E>/work/rsid/chr{c}_rsid.tsv  (panel_id <tab> rsid) and logs/p2_rsid_annotate.tsv (per-chr stats)
Usage : python -P -E scripts/p2_rsid_annotate.py <project_root> <E_root>
"""
import gzip, os, sys, time

root, E = sys.argv[1], sys.argv[2]
dbsnp = os.path.join(E, "downloads", "dbsnp", "GCF_000001405.40.gz")
imp = os.path.join(E, "work", "panel_import"); out = os.path.join(E, "work", "rsid"); os.makedirs(out, exist_ok=True)
# RefSeq accessions of GRCh38 primary assembly chromosomes 1-22
acc = {f"NC_0000{c:02d}": str(c) for c in range(1, 23)}


def load(c):
    keys = {}
    with open(os.path.join(imp, f"chr{c}_eur503.pvar")) as f:
        for line in f:
            if line[0] == "#":
                continue
            ch, pos, vid, ref, alt = line.rstrip("\n").split("\t")[:5]
            keys[(int(pos), ref, alt)] = vid
    return keys


stats = {}; cur = None; keys = None; hits = None; multi = 0; t0 = time.time(); n = 0
fo = None


def flush():
    global fo
    if cur is None:
        return
    with open(os.path.join(out, f"chr{cur}_rsid.tsv"), "w", newline="\n") as f:
        for k, rs in hits.items():
            f.write(f"{keys[k]}\trs{rs}\n")
    snv = sum(1 for k in keys if len(k[1]) == 1 and len(k[2]) == 1)
    snv_hit = sum(1 for k in hits if len(k[1]) == 1 and len(k[2]) == 1)
    stats[cur] = (len(keys), len(hits), snv, snv_hit, multi)
    print(f"{time.strftime('%H:%M:%S')} chr{cur}: panel {len(keys)}, rsid {len(hits)} ({100*len(hits)/max(1,len(keys)):.1f}%), "
          f"SNV {snv_hit}/{snv}, multi-rs {multi}; {n/1e6:.0f}M dbSNP lines read", flush=True)


with gzip.open(dbsnp, "rt") as f:
    for line in f:
        n += 1
        if line[0] == "#":
            continue
        ch = line[:9]
        c = acc.get(ch)
        if c is None:
            if cur is not None and not ch.startswith("NC_0000"):
                pass
            continue
        if c != cur:
            flush(); cur = c; keys = load(int(c)); hits = {}; multi = 0
        p = line.split("\t", 5)
        pos = int(p[1]); ref = p[3]
        for alt in p[4].split(","):
            k = (pos, ref, alt)
            if k in keys:
                rs = int(p[2][2:]) if p[2].startswith("rs") else None
                if rs is None:
                    continue
                if k in hits:
                    multi += 1
                    hits[k] = min(hits[k], rs)
                else:
                    hits[k] = rs
    flush()
with open(os.path.join(root, "logs", "p2_rsid_annotate.tsv"), "w", newline="\n") as f:
    f.write("chr\tpanel_variants\twith_rsid\tsnv\tsnv_with_rsid\tmulti_rs_matches\n")
    for c in sorted(stats, key=int):
        f.write(c + "\t" + "\t".join(map(str, stats[c])) + "\n")
print("DONE", time.time() - t0)
