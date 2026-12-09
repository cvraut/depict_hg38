"""Phase 1: how many DEPICT genes (19,987 hg19-era Ensembl IDs) exist in GRCh38 Ensembl releases.
Streams gene records of each release GTF (nothing large written). Writes logs/p1_ensembl_retention.tsv
and saves the gene-level table per release to downloads/ensembl/genes_GRCh38_r{rel}.tsv for later phases.
Usage: python -P -E scripts/p1_ensembl_retention.py <root> 76 116
"""
import gzip, hashlib, os, sys, urllib.request

root = os.path.abspath(sys.argv[1]); rels = sys.argv[2:]
ann = [l.split("\t") for l in open(os.path.join(root, "data_hg19", "mapping_and_annotation_files", "GPL570ProbeENSGInfo+HGNC_reformatted.txt"))][1:]
depict = {r[0]: r for r in ann}
os.makedirs(os.path.join(root, "downloads", "ensembl"), exist_ok=True)
res = []
for rel in rels:
    url = f"https://ftp.ensembl.org/pub/release-{rel}/gtf/homo_sapiens/Homo_sapiens.GRCh38.{rel}.gtf.gz"
    h = hashlib.md5(); genes = {}

    class R:
        def __init__(s, r): s.r = r
        def read(s, n=-1):
            b = s.r.read(n); h.update(b); return b
    with urllib.request.urlopen(url, timeout=120) as resp:
        with gzip.open(R(resp), "rt") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                p = line.split("\t", 9)
                if p[2] != "gene":
                    continue
                a = p[8]
                gid = a.split('gene_id "')[1].split('"')[0]
                name = a.split('gene_name "')[1].split('"')[0] if 'gene_name "' in a else "-"
                bt = a.split('gene_biotype "')[1].split('"')[0] if 'gene_biotype "' in a else "-"
                genes[gid] = (p[0], p[3], p[4], "1" if p[6] == "+" else "-1", bt, name)
            # drain for md5
            while resp.read(1 << 20):
                pass
    out = os.path.join(root, "downloads", "ensembl", f"genes_GRCh38_r{rel}.tsv")
    with open(out, "w", newline="\n") as o:
        o.write("ensembl_id\tchr\tstart\tend\tstrand\tbiotype\tname\n")
        for g, v in genes.items():
            o.write(g + "\t" + "\t".join(v) + "\n")
    std = [str(i) for i in range(1, 23)] + ["X", "Y"]
    found = [g for g in depict if g in genes]
    on_std = [g for g in found if genes[g][0] in std]
    chr_change = [g for g in on_std if genes[g][0].replace("X", "23").replace("Y", "24") != depict[g][6].strip()]
    res.append((rel, url, h.hexdigest(), len(genes), len(found), len(on_std), len(depict) - len(found), len(chr_change)))
    print(res[-1], flush=True)
with open(os.path.join(root, "logs", "p1_ensembl_retention.tsv"), "w", newline="\n") as o:
    o.write("release\turl\tmd5_gtf_gz\tgenes_in_release\tdepict_genes_found\tfound_on_primary_chr\tdepict_genes_missing\tchromosome_changed\n")
    for r in res:
        o.write("\t".join(map(str, r)) + "\n")
