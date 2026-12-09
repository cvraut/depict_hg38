#!/usr/bin/env bash
# Phase 2: download NYGC 1000G 30x phased panel (chr1-22, + .tbi) and dbSNP b157 (GRCh38) to E:.
# Uses scripts/segdl.py (8 parallel HTTP range requests per file, resumable, MD5-verified against the official
# manifests: 20220804_manifest.txt for the panel, GCF_000001405.40.gz.md5 for dbSNP). Single long connections to EBI
# ran at ~0.3-1 MB/s; 8 ranges reach ~20-45 MB/s. Re-run safe (skips files with .md5ok).
# Usage: bash scripts/p2_download.sh   (log: logs/p2_download.log)
set -uo pipefail
ROOT=/c/Users/craut/Documents/depict_hg38port_wgs
export E=/r/Speliotes-Lab/Chinmay/depict_hg38_data/downloads
export P=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV
export MAN=$E/samples/20220804_manifest.txt
export SEG="python -P -E $ROOT/scripts/segdl.py"
D=https://ftp.ncbi.nih.gov/snp/archive/b157/VCF
(
  for f in GCF_000001405.40.gz.md5 GCF_000001405.40.gz.tbi.md5; do [ -s $E/dbsnp/$f ] || curl.exe -sS -o $E/dbsnp/$f $D/$f; done
  $SEG $D/GCF_000001405.40.gz.tbi $E/dbsnp/GCF_000001405.40.gz.tbi "$(cut -d' ' -f1 $E/dbsnp/GCF_000001405.40.gz.tbi.md5)" 1
  $SEG $D/GCF_000001405.40.gz $E/dbsnp/GCF_000001405.40.gz "$(cut -d' ' -f1 $E/dbsnp/GCF_000001405.40.gz.md5)" 8
) &
panel_chr() {
  for suf in vcf.gz.tbi vcf.gz; do
    f=1kGP_high_coverage_Illumina.chr$1.filtered.SNV_INDEL_SV_phased_panel.$suf
    $SEG "$P/$f" "$E/panel_30x/$f" "$(awk -v f=$f '$1==f{print $2}' $MAN)" 8
  done
}
export -f panel_chr
seq 1 22 | xargs -P 3 -I{} bash -c 'panel_chr {}'
wait
echo "$(date +%T) ALL DONE"
