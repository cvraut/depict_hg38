#!/usr/bin/env bash
# Rebuild every Phase 2-3 data file DEPICT needs on the R: network folder after the E: USB disk failed (2026-11-16).
# Data root: R:\Speliotes-Lab\Chinmay\depict_hg38_data (the only R: folder this project may touch).
#
# Source of the LD panel: the SSD copy work/bed_cache/EUR503_1kG30x_GRCh38.{bed,pgen,pvar,psam} (copied from E: on
# 2026-11-14/15, before the disk problems; the null GWAS were computed from it). So the 57 GB of downloads and the Phase 2
# import/rsID/finalize steps are not repeated:
#   1. common/        : build-independent DEPICT data copied from data_hg19 (MD5-checked), as in Phase 2
#   2. gene annotation: scripts/p2_gene_annotation.py (Ensembl 76 table in downloads/ensembl on C:)
#   3. genotypes/     : plink2 --pfile bed_cache --make-bed (the .bed must equal the SSD .bed byte for byte) + pgen copy
#   4. QC lists       : plink2 --geno 0.1 --hwe 1e-6 --maf X --write-snplist (as p2_panel_finalize.py); counts must equal
#                       Phase 2 (10,576,778 / 17,265,991 / 23,028,081)
#   then two chains in parallel:
#   A. collections MAF 0.01, 0.001, 0.0001 (scripts/p3_collection.py)
#   B. EUR-503 null GWAS (fresh prep -> also the phenotype file) -> DGI null mapping -> clump caches
#   5. read-back of everything vs logs/p3_verify_e.tsv (sizes and line counts of the E: files): logs/p3_verify_r.*
# Stops at the first failure and sends a whecho. Re-run safe (each step skips finished work).
# Usage: bash scripts/p3_rebuild_on_r.sh     Log: logs/p3_rebuild_on_r.log
set -u
cd "$(dirname "$0")/.."
ROOT="$PWD"
DW='R:\Speliotes-Lab\Chinmay\depict_hg38_data'          # Windows form for Python / PLINK
DB=/r/Speliotes-Lab/Chinmay/depict_hg38_data             # bash form
PL2="$ROOT/tools/plink2/plink2.exe"; PY="python -P -E"
LOG="$ROOT/logs/p3_rebuild_on_r.log"
WHECHO="$(cygpath -u "$APPDATA")/Python/Python311/Scripts/whecho.exe"
say() { echo "$(date '+%Y-%m-%d %H:%M:%S') $*" | tee -a "$LOG"; }
fail() { say "FAILED: $*"; "$WHECHO" -m "DEPICT hg38 rebuild on R: FAILED - $*" > /dev/null 2>&1; exit 1; }
[ -d "$DB" ] || fail "data folder $DB not reachable"
G="$DB/data_hg38/genotypes"; GW="$DW\\data_hg38\\genotypes\\EUR503_1kG30x_GRCh38"; SSD="$ROOT/work/bed_cache/EUR503_1kG30x_GRCh38"
say "start; data root $DW; C: free $(df -BG --output=avail /c | tail -1)"

# 1. common data
C="$DB/data_hg38/common"
if [ ! -f "$DB/data_hg38/common_md5_source.txt" ]; then
  mkdir -p "$C/mapping_and_annotation_files"
  for d in reconstituted_genesets tissue_expression misc; do cp -r "data_hg19/$d" "$C/" || fail "copy $d"; done
  cp data_hg19/mapping_and_annotation_files/* "$C/mapping_and_annotation_files/" || fail "copy mapping files"
  (cd data_hg19 && find reconstituted_genesets tissue_expression misc mapping_and_annotation_files -type f | sort | xargs md5sum) > "$DB/data_hg38/common_md5_source.txt.tmp"
  bad=$(cd "$C" && md5sum -c ../common_md5_source.txt.tmp 2>&1 | grep -vc ": OK$")
  [ "$bad" = 0 ] || fail "common/ MD5 check: $bad files differ"
  mv "$DB/data_hg38/common_md5_source.txt.tmp" "$DB/data_hg38/common_md5_source.txt"
  say "1 common/ copied, $(wc -l < "$DB/data_hg38/common_md5_source.txt") files MD5 OK"
fi

# 2. GRCh38 gene annotation
A="$C/mapping_and_annotation_files/GPL570ProbeENSGInfo+HGNC_reformatted_GRCh38_ens76.txt"
if [ ! -s "$A" ]; then
  $PY scripts/p2_gene_annotation.py "$ROOT" "$DW" >> "$LOG" 2>&1 || fail "p2_gene_annotation.py"
  n=$(($(wc -l < "$A") - 1)); [ "$n" = 19519 ] || fail "gene annotation has $n genes, Phase 2 had 19519"
  say "2 gene annotation: $n genes (Phase 2: 19,519)"
fi

# 3. genotypes (bed/bim/fam from the SSD pgen; must reproduce the SSD .bed exactly) + pgen copy
mkdir -p "$G"
if [ ! -f "$G/.done" ]; then
  "$PL2" --pfile "$SSD" --make-bed --memory 8000 --threads 8 --out "$GW" > /dev/null 2>&1 || fail "plink2 --make-bed"
  cmp -s "$G/EUR503_1kG30x_GRCh38.bed" "$SSD.bed" || fail "rebuilt .bed differs from the SSD .bed"
  for e in pgen pvar psam; do cp "$SSD.$e" "$G/" && cmp -s "$SSD.$e" "$G/EUR503_1kG30x_GRCh38.$e" || fail "copy .$e"; done
  nb=$(wc -l < "$G/EUR503_1kG30x_GRCh38.bim"); nf=$(wc -l < "$G/EUR503_1kG30x_GRCh38.fam")
  [ "$nb" = 23075039 ] && [ "$nf" = 503 ] || fail "bim/fam rows $nb/$nf, expected 23075039/503"
  touch "$G/.done"; say "3 genotypes: bed identical to SSD copy; bim $nb, fam $nf; pgen/pvar/psam copied and compared"
fi

# 4. QC variant lists
for m in 0.01:10576778 0.001:17265991 0.0001:23028081; do
  x=${m%%:*}; want=${m##*:}; f="$DB/data_hg38/maf$x/qc_variants.snplist"
  if [ ! -s "$f" ]; then
    mkdir -p "$DB/data_hg38/maf$x"
    "$PL2" --bfile "$GW" --geno 0.1 --hwe 1e-6 --maf $x --write-snplist --memory 8000 --threads 8 \
      --out "$DW\\data_hg38\\maf$x\\qc_variants" > /dev/null 2>&1 || fail "QC maf$x"
  fi
  n=$(wc -l < "$f"); [ "$n" = "$want" ] || fail "QC maf$x has $n variants, Phase 2 had $want"
done
say "4 QC lists: 10,576,778 / 17,265,991 / 23,028,081 (equal to Phase 2)"

# A. collections
chainA() {
  for m in 0.01 0.001 0.0001; do
    f="$DB/data_hg38/maf$m/ld0.5_collection_EUR503_1kG30x_GRCh38_maf$m.txt.gz"
    [ -s "$f" ] && continue
    $PY scripts/p3_collection.py "$ROOT" "$DW" $m > /dev/null 2>&1 || { say "FAILED collection maf$m (logs/p3_collection_maf$m.log)"; return 1; }
    say "A collection maf$m done"
  done
}
# B. null GWAS -> DGI map -> clump caches
chainB() {
  if [ ! -s "$DB/data_hg38/null_gwas_eur503_phenotypes.tsv.gz" ]; then rm -rf work/null_prep; fi   # fresh prep writes the phenotype file
  $PY scripts/p3_null_gwas_run.py "$ROOT" "$DW" 3 10 > logs/p3_null_gwas_run.stdout 2>&1 || { say "FAILED null GWAS run"; return 1; }
  grep -q "ALL DONE" <(tail -1 logs/p3_null_gwas_run.log) || { say "FAILED null GWAS: $(tail -1 logs/p3_null_gwas_run.log)"; return 1; }
  say "B null GWAS done"
  if [ ! -s "$DB/data_hg38/maf0.01/null_gwas_dgi/dgi_1kg_grch38_null_500.tab.gz" ]; then
    $PY scripts/p3_dgi_null_map.py "$ROOT" "$DW" > logs/p3_dgi_null_map.stdout 2>&1 || { say "FAILED DGI null mapping"; return 1; }
  fi
  say "B DGI null GWAS mapped"
  $PY scripts/p3_clump_cache_build.py "$ROOT" "$DW" 3 build > /dev/null 2>> logs/p3_clump_cache_build.stderr
  rc=$?; [ $rc = 0 ] || { say "FAILED clump cache build (exit $rc): $(tail -1 logs/p3_clump_cache_build.log)"; return 1; }
  tail -1 logs/p3_clump_cache_build.log | grep -q "ALL DONE (0 failed)" || { say "FAILED clump caches: $(tail -1 logs/p3_clump_cache_build.log)"; return 1; }
  say "B clump caches done: $(tail -1 logs/p3_clump_cache_build.log)"
}
chainA & pa=$!
chainB & pb=$!
wait $pa; ra=$?; wait $pb; rb=$?
[ $ra = 0 ] || fail "collections (see $LOG)"
[ $rb = 0 ] || fail "null GWAS / DGI / caches (see $LOG)"

# 5. read-back vs the E: reference
$PY scripts/p3_verify_e.py "$ROOT" "$DW" r logs/p3_verify_e.tsv > /dev/null 2>&1 || fail "read-back vs E: reference: $(tail -1 logs/p3_verify_r.log)"
say "5 read-back: $(grep 'vs reference' logs/p3_verify_r.log | tail -1 | cut -d' ' -f3-)"
say "ALL DONE"
"$WHECHO" -m "DEPICT hg38: rebuild on R: done; all files match the E: sizes/line counts. Phase 3 data complete." > /dev/null 2>&1
