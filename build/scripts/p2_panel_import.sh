#!/usr/bin/env bash
# Phase 2 step: import NYGC 30x phased panel per chromosome into PLINK2 format.
#  - samples: EUR-503 unrelated (work/samples/eur503.keep, from integrated_call_samples_v3.20130502.ALL.panel)
#  - variants: polymorphic in EUR-503 (--mac 1), any type (SNV/indel/SV), biallelic records as in the panel
#    (multiallelic sites are already split into biallelic records by NYGC; same-position records handled later)
#  - chromosome coding: 1..22 (--output-chr 26)
# Processes chromosomes as their verified downloads (.md5ok) appear, one at a time (RAM). Re-run safe.
# Usage: bash scripts/p2_panel_import.sh   (log: logs/p2_panel_import.log)
set -uo pipefail
ROOT=/c/Users/craut/Documents/depict_hg38port_wgs
E=/r/Speliotes-Lab/Chinmay/depict_hg38_data
PL2=$ROOT/tools/plink2/plink2.exe
V=$E/downloads/panel_30x; O=$E/work/panel_import; mkdir -p $O
# scratch on the internal SSD: E: is a USB SMR disk that collapses under concurrent random I/O.
# PLINK writes here; finished files are moved to E: in one sequential copy.
T=$ROOT/work/tmp_import; mkdir -p $T
# single-instance lock (a stopped background job on Windows can leave its loop running)
LOCK=$ROOT/work/p2_panel_import.lock
if [ -f $LOCK ] && kill -0 "$(cat $LOCK)" 2>/dev/null; then echo "another instance is running (pid $(cat $LOCK)); exiting"; exit 1; fi
echo $$ > $LOCK; trap 'rm -f $LOCK' EXIT
vcfof() { echo $V/1kGP_high_coverage_Illumina.chr$1.filtered.SNV_INDEL_SV_phased_panel.vcf.gz; }
import_chr() {
  local c=$1 vcf; vcf=$(vcfof $c)
  local freeMB mem rc raw eur
  freeMB=$(powershell.exe -NoProfile -Command "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1KB)" | tr -dc 0-9)
  mem=$(( freeMB > 6000 ? 4000 : (freeMB > 2500 ? freeMB - 1500 : 1500) ))
  echo "$(date +%T) chr$c start (free RAM ${freeMB} MB, plink2 --memory $mem)"
  # raw record count over all 3202 samples (no filters)
  $PL2 --vcf $vcf --output-chr 26 --make-just-pvar cols= --memory $mem --threads 4 --out $T/chr${c}_raw > /dev/null 2>&1
  # EUR-503, polymorphic in EUR
  $PL2 --vcf $vcf --keep $E/work/samples/eur503.keep --mac 1 --output-chr 26 --vcf-half-call m \
       --make-pgen --memory $mem --threads 4 --out $T/chr${c}_eur503 > /dev/null 2>&1
  rc=$?
  raw=$(grep -c -v '^#' $T/chr${c}_raw.pvar 2>/dev/null)
  eur=$(grep -c -v '^#' $T/chr${c}_eur503.pvar 2>/dev/null)
  if [ $rc -ne 0 ] || [ -z "$eur" ] || [ "$eur" = 0 ]; then
    cp $T/chr${c}_eur503.log $O/ 2>/dev/null
    echo "$(date +%T) chr$c FAILED rc=$rc (see $O/chr${c}_eur503.log)"; touch $O/chr$c.failed; return
  fi
  rm -f $T/chr${c}_raw.pvar   # only the count is needed
  mv $T/chr${c}_raw.log $T/chr${c}_eur503.* $O/
  printf "%s\t%s\t%s\n" $c $raw $eur > $O/chr$c.done
  echo "$(date +%T) chr$c done raw=$raw eur503_mac1=$eur"
}
while true; do
  n=$(ls $O/chr*.done $O/chr*.failed 2>/dev/null | wc -l)
  [ $n -ge 22 ] && break
  c=""
  for k in $(seq 1 22); do
    if [ ! -f $O/chr$k.done ] && [ ! -f $O/chr$k.failed ] && [ -f $(vcfof $k).md5ok ]; then c=$k; break; fi
  done
  if [ -z "$c" ]; then sleep 30; continue; fi
  import_chr $c
done
echo "$(date +%T) ALL DONE ($(ls $O/chr*.done | wc -l) done, $(ls $O/chr*.failed 2>/dev/null | wc -l) failed)"
