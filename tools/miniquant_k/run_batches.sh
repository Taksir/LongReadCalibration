#!/usr/bin/env bash
# Run miniQuant cal_K_value on each batch GTF. Skips finished batches. Usage: run_batches.sh BATCHDIR OUTDIR JOBS MEM_KB
B=$1; O=$2; J=$3; MEM=$4
M=/tmp/mq/code/Supplementary_code/miniQuant/isoform_quantification/main.py
mkdir -p "$O"
one() {
  f=$1; b=$(basename "$f" .gtf)
  [ -s "$O/$b/kvalues_gene.out" ] && [ -f "$O/$b/DONE" ] && exit 0
  ( ulimit -v $MEM; timeout 25m python3 -W ignore $M cal_K_value -gtf "$f" -t 1 -o "$O/$b" ) > "$O/$b.log" 2>&1
  rc=$?
  if [ $rc -eq 0 ] && [ -s "$O/$b/kvalues_gene.out" ]; then touch "$O/$b/DONE"; rm -rf "$O/$b/temp"; else echo "$b rc=$rc" >> "$O/FAILED"; fi
}
export -f one; export O MEM M
ls "$B"/batch_*.gtf | xargs -P "$J" -I{} bash -c 'one {}'
echo ALLDONE >> "$O/STATUS"
