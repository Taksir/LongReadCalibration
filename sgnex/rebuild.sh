#!/bin/bash
# Rebuild the SG-NEx class maps and the class counts of one cell line from the public files, in a fresh directory,
# and compare with the committed results.
#   SGNEX_WORK=/tmp/work2 bash sgnex/rebuild.sh K562 [ONLY_SAMPLES_COMMA_LIST]
# Steps: inputs (download, checksum, sequin filter, spike_in.rds -> TSV), gene models, class matrices, digests,
# BAM download + reduction (restartable), digest of the reduced files.
# Afterwards (one test configuration): python -m sgnex.experiment prep T; python -m sgnex.experiment run T
# with SGNEX_WORK set; tables with SGNEX_OUT=DIR python -m sgnex.analyze (never write over results/sgnex).
set -euo pipefail
LINE=${1:?cell line, a name under "lines" in sgnex/config.json}
ONLY=${2:-}
cd "$(dirname "$0")/.."
export PYTHONPATH=src:.
W=${SGNEX_WORK:?set SGNEX_WORK to a fresh directory}
mkdir -p "$W/reduced"
python3 -m sgnex.inputs --work "$W"
[ -f "$W/models.pkl" ] || python3 -m sgnex.models "$W/ref/Homo_sapiens.GRCh38.91.gtf" "$W/models.pkl" "$W/ref/sequin.gtf"
[ -f "$W/mats.pkl" ] || python3 -m sgnex.mats "$W/models.pkl" "$W/mats.pkl"
python3 -m sgnex.digest models "$W/models.pkl" | tee "$W/digests.tsv"
python3 -m sgnex.digest mats "$W/mats.pkl" | tee -a "$W/digests.tsv"
cp data_manifest.tsv "$W/manifest.tsv"   # the rebuild must not touch the committed manifest
python3 -m sgnex.fetch_reduce --line "$LINE" --manifest "$W/manifest.tsv" ${ONLY:+--only "$ONLY"}
python3 -m sgnex.digest reduced "$W/reduced" > "$W/reduced_digests.tsv"
