#!/usr/bin/env bash
# Simulation pipeline. Every step is restartable: finished shards and chunks are skipped.
# Usage: bash sim/run_all.sh WORKDIR   (WORKDIR holds the Ensembl 91 gene pickle and the K562 expression CSV, see below)
set -euo pipefail
W=${1:?work dir}
cd "$(dirname "$0")/.."
# inputs (not in the repository): $W/ens91_genes.pkl = pickle of voilr.gtf.read_gtf_exons on Homo_sapiens.GRCh38.91.gtf
#   $W/k562_salmon_sr.csv = tx_name,gene_name,estimates,runname,ntotal of method salmon_sr, cellLine K562, from the SG-NEx RDS
[ -f "$W/universe.pkl" ] || python3 sim/build_universe.py --gtf-cache "$W/ens91_genes.pkl" --expr "$W/k562_salmon_sr.csv" --out-dir "$W"
python3 sim/readlevel_check.py --universe "$W/universe.pkl" --out results/sim/readlevel_check.tsv
python3 sim/cardinality_check.py --universe "$W/universe.pkl" --out results/sim/cardinality_check.tsv
python3 sim/run_sim.py --universe "$W/universe.pkl" --out "$W/main" --variant main --workers 4
python3 sim/model_check.py --universe "$W/universe.pkl" --out results/sim/model_check.tsv --workers 4
for v in $(python3 -c "import json;print(' '.join(json.load(open('sim/config.json'))['variants']))"); do
  python3 sim/run_sim.py --universe "$W/universe.pkl" --out "$W/$v" --variant "$v" --workers 4
done
python3 sim/analyze_model_check.py --in results/sim/model_check.tsv --out results/sim/model_check_summary.tsv
for v in main $(python3 -c "import json;print(' '.join(json.load(open('sim/config.json'))['variants']))"); do
  python3 sim/analyze.py --run "$W/$v" --variant "$v" --out "results/sim/$v"
done
# tables for the two baselines added on 2026-12-11 (fewest short reads, variance ranking at the grid size)
python3 sim/added_tables.py --runs "$W" --variants main,design_rep4,design_indep,pilot10 --out results/sim/added
# diagnostics of the Fisher form at the true usage (the `oracle` arm), run separately from the main analysis
python3 sim/diag_oracle.py --universe "$W/universe.pkl" --main "$W/main" --indep "$W/design_indep" --out results/sim/diag_oracle
python3 sim/diag_oracle_prior.py --universe "$W/universe.pkl" --out results/sim/diag_oracle_prior.tsv
python3 sim/make_summary_tables.py --out results/sim/summary_tables.md
mkdir -p results/sim/figures
python3 sim/fig_model_check.py --in results/sim/model_check.tsv --out results/sim/figures/model_check.png
python3 sim/fig_policies.py --scenarios results/sim/main/scenarios.tsv --out results/sim/figures/policies_main.png
python3 sim/fig_sensitivity.py --root results/sim --out results/sim/figures/sensitivity.png
python3 sim/fig_sources.py --in results/sim/main/gain_by_stratum.tsv --out results/sim/figures/gain_sources_main.png
