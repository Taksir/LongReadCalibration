#!/usr/bin/env bash
# Build the six main figures and the ten supplementary figures from files in results/. Run after env/setup.sh. Usage: bash figures/make_all.sh
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
for s in make_main1_depth.py make_main2_shared.py make_main3_biology.py make_main4_calibration.py make_main5_tissue.py make_main6_needs.py \
         make_fig1_overview.py make_fig2_rankings.py make_fig3_simulation.py make_fig4_sgnex.py make_fig5_stopping.py make_fig6_copied.py \
         make_fig7_value.py make_fig8_panels.py make_fig9_budget.py make_fig10_longbench.py; do
  echo "== $s"; python3 "$s"
done
ls -l *.pdf
