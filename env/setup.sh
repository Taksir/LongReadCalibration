#!/usr/bin/env bash
# Environment setup for the LongReadCalibration repository.
# Tested on Ubuntu 24.04, Python 3.13, as root in a cloud container.
# Safe to run again: each step skips work that is already done.
set -euo pipefail
export DEBIAN_FRONTEND=noninteractive

APT_PKGS=(
  samtools minimap2 bedtools tabix
)
missing=()
for p in "${APT_PKGS[@]}"; do
  dpkg -s "$p" >/dev/null 2>&1 || missing+=("$p")
done
if [ "${#missing[@]}" -gt 0 ]; then
  apt-get update -qq
  apt-get install -y -qq --no-install-recommends "${missing[@]}"
fi

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
python3 -m pip install --quiet --break-system-packages -r "$REPO_ROOT/env/requirements.txt"

echo "setup done"
for t in samtools minimap2 bedtools; do
  printf '%s\t%s\n' "$t" "$(command -v "$t" || echo MISSING)"
done
