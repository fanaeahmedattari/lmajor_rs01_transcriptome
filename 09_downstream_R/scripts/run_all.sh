#!/usr/bin/env bash
# Full downstream pipeline: 01 -> 06. Usage: bash scripts/run_all.sh
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p logs
rm -f output/rdata/* output/tables/* output/figures/*
for s in scripts/0[1-6]_*.R; do echo "== $s"; Rscript "$s"; done 2>&1 | tee logs/run.log
