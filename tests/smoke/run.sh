#!/bin/bash
# Smoke test: run BacGWASim from this source tree on a tiny config (random tree, a
# 0..N-1 user tree, a user tree with isolate names), then check outputs.
# Usage: tests/smoke/run.sh <work_dir> [cores]
# Needs the BacGWASim tools (bacgwasim-simbac, snp-sites, bcftools, plink, gcta64) on PATH.
set -euo pipefail
SRC=$(cd "$(dirname "$0")/../.." && pwd)
WORK=${1:?usage: run.sh <work_dir> [cores]}
CORES=${2:-2}
mkdir -p "$WORK"
cd "$WORK"
export PYTHONPATH="$SRC/src${PYTHONPATH:+:$PYTHONPATH}"
python -m bacgwasim.main --config "$SRC/tests/smoke/config.yaml" \
    --output-dir smoke_results --cores "$CORES" --latency-wait 30
python "$SRC/tests/smoke/check.py" smoke_results
# Same config on a user tree (40 tips, overrides num_species)
python -m bacgwasim.main --config "$SRC/tests/smoke/config.yaml" \
    --user-tree "$SRC/tests/smoke/tree.nwk" \
    --output-dir smoke_tree_results --cores "$CORES" --latency-wait 30
python "$SRC/tests/smoke/check.py" smoke_tree_results
# User tree with isolate names (13 tips)
python -m bacgwasim.main --config "$SRC/tests/smoke/config.yaml" \
    --user-tree "$SRC/tests/smoke/tree_named.nwk" \
    --output-dir smoke_named_results --cores "$CORES" --latency-wait 30
python "$SRC/tests/smoke/check.py" smoke_named_results
