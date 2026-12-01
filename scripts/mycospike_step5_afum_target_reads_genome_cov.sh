#!/usr/bin/env bash
# Step5: independent target-only and mixed-QC whole-genome coverage branches.
# Uses the active environment's Python, minimap2 and samtools; no scheduler calls.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec python3 "$SCRIPT_DIR/mycospike_genome_coverage.py" "$@"
