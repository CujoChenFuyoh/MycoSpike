#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

usage() {
  cat <<'USAGE'
Usage:
  mycospike_collect_figure_data.sh --wd WORKDIR --gene GENE_FASTA [options]

Collect all completed Step3-5 plotting inputs into WORKDIR/figure_data.
No mapping, read simulation, assembly or R plotting is performed.

Options:
  --wd DIR             MycoSpike working directory (required)
  --plan FILE          plan path relative to WD or absolute
                       default: input/mycospike/mycospike_permutation_plan.tsv
  --root DIR           permutation root relative to WD or absolute
                       default: temp/mycospike_permutation
  --gene FILE          target-gene FASTA (required)
  --out DIR            managed output directory; default depends on mode
  --allow-partial      export available files and a missing-result audit to
                       WD/figure_data_partial (default strict: WD/figure_data)
  --sites FILE         optional validated-site source TSV
  --catalogue FILE     optional catalogue TSV; required with --sites
  --require-base-evidence  require contig cs and both raw/Q20 read-count tables
USAGE
}

WD=""
PLAN="input/mycospike/mycospike_permutation_plan.tsv"
ROOT="temp/mycospike_permutation"
GENE=""
OUT=""
SITES=""
CATALOGUE=""
REQUIRE_BASE_EVIDENCE=0
ALLOW_PARTIAL=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --wd) WD="$2"; shift 2;;
    --plan) PLAN="$2"; shift 2;;
    --root) ROOT="$2"; shift 2;;
    --gene) GENE="$2"; shift 2;;
    --out) OUT="$2"; shift 2;;
    --sites) SITES="$2"; shift 2;;
    --catalogue) CATALOGUE="$2"; shift 2;;
    --require-base-evidence) REQUIRE_BASE_EVIDENCE=1; shift;;
    --allow-partial) ALLOW_PARTIAL=1; shift;;
    -h|--help) usage; exit 0;;
    *) echo "[ERROR] Unknown option: $1" >&2; usage; exit 1;;
  esac
done

: "${WD:?Use --wd WORKDIR}"
: "${GENE:?Use --gene GENE_FASTA}"
if [[ -n "$SITES" || -n "$CATALOGUE" ]]; then
  [[ -n "$SITES" && -n "$CATALOGUE" ]] || { echo '[ERROR] Use --sites and --catalogue together' >&2; exit 1; }
fi

WD="$(cd "$WD" && pwd)"
cd "$WD"
[[ -s "$GENE" ]] || { echo "[ERROR] Missing gene FASTA: $GENE" >&2; exit 1; }
[[ -s "$PLAN" ]] || { echo "[ERROR] Missing plan: $PLAN" >&2; exit 1; }
if [[ "$ALLOW_PARTIAL" -eq 1 ]]; then
  OUT="${OUT:-$WD/figure_data_partial}"
else
  OUT="${OUT:-$WD/figure_data}"
  mkdir -p result
  python3 "$SCRIPT_DIR/mycospike_collect_map_results.py" \
    --summary "$WD/result/mycospike_split_pipeline_summary.tsv" \
    --plan "$PLAN" \
    --root "$ROOT" \
    --out "$WD/result/mycospike_target_gene_map_merged.tsv" \
    --wd "$WD"
  bash "$SCRIPT_DIR/mycospike_collect_supplementary_downstream.sh" "$WD" "$ROOT"
fi

CMD=(python3 "$SCRIPT_DIR/mycospike_collect_figure_data.py"
  --wd "$WD" --plan "$PLAN" --root "$ROOT" --gene "$GENE" --out "$OUT")
[[ "$REQUIRE_BASE_EVIDENCE" -eq 0 ]] || CMD+=(--require-base-evidence)
[[ "$ALLOW_PARTIAL" -eq 0 ]] || CMD+=(--allow-partial)
if [[ -n "$SITES" ]]; then
  CMD+=(--sites "$SITES" --catalogue "$CATALOGUE")
fi
printf '[COMMAND]'; printf ' %q' "${CMD[@]}"; printf '\n'
"${CMD[@]}"

if [[ "$ALLOW_PARTIAL" -eq 1 ]]; then
  test -s "$OUT/PARTIAL.json"
  test -s "$OUT/missing_results.tsv"
  echo "[DONE] Partial export (not the complete plotting bundle): $OUT"
else
  test -s "$OUT/COMPLETE.json"
  echo "[DONE] Download this complete directory to the local Windows work directory: $OUT"
fi
test -s "$OUT/FILE_MANIFEST.tsv"
