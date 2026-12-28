#!/usr/bin/env bash
set -euo pipefail

DEFAULT_CONFIG="configs/gatk.conf"
OUTPUT_ROOT="testing_results"
ROUND_ID=""
ROUND_DIR=""
FORCE=false

usage() {
  cat <<'USAGE'
Usage: bash start_testing_miner.sh [OPTIONS]

GATK-only offline round tester. The default config is configs/gatk.conf.

Options:
  --round-id ID    Evaluate samples/<ID>
  --round-dir DIR  Evaluate the specified round directory
  --output DIR     Save results under DIR (default: testing_results)
  --force          Run even when a result already exists
  -h, --help       Show this help
USAGE
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --round-id) [[ $# -ge 2 ]] || { echo '--round-id needs a value' >&2; exit 2; }; ROUND_ID="$2"; shift 2 ;;
    --round-dir) [[ $# -ge 2 ]] || { echo '--round-dir needs a directory' >&2; exit 2; }; ROUND_DIR="$2"; shift 2 ;;
    --output) [[ $# -ge 2 ]] || { echo '--output needs a directory' >&2; exit 2; }; OUTPUT_ROOT="$2"; shift 2 ;;
    --force) FORCE=true; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
  esac
done

[[ -z "$ROUND_ID" || -z "$ROUND_DIR" ]] || { echo 'Use only one of --round-id and --round-dir.' >&2; exit 2; }
if [[ -z "$ROUND_DIR" ]]; then
  [[ -n "$ROUND_ID" ]] || { echo 'Specify --round-id or --round-dir.' >&2; exit 2; }
  ROUND_DIR="samples/$ROUND_ID"
  if [[ ! -d "$ROUND_DIR" ]]; then
    while IFS= read -r metadata; do
      candidate_id=$(jq -r '.round_id // empty' "$metadata" 2>/dev/null || true)
      if [[ "$candidate_id" == "$ROUND_ID" ]]; then
        ROUND_DIR=$(dirname "$metadata")
        break
      fi
    done < <(find samples -mindepth 2 -maxdepth 3 -type f -name metadata.json -print 2>/dev/null)
  fi
fi
[[ -d "$ROUND_DIR" ]] || { echo "Round directory not found: $ROUND_DIR" >&2; exit 1; }
[[ -f "$DEFAULT_CONFIG" ]] || { echo "GATK config not found: $DEFAULT_CONFIG" >&2; exit 1; }
[[ -f "$ROUND_DIR/metadata.json" ]] || { echo "metadata.json not found: $ROUND_DIR" >&2; exit 1; }
if command -v python3 >/dev/null 2>&1; then
  PYTHON_BIN=$(command -v python3)
elif command -v python >/dev/null 2>&1; then
  PYTHON_BIN=$(command -v python)
else
  echo 'Python 3 is required (python3 or python command not found).' >&2
  exit 1
fi

REGION=$(jq -r '.region // empty' "$ROUND_DIR/metadata.json")
[[ -n "$REGION" && "$REGION" != "null" ]] || { echo "Region missing from $ROUND_DIR/metadata.json" >&2; exit 1; }

for file in input.bam input.bam.bai truth.vcf.gz truth.vcf.gz.tbi mutations.vcf.gz mutations.vcf.gz.tbi; do
  [[ -s "$ROUND_DIR/$file" ]] || { echo "Required file missing or empty: $ROUND_DIR/$file" >&2; exit 1; }
done

safe_id=$(basename "$ROUND_DIR")
RESULT_DIR="$OUTPUT_ROOT/$safe_id"
if [[ "$FORCE" != true && -f "$RESULT_DIR/.complete" ]]; then
  echo "SKIP $safe_id: result already exists (use --force to rerun)"
  exit 0
fi
mkdir -p "$RESULT_DIR"
cp "$ROUND_DIR/metadata.json" "$RESULT_DIR/metadata.json"

echo "ROUND: $safe_id"
echo "REGION: $REGION"
echo "CONFIG: $DEFAULT_CONFIG"
echo "CALLER: GATK"
echo "Starting offline score..."

CHROM=${REGION%%:*}
SDF_DIR="datasets/reference/$CHROM/$CHROM.sdf"
SDF_FILES=(done mainIndex nameIndex0 namedata0 namepointer0 progress seqdata0 seqpointer0 sequenceIndex0 summary.txt)
mkdir -p "$SDF_DIR"
sdf_complete=true
for sdf_file in "${SDF_FILES[@]}"; do
  [[ -s "$SDF_DIR/$sdf_file" ]] || sdf_complete=false
done
if [[ "$sdf_complete" != true ]]; then
  echo "SDF missing for $CHROM; downloading required files..."
  for sdf_file in "${SDF_FILES[@]}"; do
    [[ -s "$SDF_DIR/$sdf_file" ]] && continue
    sdf_tmp="$SDF_DIR/$sdf_file.tmp"
    echo "  SDF FILE $CHROM/$sdf_file"
    if ! curl -fSL --show-error --proto '=https' --proto-redir '=https' \
      --retry 2 --retry-delay 2 --max-time 900 \
      -o "$sdf_tmp" "https://api.theminos.ai/reference/$CHROM/$CHROM.sdf/$sdf_file"; then
      rm -f "$sdf_tmp"
      echo "SDF download failed: $CHROM/$sdf_file" >&2
      exit 1
    fi
    [[ -s "$sdf_tmp" ]] || { rm -f "$sdf_tmp"; echo "SDF file is empty: $CHROM/$sdf_file" >&2; exit 1; }
    mv "$sdf_tmp" "$SDF_DIR/$sdf_file"
  done
fi

STAGE_DIR=$(mktemp -d "${TMPDIR:-/tmp}/minos-score-XXXXXX")
cleanup_stage() { rm -rf "$STAGE_DIR"; }
trap cleanup_stage EXIT
stage_file() {
  local name="$1" source
  source="$(cd "$ROUND_DIR" && pwd)/$name"
  ln "$source" "$STAGE_DIR/$name" 2>/dev/null || cp -p "$source" "$STAGE_DIR/$name"
}
stage_file input.bam
stage_file truth.vcf.gz
stage_file mutations.vcf.gz

set +e
"$PYTHON_BIN" neurons/miner.py --score \
  --bam "$STAGE_DIR/input.bam" \
  --truth "$STAGE_DIR/truth.vcf.gz" \
  --mutations "$STAGE_DIR/mutations.vcf.gz" \
  --region "$REGION" \
  --config "$DEFAULT_CONFIG" \
  2>&1 | tee "$RESULT_DIR/score.txt"
score_status=${PIPESTATUS[0]}
set -e
if [[ "$score_status" -ne 0 ]]; then
  rm -f "$RESULT_DIR/.complete"
  echo "Score failed (exit code $score_status). See $RESULT_DIR/score.txt" >&2
  exit "$score_status"
fi
touch "$RESULT_DIR/.complete"
