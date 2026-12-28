#!/usr/bin/env bash
set -euo pipefail

: "${PLATFORM_URL:=https://api.theminos.ai}"
COUNT=30
OUT_DIR="samples"
FORCE=false
RETRIES=2
ROUND_ID=""
ROUND_IDS_FILE=""

usage() {
  cat <<'USAGE'
Usage: bash download.sh [OPTIONS]

  --count N              Download up to N recent finalized rounds from the API (default: 30)
  --round-id ID          Download one exact round ID
  --round-ids-file FILE  Download exact round IDs listed one per line
  --output DIR           Output directory (default: samples)
  --force                Re-download already complete rounds
  --retries N            Immediate retries for transient network errors (default: 2)
  --show-metadata [DIR]  Print stored round_id and region values
  -h, --help             Show this help

Exit codes:
  0  all processed rounds complete
  1  one or more rounds failed download or hash verification
  2  invalid command-line arguments
USAGE
}

if [[ "${1:-}" == "--show-metadata" ]]; then
  root="${2:-samples}"
  printf 'round_id\tregion\tstatus\tdirectory\n'
  if [[ -f "$root/index.json" ]]; then
    jq -r '.rounds[] | [.round_id // "NOT_FOUND", .region // "NOT_FOUND", (.status // "unknown"), (.directory // "")] | @tsv' "$root/index.json"
    exit 0
  fi
  for meta in "$root"/*/metadata.json; do
    [[ -f "$meta" ]] || continue
    jq -r '[.round_id // "NOT_FOUND", .region // "NOT_FOUND", (.status // "unknown"), (.directory // "")] | @tsv' "$meta"
  done
  exit 0
fi

while [[ $# -gt 0 ]]; do
  case "$1" in
    --count) [[ $# -ge 2 ]] || { echo '--count needs a number' >&2; exit 2; }; COUNT="$2"; shift 2 ;;
    --round-id) [[ $# -ge 2 ]] || { echo '--round-id needs a value' >&2; exit 2; }; ROUND_ID="$2"; shift 2 ;;
    --round-ids-file) [[ $# -ge 2 ]] || { echo '--round-ids-file needs a file' >&2; exit 2; }; ROUND_IDS_FILE="$2"; shift 2 ;;
    --output) [[ $# -ge 2 ]] || { echo '--output needs a directory' >&2; exit 2; }; OUT_DIR="$2"; shift 2 ;;
    --force) FORCE=true; shift ;;
    --retries) [[ $# -ge 2 ]] || { echo '--retries needs a number' >&2; exit 2; }; RETRIES="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
  esac
done
[[ "$COUNT" =~ ^[1-9][0-9]*$ ]] || { echo '--count must be a positive integer' >&2; exit 2; }
[[ "$RETRIES" =~ ^[0-9]+$ ]] || { echo '--retries must be a non-negative integer' >&2; exit 2; }
[[ -z "$ROUND_ID" || -z "$ROUND_IDS_FILE" ]] || { echo 'use only one of --round-id and --round-ids-file' >&2; exit 2; }
[[ -z "$ROUND_IDS_FILE" || -f "$ROUND_IDS_FILE" ]] || { echo "round ID file not found: $ROUND_IDS_FILE" >&2; exit 2; }
command -v curl >/dev/null || { echo 'curl is required' >&2; exit 1; }
command -v jq >/dev/null || { echo 'jq is required' >&2; exit 1; }
[[ "$PLATFORM_URL" == https://* || "$PLATFORM_URL" == http://localhost:* || "$PLATFORM_URL" == http://127.0.0.1:* ]] || {
  echo 'PLATFORM_URL must use HTTPS (HTTP is allowed only for localhost)' >&2
  exit 1
}

sha256_file() { if command -v sha256sum >/dev/null; then sha256sum "$1" | awk '{print $1}'; else shasum -a 256 "$1" | awk '{print $1}'; fi; }
expected_name() { case "$1" in input.bam|input.bam.bai|truth.vcf.gz|truth.vcf.gz.tbi|mutations.vcf.gz|mutations.vcf.gz.tbi) return 0;; *) return 1;; esac; }
rebuild_index() {
  local tmp="$OUT_DIR/index.json.tmp"
  mkdir -p "$OUT_DIR"
  find "$OUT_DIR" -mindepth 2 -maxdepth 2 -type f -name metadata.json -print0 \
    | xargs -0 -r jq -c '{round_id, region, status, directory, downloaded_at}' 2>/dev/null \
    | jq -s --sort-keys '{updated_at: (now | todateiso8601), rounds: (sort_by(.round_id) | reverse)}' > "$tmp" \
    && mv "$tmp" "$OUT_DIR/index.json"
}
retry_curl() {
  local output="$1" url="$2" attempt=0
  while :; do
    if curl -fSL --show-error --progress-bar --proto '=https' --proto-redir '=https' --max-time 900 -o "$output" "$url"; then return 0; fi
    rm -f "$output"
    (( attempt >= RETRIES )) && return 1
    attempt=$((attempt + 1))
    echo "  retry $attempt/$RETRIES" >&2
    sleep $((attempt * 2))
  done
}

declare -A ROUND_REGIONS=()
if [[ -n "$ROUND_ID" ]]; then
  rounds=("$ROUND_ID")
elif [[ -n "$ROUND_IDS_FILE" ]]; then
  mapfile -t rounds < <(sed '/^[[:space:]]*#/d; /^[[:space:]]*$/d' "$ROUND_IDS_FILE")
else
  page_limit=100
  offset=0
  rounds=()
  declare -A seen_round_ids=()
  while [[ ${#rounds[@]} -lt $COUNT ]]; do
    page=$(curl -fsSL --max-time 30 "$PLATFORM_URL/scoring/rounds?limit=$page_limit&offset=$offset") || {
      echo "Failed to fetch round page at offset=$offset" >&2
      break
    }
    returned=$(printf '%s' "$page" | jq '.rounds | length')
    new_count=0
    while IFS=$'\t' read -r rid region finalized; do
      [[ "$finalized" == true && -n "$rid" ]] || continue
      [[ -n "${seen_round_ids[$rid]:-}" ]] && continue
      seen_round_ids["$rid"]=1
      rounds+=("$rid")
      ROUND_REGIONS["$rid"]="$region"
      new_count=$((new_count + 1))
      [[ ${#rounds[@]} -ge $COUNT ]] && break
    done < <(printf '%s' "$page" | jq -r '.rounds[] | [.round_id // "", .region // "", (.is_finalized // false)] | @tsv')
    echo "ROUND API page offset=$offset requested=$page_limit returned=$returned new=$new_count total=${#rounds[@]}/$COUNT"
    (( new_count == 0 )) && { echo "ROUND API returned no new round IDs; stopping pagination." >&2; break; }
    (( returned < page_limit )) && break
    offset=$((offset + returned))
  done
fi
[[ ${#rounds[@]} -gt 0 ]] || { echo 'No drawn rounds found.' >&2; exit 1; }
echo "FOUND ${#rounds[@]} round(s); target=${COUNT}"
mkdir -p "$OUT_DIR"
rebuild_index
lock_dir="$OUT_DIR/.download.lock"
if ! mkdir "$lock_dir" 2>/dev/null; then
  echo "Another download is already running for $OUT_DIR" >&2
  exit 1
fi
trap 'rebuild_index; rmdir "$lock_dir" 2>/dev/null || true' EXIT
overall=0
round_index=0
round_total=${#rounds[@]}
for round_id in "${rounds[@]}"; do
  round_index=$((round_index + 1))
  echo "ROUND ${round_index}/${round_total} | ID ${round_id}"
  [[ "$round_id" =~ ^[0-9]{4}-[0-9]{2}-[0-9]{2}T.*([+-][0-9]{2}:[0-9]{2}|Z)$ ]] || { echo "invalid round_id: $round_id" >&2; overall=1; continue; }
  dir="$OUT_DIR/$round_id"
  mkdir -p "$dir"
  if [[ "$FORCE" != true && -f "$dir/metadata.json" ]] && jq -e '.status == "complete"' "$dir/metadata.json" >/dev/null 2>&1; then
    echo "VERIFY existing files: $round_id"
    valid=true
    for file in input.bam input.bam.bai truth.vcf.gz truth.vcf.gz.tbi mutations.vcf.gz mutations.vcf.gz.tbi; do
      [[ -s "$dir/$file" ]] || valid=false
    done
    if [[ "$valid" == true ]]; then echo "SKIP $round_id already complete"; continue; fi
    echo "REPAIR $round_id incomplete existing files"
  fi
  echo "FETCH metadata $round_id"
  response=""
  for attempt in $(seq 0 "$RETRIES"); do
    response=$(curl -fsSL --max-time 30 "$PLATFORM_URL/verification/round/$round_id" 2>/dev/null) && break
    response=""
    [[ "$attempt" -lt "$RETRIES" ]] && sleep $(( (attempt + 1) * 2 ))
  done
  [[ -n "$response" ]] || { echo "FAILED $round_id: metadata request" >&2; overall=1; continue; }
  echo "METADATA received $round_id"
  printf '%s' "$response" | jq '.' > "$dir/response.json"
  response_round_id=$(printf '%s' "$response" | jq -r '.round_id // empty')
  [[ "$response_round_id" == "$round_id" ]] || { echo "FAILED $round_id: round_id mismatch" >&2; overall=1; continue; }
  if ! jq -e '(.round_id | type == "string") and (.reveal.files | type == "array")' >/dev/null <<<"$response"; then
    jq -n --arg round_id "$round_id" --arg directory "$dir" --arg reason "no downloadable files in API response" --arg checked_at "$(date -u +%Y-%m-%dT%H:%M:%SZ)" \
      '{round_id:$round_id,directory:$directory,status:"failed",reason:$reason,checked_at:$checked_at}' \
      > "$dir/metadata.json"
    echo "FAILED $round_id: no downloadable files (will retry next run)" >&2
    overall=1
    continue
  fi
  echo "FILES listed $round_id"
  region="${ROUND_REGIONS[$round_id]:-}"
  [[ -n "$region" ]] || region=$(printf '%s' "$response" | jq -r '.region // .task.region // .draw.region // empty')
  printf '%s' "$response" | jq --arg region "$region" --arg directory "$dir" --arg downloaded_at "$(date -u +%Y-%m-%dT%H:%M:%SZ)" \
    '. + {region: (if $region == "" then (.region // null) else $region end), directory: $directory, downloaded_at: $downloaded_at}' \
    > "$dir/metadata.json"
  failed=0
  file_index=0
  while IFS=$'\t' read -r name url; do
    file_index=$((file_index + 1))
    expected_name "$name" || { echo "unexpected file $round_id/$name" >&2; failed=1; continue; }
    [[ "$url" == https://* ]] || { echo "non-HTTPS URL $round_id/$name" >&2; failed=1; continue; }
    echo "ROUND ${round_index}/${round_total} | FILE ${file_index}/6 | $name" >&2
    retry_curl "$dir/$name.partial" "$url" && { mv "$dir/$name.partial" "$dir/$name"; echo "  downloaded $name" >&2; } || { echo "download failed $round_id/$name" >&2; rm -f "$dir/$name.partial"; failed=1; }
  done < <(printf '%s' "$response" | jq -r '.reveal.files[] | [.name, .url] | @tsv')
  for file in input.bam input.bam.bai truth.vcf.gz truth.vcf.gz.tbi mutations.vcf.gz mutations.vcf.gz.tbi; do
    [[ -s "$dir/$file" ]] || { echo "missing $round_id/$file" >&2; failed=1; }
  done
  for pair in 'bam:input.bam' 'truth_vcf:truth.vcf.gz' 'mutations_vcf:mutations.vcf.gz'; do
    field=${pair%%:*}; file=${pair##*:}; expected=$(printf '%s' "$response" | jq -r ".file_hashes.$field // empty")
    [[ -f "$dir/$file" ]] || { echo "missing $round_id/$file" >&2; failed=1; continue; }
    if [[ -n "$expected" && "$(sha256_file "$dir/$file")" != "$expected" ]]; then
      echo "warning: hash mismatch $round_id/$file" >&2
    fi
  done
  if [[ "$failed" -eq 0 ]]; then
    tmp="$dir/metadata.json.tmp"
    jq '.status = "complete"' "$dir/metadata.json" > "$tmp" && mv "$tmp" "$dir/metadata.json"
    echo "VERIFY files: $round_id"
    echo "OK $round_id"
  else
    tmp="$dir/metadata.json.tmp"
    jq '.status = "failed"' "$dir/metadata.json" > "$tmp" && mv "$tmp" "$dir/metadata.json"
    echo "FAILED $round_id" >&2
    overall=1
  fi
done
exit "$overall"
