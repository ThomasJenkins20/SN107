#!/usr/bin/env python3
"""Collect one top-miner JSON record per Minos round."""
import argparse, json, sys, time
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request, urlopen

BASE_URL = "https://api.theminos.ai"

def now(): return datetime.now(timezone.utc).isoformat()
def get_json(url):
    req = Request(url, headers={"Accept": "application/json", "User-Agent": "minos-top-miners/1.0"})
    with urlopen(req, timeout=30) as response: return json.load(response)

def fetch_rounds(count):
    rows, seen, offset = [], set(), 0
    page_limit = min(max(1, count), 100)
    while len(rows) < count:
        batch = (get_json(f"{BASE_URL}/scoring/rounds?limit={page_limit}&offset={offset}").get("rounds") or [])
        if not batch:
            break
        before = len(rows)
        for row in batch:
            rid = row.get("round_id")
            if rid and rid not in seen:
                seen.add(rid)
                rows.append(row)
                if len(rows) >= count:
                    break
        added = len(rows) - before
        print(f"ROUND API page offset={offset} requested={page_limit} returned={len(batch)} new={added}", flush=True)
        if added == 0:
            print("ROUND API returned no new round IDs; stopping pagination.", file=sys.stderr)
            break
        offset += len(batch)
        if len(batch) < page_limit:
            break
    return rows[:count]

def valid_complete(record, expected_id):
    if not isinstance(record, dict) or record.get("round_id") != expected_id or record.get("collection_status") != "revealed": return False
    top = record.get("top_miner")
    return isinstance(top, dict) and top.get("rank") == 1 and top.get("current_score") is not None

def collect_one(info):
    rid = info["round_id"]
    result = {"round_id": rid, "region": info.get("region"), "round_status": info.get("status"), "queried_at": now()}
    try: payload = get_json(f"{BASE_URL}/scoring/rounds/{quote(rid, safe='')}/leaderboard")
    except (HTTPError, URLError, TimeoutError, ValueError) as exc: return {**result, "collection_status": "error", "error": str(exc)}
    meta = payload.get("round") if isinstance(payload.get("round"), dict) else {}
    result.update({"round_status": meta.get("status", result["round_status"]), "region": meta.get("region", result["region"]), "identity_revealed": meta.get("identity_revealed")})
    entries = payload.get("entries")
    if not isinstance(entries, list): return {**result, "collection_status": "error", "error": "leaderboard response has no entries array"}
    ranked = sorted((e for e in entries if isinstance(e, dict) and e.get("rank") is not None), key=lambda e: e["rank"])
    if not ranked: return {**result, "collection_status": "pending_reveal" if result.get("identity_revealed") is not True else "no_ranked_entries"}
    top = ranked[0]
    return {**result, "collection_status": "revealed", "scoring_version": top.get("scoring_version") or payload.get("scoring_version"), "top_miner": top, "score_source": {"official_rank_field": "current_score", "raw_score_field": "combined_final", "validator_count": top.get("validator_count")}}

def atomic_write(path, value):
    temp = path.with_suffix(path.suffix + ".tmp"); temp.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n"); temp.replace(path)

def main():
    parser = argparse.ArgumentParser(description="Collect top miners into one JSON file per round")
    parser.add_argument("--count", type=int, default=20, help="number of recent rounds to inspect")
    parser.add_argument("--round-id", action="append", help="exact round ID (repeatable)")
    parser.add_argument("--output-dir", default="top_miner_infos", help="round JSON directory")
    parser.add_argument("--force", action="store_true", help="re-query complete revealed rounds")
    args = parser.parse_args()
    if args.count < 1: parser.error("--count must be positive")
    try: rounds = [{"round_id": r} for r in args.round_id] if args.round_id else fetch_rounds(args.count)
    except (HTTPError, URLError, TimeoutError, ValueError) as exc: print(f"Failed to fetch round list: {exc}", file=sys.stderr); return 1
    if not rounds: print("No rounds found", file=sys.stderr); return 1
    out = Path(args.output_dir); out.mkdir(parents=True, exist_ok=True)
    for i, info in enumerate(rounds, 1):
        rid = info["round_id"]; path = out / f"{rid}.json"; existing = None
        if path.is_file():
            try: existing = json.loads(path.read_text())
            except (OSError, json.JSONDecodeError): pass
        if not args.force and valid_complete(existing, rid): record = existing; print(f"[{i}/{len(rounds)}] SKIP {rid}", flush=True)
        else: print(f"[{i}/{len(rounds)}] FETCH {rid}", flush=True); record = collect_one(info); atomic_write(path, record)
        time.sleep(0.1)
    print(f"Saved {len(rounds)} round record(s) in {out}"); return 0

if __name__ == "__main__": raise SystemExit(main())
