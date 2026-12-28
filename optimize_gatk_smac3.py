#!/usr/bin/env python3
"""Optimize one GATK round with SMAC3."""
import argparse, csv, json, re, shutil, subprocess, sys, tempfile, time
from pathlib import Path

try:
    import ConfigSpace as CS
    from smac import HyperparameterOptimizationFacade, Scenario
except ImportError:
    print("SMAC3 is required: python -m pip install smac", file=sys.stderr); raise SystemExit(2)

FILES = ("input.bam", "truth.vcf.gz", "mutations.vcf.gz")
class TargetReached(Exception): pass

def write_config(base, params, output):
    lines, seen = [], set()
    for line in base.read_text().splitlines():
        key = line.split("=", 1)[0].strip() if "=" in line and not line.lstrip().startswith("#") else ""
        if key in params: lines.append(f"{key}={params[key]}"); seen.add(key)
        else: lines.append(line)
    for key, value in params.items():
        if key not in seen: lines.append(f"{key}={value}")
    output.write_text("\n".join(lines) + "\n")

def record_trial(path, row):
    with path.open("a") as f: f.write(json.dumps(row, ensure_ascii=False) + "\n")
    csv_path = path.with_suffix(".csv"); exists = csv_path.exists()
    with csv_path.open("a", newline="") as f:
        fields = ["trial", "status", "score", "best_score_after_trial", "improved", "elapsed_seconds", "parameters", "error"]
        writer = csv.DictWriter(f, fieldnames=fields)
        if not exists: writer.writeheader()
        writer.writerow({k: (json.dumps(v, ensure_ascii=False) if k == "parameters" else v) for k, v in row.items()})

def score_round(directory, region, config, log_path=None):
    with tempfile.TemporaryDirectory(prefix="minos-smac-") as temp:
        stage = Path(temp)
        for name in FILES:
            source = directory / name
            try: (stage / name).hardlink_to(source)
            except OSError: shutil.copy2(source, stage / name)
        cmd = [sys.executable, "neurons/miner.py", "--score", "--bam", str(stage / "input.bam"), "--truth", str(stage / "truth.vcf.gz"), "--mutations", str(stage / "mutations.vcf.gz"), "--region", region, "--config", str(config)]
        started = time.monotonic(); run = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if log_path is not None:
            log_path.write_text(run.stdout)
        match = re.search(r"COMBINED_FINAL\s+([0-9.]+)", run.stdout)
        print(f"TRIAL elapsed={time.monotonic()-started:.1f}s score={(match.group(1) if match else 'FAILED')}", flush=True)
        return float(match.group(1)) if match and run.returncode == 0 else 0.0

def docker_ready():
    try:
        result = subprocess.run(["docker", "info"], stdout=subprocess.DEVNULL,
                                stderr=subprocess.PIPE, text=True, timeout=10)
    except (OSError, subprocess.TimeoutExpired) as exc:
        return False, str(exc)
    return result.returncode == 0, result.stderr.strip() or "Docker daemon is not running"

def locate(samples, rid):
    direct = Path(samples) / rid
    if (direct / "input.bam").is_file(): return direct
    for meta in Path(samples).glob("*/metadata.json"):
        try: data = json.loads(meta.read_text())
        except (OSError, json.JSONDecodeError): continue
        if data.get("round_id") == rid: return meta.parent
    return None

def main():
    p = argparse.ArgumentParser(description="Optimize one GATK round with SMAC3")
    p.add_argument("--round-id", required=True); p.add_argument("--samples", default="samples"); p.add_argument("--config", default="configs/gatk.conf")
    p.add_argument("--trials", type=int, default=50); p.add_argument("--target-score", type=float); p.add_argument("--output", default="smac3_results"); p.add_argument("--seed", type=int, default=42)
    a = p.parse_args()
    if a.trials < 1: p.error("--trials must be positive")
    directory = locate(a.samples, a.round_id)
    if directory is None: p.error(f"round not found: {a.round_id}")
    base = Path(a.config)
    if not base.is_file(): p.error(f"config not found: {base}")
    metadata = json.loads((directory / "metadata.json").read_text()); region = metadata.get("region")
    if not region: p.error("region missing from metadata.json")
    missing = [f for f in FILES if not (directory / f).is_file()]
    if missing: p.error(f"missing round files: {', '.join(missing)}")
    ready, docker_error = docker_ready()
    if not ready:
        p.error(f"Docker is unavailable; start the Docker daemon before optimization: {docker_error}")
    out = Path(a.output) / a.round_id; out.mkdir(parents=True, exist_ok=True)
    history = out / "trial_history.jsonl"
    # Each invocation is an independent SMAC experiment.  Do not restore or
    # append results from an earlier invocation.
    history.write_text("")
    csv_history = history.with_suffix(".csv")
    if csv_history.exists(): csv_history.unlink()
    cs = CS.ConfigurationSpace(seed=a.seed)
    cs.add_hyperparameters([
        CS.Integer('min_base_quality_score', (0, 30)), CS.Integer('min_mapping_quality_score', (0, 50)),
        CS.Integer('base_quality_score_threshold', (0, 30)), CS.Float('standard_min_confidence_threshold_for_calling', (10.0, 60.0)),
        CS.Integer('min_pruning', (1, 6)), CS.Integer('max_alternate_alleles', (1, 12)), CS.Integer('min_dangling_branch_length', (1, 10)),
        CS.Integer('max_num_haplotypes_in_population', (32, 256)), CS.Float('adaptive_pruning_initial_error_rate', (0.0001, 0.01), log=True),
        CS.Float('pruning_lod_threshold', (0.5, 6.0), log=True),
    ])
    counter = [0]
    best = {"score": 0.0, "params": None, "trial": None}
    def target(config, seed=0):
        number = counter[0]; counter[0] += 1
        params = dict(config); path = out / f"trial_{number}.conf"; write_config(base, params, path)
        started = time.monotonic(); score = score_round(directory, region, path, out / f"trial_{number}.stdout.log"); elapsed = round(time.monotonic() - started, 2)
        previous = best["score"]; improved = score > previous
        if improved: best.update(score=score, params=params, trial=number); write_config(base, params, out / "incumbent.conf")
        record_trial(history, {"trial": number, "status": "complete" if score > 0 else "failed", "score": score if score > 0 else None, "best_score_after_trial": best["score"], "improved": improved, "elapsed_seconds": elapsed, "parameters": params, "error": None if score > 0 else "COMBINED_FINAL not found or scoring command failed"})
        if a.target_score is not None and score >= a.target_score: raise TargetReached()
        return 1.0 - score
    smac_dir = out / "smac3_run"
    scenario = Scenario(cs, output_directory=str(smac_dir), deterministic=True, n_trials=a.trials, seed=a.seed)
    smac = HyperparameterOptimizationFacade(scenario, target, overwrite=True)
    try:
        smac.optimize()
    except TargetReached:
        print(f"Target score reached: {best['score']:.6f} >= {a.target_score:.6f}; stopping.", flush=True)
    if best["params"] is None: p.error("SMAC3 produced no valid score")
    write_config(base, best["params"], out / "best_config.conf")
    (out / "best_params.json").write_text(json.dumps(best["params"], indent=2) + "\n")
    (out / "best_score.json").write_text(json.dumps({"round_id": a.round_id, "region": region, "score": best["score"], "trial": best["trial"], "target_score": a.target_score, "target_reached": a.target_score is not None and best["score"] >= a.target_score}, indent=2) + "\n")
    print(f"Best score for {a.round_id}: {best['score']:.6f}")

if __name__ == "__main__": main()
