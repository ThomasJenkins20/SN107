#!/usr/bin/env python3
"""Optimize GATK parameters independently for one downloaded round."""
import argparse, csv, json, os, re, shutil, subprocess, sys, tempfile, threading, time
from pathlib import Path
try:
    import optuna
    import psutil
except ImportError:
    print("Optuna and psutil are required: python -m pip install optuna psutil", file=sys.stderr); raise SystemExit(2)

FILES = ("input.bam", "truth.vcf.gz", "mutations.vcf.gz")
SDF_FILES = ("done", "mainIndex", "nameIndex0", "namedata0", "namepointer0", "progress", "seqdata0", "seqpointer0", "sequenceIndex0", "summary.txt")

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
    csv_path = path.with_suffix(".csv")
    exists = csv_path.exists()
    with csv_path.open("a", newline="") as f:
        fields = ["trial", "status", "score", "best_score_after_trial", "improved", "elapsed_seconds", "parameters", "error"]
        writer = csv.DictWriter(f, fieldnames=fields)
        if not exists: writer.writeheader()
        writer.writerow({k: (json.dumps(v, ensure_ascii=False) if k == "parameters" else v) for k, v in row.items()})

def score_round(directory, region, config):
    with tempfile.TemporaryDirectory(prefix="minos-opt-") as temp:
        stage = Path(temp)
        for name in FILES:
            source = directory / name
            try: (stage / name).hardlink_to(source)
            except OSError: shutil.copy2(source, stage / name)
        cmd = [sys.executable, "neurons/miner.py", "--score", "--bam", str(stage / "input.bam"), "--truth", str(stage / "truth.vcf.gz"), "--mutations", str(stage / "mutations.vcf.gz"), "--region", region, "--config", str(config)]
        run_process = subprocess.Popen(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        peak_ram = 0
        stop_monitor = threading.Event()
        def monitor():
            nonlocal peak_ram
            while not stop_monitor.wait(2):
                try:
                    parent = psutil.Process(run_process.pid)
                    processes = [parent] + parent.children(recursive=True)
                    cpu = sum(proc.cpu_percent(None) for proc in processes if proc.is_running())
                    ram = sum(proc.memory_info().rss for proc in processes if proc.is_running())
                    peak_ram = max(peak_ram, ram)
                    print(f"\rRESOURCE CPU={cpu:.1f}% RAM={ram / 1024**3:.2f}GB RAM_PEAK={peak_ram / 1024**3:.2f}GB", end="", flush=True)
                except (psutil.NoSuchProcess, psutil.AccessDenied):
                    pass
        watcher = threading.Thread(target=monitor, daemon=True); watcher.start()
        started = time.monotonic()
        stdout, _ = run_process.communicate()
        stop_monitor.set(); watcher.join(timeout=3)
        print(f"\rRESOURCE DONE elapsed={time.monotonic()-started:.1f}s RAM_PEAK={peak_ram / 1024**3:.2f}GB", flush=True)
        run = subprocess.CompletedProcess(cmd, run_process.returncode, stdout, None)
        match = re.search(r"COMBINED_FINAL\s+([0-9.]+)", run.stdout)
        return float(match.group(1)) if match and run.returncode == 0 else None

def docker_cpu_count():
    result = subprocess.run(["docker", "info", "--format", "{{.NCPU}}"], text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=10)
    if result.returncode != 0:
        raise RuntimeError(result.stderr.strip() or "Docker daemon is unavailable")
    try:
        cpus = int(result.stdout.strip())
    except ValueError:
        raise RuntimeError(f"Docker returned an invalid CPU count: {result.stdout.strip()!r}")
    if cpus < 1: raise RuntimeError(f"Docker returned an unusable CPU count: {cpus}")
    return cpus

def ensure_sdf(region):
    chrom = region.split(":", 1)[0]
    sdf_dir = Path("datasets/reference") / chrom / f"{chrom}.sdf"
    sdf_dir.mkdir(parents=True, exist_ok=True)
    if all((sdf_dir / name).is_file() and (sdf_dir / name).stat().st_size for name in SDF_FILES):
        return
    print(f"SDF missing for {chrom}; downloading required files...", flush=True)
    for name in SDF_FILES:
        target = sdf_dir / name
        if target.is_file() and target.stat().st_size: continue
        temp = target.with_name(target.name + ".tmp")
        url = f"https://api.theminos.ai/reference/{chrom}/{chrom}.sdf/{name}"
        try:
            run = subprocess.run([
                "curl", "-fSL", "--show-error", "--proto", "=https",
                "--proto-redir", "=https", "--retry", "2", "--retry-delay", "2",
                "--max-time", "900", "-o", str(temp), url,
            ], check=False)
            if run.returncode != 0: raise RuntimeError(f"curl exit code {run.returncode}")
            if not temp.is_file() or not temp.stat().st_size: raise RuntimeError("empty response")
            temp.replace(target)
        except Exception as exc:
            temp.unlink(missing_ok=True)
            raise RuntimeError(f"failed to download {chrom}.sdf/{name}: {exc}")

def main():
    parser = argparse.ArgumentParser(description="Optimize GATK for one round only")
    parser.add_argument("--round-id", required=True, help="exact round ID")
    parser.add_argument("--samples", default="samples")
    parser.add_argument("--config", default="configs/gatk.conf")
    parser.add_argument("--trials", type=int, default=50)
    parser.add_argument("--threads", type=int, help="fixed CPU/native Pair-HMM thread count for every trial")
    parser.add_argument("--target-score", type=float, default=None, help="stop early when this score is reached")
    parser.add_argument("--output", default="optuna_results")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    if args.trials < 1: parser.error("--trials must be positive")
    if args.threads is not None and args.threads < 1: parser.error("--threads must be positive")
    if args.target_score is not None and not 0.0 <= args.target_score <= 1.0: parser.error("--target-score must be between 0 and 1")
    base = Path(args.config); direct = Path(args.samples) / args.round_id
    directory = direct if direct.is_dir() else None
    if directory is None:
        for meta in Path(args.samples).glob("*/metadata.json"):
            try: data = json.loads(meta.read_text())
            except (OSError, json.JSONDecodeError): continue
            if data.get("round_id") == args.round_id: directory = meta.parent; region = data.get("region"); break
    else:
        data = json.loads((directory / "metadata.json").read_text()); region = data.get("region")
    if directory is None: parser.error(f"round not found: {args.round_id}")
    if not base.is_file(): parser.error(f"config not found: {base}")
    if not region: parser.error("region missing from metadata.json")
    effective_threads = args.threads
    if args.threads is not None:
        try: docker_cpus = docker_cpu_count()
        except (OSError, subprocess.TimeoutExpired, RuntimeError) as exc: parser.error(f"could not query Docker CPU count: {exc}")
        host_cpus = os.cpu_count() or 1
        effective_threads = min(args.threads, docker_cpus, host_cpus)
        print(f"REQUESTED_THREADS: {args.threads}\nDOCKER_CPUS: {docker_cpus}\nHOST_CPUS: {host_cpus}\nEFFECTIVE_THREADS: {effective_threads}", flush=True)
    missing = [name for name in FILES if not (directory / name).is_file()]
    if missing: parser.error(f"missing round files: {', '.join(missing)}")
    try:
        ensure_sdf(region)
    except RuntimeError as exc:
        parser.error(str(exc))
    out = Path(args.output) / args.round_id; out.mkdir(parents=True, exist_ok=True)
    history = out / "trial_history.jsonl"
    storage = f"sqlite:///{(out / 'study.db').resolve()}"
    study_name = "gatk_" + re.sub(r"[^A-Za-z0-9_]+", "_", args.round_id)
    study = optuna.create_study(study_name=study_name, direction="maximize", sampler=optuna.samplers.TPESampler(seed=args.seed), storage=storage, load_if_exists=True)
    spaces = {"min_base_quality_score": (0, 30), "min_mapping_quality_score": (0, 50), "base_quality_score_threshold": (0, 30), "standard_min_confidence_threshold_for_calling": (10.0, 60.0), "min_pruning": (1, 6), "max_alternate_alleles": (1, 12), "min_dangling_branch_length": (1, 10), "max_num_haplotypes_in_population": (32, 256), "adaptive_pruning_initial_error_rate": (0.0001, 0.01), "pruning_lod_threshold": (0.5, 6.0)}
    def objective(trial):
        started = time.monotonic()
        params = {key: (trial.suggest_int(key, *bounds) if isinstance(bounds[0], int) else trial.suggest_float(key, *bounds, log=True)) for key, bounds in spaces.items()}
        if effective_threads is not None:
            params["threads"] = effective_threads
        config = out / f"trial_{trial.number}.conf"; write_config(base, params, config)
        score = score_round(directory, region, config)
        status = "complete" if score is not None else "failed"
        value = 0.0 if score is None else score
        completed = [t.value for t in study.trials if t.value is not None and t.state == optuna.trial.TrialState.COMPLETE]
        previous = max(completed) if completed else None
        improved = previous is None or value > previous
        record_trial(history, {"trial": trial.number, "status": status, "score": score, "best_score_after_trial": max(value, previous or value), "improved": improved, "elapsed_seconds": round(time.monotonic()-started, 2), "parameters": params, "error": None if score is not None else "score unavailable"})
        if score is None: return 0.0
        return score
    def stop_at_target(study, trial):
        if args.target_score is not None and study.best_value >= args.target_score:
            print(f"Target score reached: {study.best_value:.6f} >= {args.target_score:.6f}; stopping.", flush=True)
            study.stop()
    existing_trials = len(study.trials)
    completed = [t for t in study.trials if t.value is not None and t.state == optuna.trial.TrialState.COMPLETE]
    best_existing = max(completed, key=lambda t: t.value) if completed else None
    if best_existing is not None and args.target_score is not None and best_existing.value >= args.target_score:
        print(f"Target already reached: {best_existing.value:.6f} >= {args.target_score:.6f}; no new trial.", flush=True)
    else:
        remaining = max(0, args.trials - existing_trials)
        print(f"Existing trials: {existing_trials}; target trials: {args.trials}; new trials: {remaining}", flush=True)
        if remaining:
            study.optimize(objective, n_trials=remaining, callbacks=[stop_at_target])
    completed = [t for t in study.trials if t.value is not None and t.state == optuna.trial.TrialState.COMPLETE]
    if not completed:
        print("No completed trial with a valid score. Check trial_history.jsonl for failure details.", file=sys.stderr)
        return 1
    best = max(completed, key=lambda t: t.value)
    best_params = dict(best.params)
    if effective_threads is not None:
        best_params["threads"] = effective_threads
    write_config(base, best_params, out / "best_config.conf")
    (out / "best_params.json").write_text(json.dumps(best_params, indent=2) + "\n")
    state = {"round_id": args.round_id, "region": region, "study_name": study_name, "target_score": args.target_score, "requested_threads": args.threads, "effective_threads": effective_threads, "target_reached": args.target_score is not None and best.value >= args.target_score, "completed_trials": len(study.trials), "best_score": best.value, "best_trial": best.number}
    (out / "optimization_state.json").write_text(json.dumps(state, indent=2) + "\n")
    (out / "best_score.json").write_text(json.dumps({"round_id": args.round_id, "region": region, "score": best.value, "trial": best.number, "requested_threads": args.threads, "effective_threads": effective_threads}, indent=2) + "\n")
    print(f"Best score for {args.round_id}: {best.value:.6f}")
    print(f"Saved: {out / 'best_config.conf'}")

if __name__ == "__main__": main()
