#!/usr/bin/env python3
"""Extract one round's characteristics, derive defaults, then optimize with real GATK scoring."""
import argparse, json, subprocess, sys, tempfile
from pathlib import Path
from parameter_policy import make_policy

def main():
    p = argparse.ArgumentParser(description="Characteristic-guided optimization for one historical round")
    p.add_argument("--round-id", required=True); p.add_argument("--samples", default="samples")
    p.add_argument("--trials", type=int, default=20); p.add_argument("--target-score", type=float)
    p.add_argument("--threads", type=int); p.add_argument("--config", default="configs/gatk.conf")
    p.add_argument("--output", default="bam_characteristics/results"); a = p.parse_args()
    if a.trials < 1: p.error("--trials must be positive")
    result = Path(a.output) / a.round_id; result.mkdir(parents=True, exist_ok=True)
    feature_file = result / "characteristics.json"
    if not feature_file.is_file():
        cmd = [sys.executable, str(Path(__file__).with_name("extract_characteristics.py")), "--round-id", a.round_id, "--samples", a.samples, "--output-dir", str(result)]
        if a.config: pass
        run = subprocess.run(cmd, text=True)
        generated = result / f"{a.round_id}.json"
        if run.returncode != 0 or not generated.is_file(): return run.returncode or 1
        generated.replace(feature_file)
    data = json.loads(feature_file.read_text()); policy = make_policy(data)
    (result / "search_policy.json").write_text(json.dumps({"round_id": a.round_id, "characteristics": data["characteristics"], "initial_defaults": policy, "objective": "original GATK COMBINED_FINAL"}, indent=2, ensure_ascii=False) + "\n")
    base = Path(a.config); temp = Path(tempfile.mkstemp(prefix="gatk-characteristic-", suffix=".conf")[1])
    try:
        lines = base.read_text().splitlines(); seen=set()
        for i,line in enumerate(lines):
            key=line.split("=",1)[0].strip() if "=" in line and not line.lstrip().startswith("#") else ""
            if key in policy: lines[i]=f"{key}={policy[key]}"; seen.add(key)
        for key,value in policy.items():
            if key not in seen: lines.append(f"{key}={value}")
        temp.write_text("\n".join(lines)+"\n")
        cmd=[sys.executable,"optimize_gatk_optuna.py","--round-id",a.round_id,"--samples",a.samples,"--config",str(temp),"--trials",str(a.trials),"--output",str(result.parent)]
        if a.target_score is not None: cmd += ["--target-score",str(a.target_score)]
        if a.threads is not None: cmd += ["--threads",str(a.threads)]
        return subprocess.call(cmd)
    finally: temp.unlink(missing_ok=True)
if __name__ == "__main__": raise SystemExit(main())
