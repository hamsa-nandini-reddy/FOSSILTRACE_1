"""Run the independent biological + synthetic benchmark (separate from the built-in investigation).

Usage:
    python scripts/run_benchmark.py
Writes results to experiments/benchmark/<experiment_id>/ and mirrors them to results/benchmark/.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from fossiltrace.benchmark import run_benchmark
from fossiltrace.config import Config


def main() -> int:
    last = [0.0]

    def progress(frac: float, msg: str) -> None:
        now = time.time()
        if now - last[0] > 5 or frac >= 0.999:
            last[0] = now
            print(f"[{frac * 100:5.1f}%] {msg}", flush=True)

    res = run_benchmark(Config(), mirror=True, progress=progress)
    s = res["summary"]
    print("Experiment:", res["experiment_id"])
    print("Counts:", s.get("counts"))
    for row in s.get("biological_metrics", []):
        if row.get("family") == "ALL_POOLED":
            print(f"{row['method']:14s} ROC-AUC={row['roc_auc']:.3f} PR-AUC={row['pr_auc']:.3f} sens={row['sensitivity']:.3f} spec={row['specificity']:.3f} F1={row['f1']:.3f}")
    print("Calibration:", s.get("calibration"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
