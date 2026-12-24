"""Run the built-in real biological investigation (Pathway A).

Usage:
    python scripts/run_builtin.py [--calibration-cap 200] [--nonfocal-cap 50]
Writes results to experiments/builtin/<experiment_id>/ and mirrors them to results/builtin/.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from fossiltrace.config import Config, get_logger
from fossiltrace.pipeline import run_builtin_investigation


def main() -> int:
    ap = argparse.ArgumentParser(description="Run the FOSSILTRACE built-in investigation")
    ap.add_argument("--calibration-cap", type=int, default=200)
    ap.add_argument("--nonfocal-cap", type=int, default=50)
    ap.add_argument("--calibration-replicates", type=int, default=None)
    ap.add_argument("--pairwise-replicates", type=int, default=None)
    args = ap.parse_args()
    log = get_logger()
    last = [0.0]

    def progress(frac: float, msg: str) -> None:
        now = time.time()
        if now - last[0] > 5 or frac >= 0.999:
            last[0] = now
            print(f"[{frac * 100:5.1f}%] {msg}", flush=True)

    cfg = Config()
    result = run_builtin_investigation(
        cfg,
        calibration_cap=args.calibration_cap,
        nonfocal_cap=args.nonfocal_cap,
        calibration_replicates=args.calibration_replicates,
        pairwise_replicates=args.pairwise_replicates,
        mirror_to_results=True,
        progress=progress,
    )
    print("experiment_id:", result["experiment_id"])
    print(json.dumps(result["summary"]["counts"], indent=2, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
