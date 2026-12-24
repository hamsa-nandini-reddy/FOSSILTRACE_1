"""Run the default synthetic degradation simulation (separate from biological results).

Usage:
    python scripts/run_simulation.py
Writes results to experiments/simulation/<experiment_id>/ and mirrors them to results/simulation/.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from fossiltrace.config import Config
from fossiltrace.simulation import default_simulation_options, run_simulation_experiment


def main() -> int:
    last = [0.0]

    def progress(frac: float, msg: str) -> None:
        now = time.time()
        if now - last[0] > 5 or frac >= 0.999:
            last[0] = now
            print(f"[{frac * 100:5.1f}%] {msg}", flush=True)

    opts = default_simulation_options()
    print("Options:", opts)
    res = run_simulation_experiment(Config(), options=opts, mirror=True, progress=progress)
    print("Experiment:", res["experiment_id"])
    print(res["summary_table"].to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
