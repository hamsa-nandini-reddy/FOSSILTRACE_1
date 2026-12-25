"""Validate the optional Gumbel extreme-value diagnostic on simulated nulls.

Usage: python scripts/validate_tail_model.py
Writes reports/tail_model_validation.json. The diagnostic is never used for
candidate classification; this script only tests its calibration.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from fossiltrace.tail_model import calibration_check  # noqa: E402
from fossiltrace.utils import utc_now, write_json  # noqa: E402


def main() -> int:
    out = calibration_check(n_sim=120, n_null=1000, seed=20261225)
    out["created_utc"] = utc_now()
    out["note"] = "Diagnostic-only extreme-value model. It never replaces the empirical p-value and never affects candidate categories."
    path = ROOT / "reports" / "tail_model_validation.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    write_json(path, out)
    print("Tail model validation written to", path)
    print({k: out[k] for k in ["n_sim", "n_null", "n_accepted", "n_rejected", "rejection_rate", "exponential_null_rejection_rate"]})
    print("ratio fitted/true at null max + 0.5 beta:", out["ratio_fitted_to_true_at_max_plus_half_beta"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
