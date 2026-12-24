"""Generate the scientific report (Markdown + PDF) from the bundled built-in results.

Usage:
    python scripts/generate_report.py
Outputs to reports/builtin/FOSSILTRACE_scientific_report.{md,pdf}.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from fossiltrace.config import Config
from fossiltrace.pipeline import load_results
from fossiltrace.reporting import generate_report, load_verified_references


def main() -> int:
    cfg = Config()
    results = load_results(cfg.results_dir)
    if not results.get("summary"):
        print("No built-in results found. Run scripts/run_builtin.py first.")
        return 1
    refs = load_verified_references(cfg)
    figs = sorted((cfg.results_dir / "figures").glob("*.png")) if (cfg.results_dir / "figures").exists() else []
    out = generate_report(results, cfg.reports_dir / "builtin", references=refs, title="FOSSILTRACE Scientific Report — Built-in Biological Investigation", figure_paths=figs)
    for k, v in out.items():
        p = Path(v) if v else None
        print(f"{k}: {v} ({p.stat().st_size if p and p.exists() else 0} bytes)")
    return 0 if out.get("pdf") else 2


if __name__ == "__main__":
    raise SystemExit(main())
