"""Build the bundled real biological dataset for FOSSILTRACE.

Usage:
    python scripts/build_dataset.py [--refresh]
Warning: this requires network access to UCSC, Ensembl, InterPro/Pfam, UniProt and NCBI.
The built-in dataset is already bundled in data/builtin; this script documents and
reproduces its acquisition.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from fossiltrace.acquisition import build_builtin_dataset, validate_dataset
from fossiltrace.config import Config, get_logger


def main() -> int:
    ap = argparse.ArgumentParser(description="Build the FOSSILTRACE built-in biological dataset")
    ap.add_argument("--refresh", action="store_true", help="ignore the HTTP cache and refetch")
    args = ap.parse_args()
    log = get_logger()
    cfg = Config()
    dataset = build_builtin_dataset(cfg, refresh=args.refresh)
    print(json.dumps(dataset["counts"], indent=2))
    val = validate_dataset(cfg.data_dir)
    print("validation:", json.dumps({k: v for k, v in val.items() if k not in ("warnings",)}, indent=2))
    if val.get("warnings"):
        print("warnings:", val["warnings"][:10])
    return 0 if val["valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
