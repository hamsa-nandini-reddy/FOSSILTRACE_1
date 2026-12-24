"""Experiment storage, manifests and reproducibility records.

Each experiment lives in its own directory: experiments/<category>/<experiment_id>/
with manifest.json, inputs/, outputs/ and logs. Categories are kept separate:
builtin, user, benchmark, simulation.
"""
from __future__ import annotations

import platform
import secrets
import shutil
import sys
from pathlib import Path
from typing import Any

from . import __version__
from .config import Config, get_logger
from .utils import read_json, sha256_file, utc_now, write_json

LOG = get_logger("fossiltrace.experiments")

VALID_CATEGORIES = {"builtin", "user", "benchmark", "simulation"}


def new_experiment_id(prefix: str) -> str:
    stamp = utc_now().replace("-", "").replace(":", "").replace("T", "-").replace("Z", "")
    token = secrets.token_hex(2)
    return f"FT-{prefix.upper()}-{stamp}-{token}"


def software_versions() -> dict[str, str]:
    versions: dict[str, str] = {"fossiltrace": __version__, "python": sys.version.split()[0], "platform": platform.platform()}
    for mod, key in [("numpy", "numpy"), ("pandas", "pandas"), ("scipy", "scipy"), ("matplotlib", "matplotlib"), ("reportlab", "reportlab")]:
        try:
            m = __import__(mod)
            versions[key] = getattr(m, "__version__", "unknown")
        except Exception:
            versions[key] = "not available"
    try:
        import Bio

        versions["biopython"] = getattr(Bio, "__version__", "unknown")
    except Exception:
        versions["biopython"] = "not available"
    try:
        import pyhmmer

        versions["pyhmmer"] = getattr(pyhmmer, "__version__", "unknown")
    except Exception:
        versions["pyhmmer"] = "not usable on this host"
    try:
        import streamlit

        versions["streamlit"] = streamlit.__version__
    except Exception:
        versions["streamlit"] = "not available"
    return versions


def database_versions(cfg: Config, library_meta: dict[str, Any] | None = None) -> dict[str, Any]:
    ds = read_json(cfg.data_dir / "dataset.json", {}) or {}
    out = {
        "builtin_dataset_id": ds.get("dataset_id", "not available"),
        "ensembl_release": ds.get("ensembl_release", "unknown"),
        "ucsc_genome": ds.get("ucsc_genome", "unknown"),
        "reference_library_version": (library_meta or {}).get("library_version", "unknown"),
        "pfam_profiles": [p.get("accession") for p in (library_meta or {}).get("profiles", [])],
    }
    return out


def create_manifest(
    experiment_id: str,
    category: str,
    description: str,
    inputs: list[dict[str, Any]],
    parameters: dict[str, Any],
    data_sources: list[str],
    database_versions_: dict[str, Any],
    statistical_assumptions: dict[str, Any],
    steps: list[str],
    status: str = "running",
    warnings: list[str] | None = None,
    errors: list[str] | None = None,
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    manifest = {
        "experiment_id": experiment_id,
        "category": category,
        "description": description,
        "created_utc": utc_now(),
        "fossiltrace_version": __version__,
        "status": status,
        "inputs": inputs,
        "input_checksums": {i.get("name", f"input_{n}"): i.get("sha256", "") for n, i in enumerate(inputs)},
        "parameters": parameters,
        "random_seeds": {"master_seed": parameters.get("random_seed"), "per_candidate": "master_seed + stable hash of fragment id (modulo 1e6)"},
        "software_versions": software_versions(),
        "database_versions": database_versions_,
        "data_sources": data_sources,
        "processing_steps": steps,
        "statistical_assumptions": statistical_assumptions,
        "warnings": warnings or [],
        "errors": errors or [],
        "outputs": [],
        "output_checksums": {},
    }
    if extra:
        manifest["extra"] = extra
    return manifest


def finalize_manifest(manifest: dict[str, Any], output_dir: Path, status: str = "completed", warnings: list[str] | None = None, errors: list[str] | None = None) -> dict[str, Any]:
    manifest.setdefault("extra", {})
    outputs = []
    checks = {}
    if output_dir.exists():
        for p in sorted(output_dir.rglob("*")):
            if p.is_file() and p.name != "manifest.json":
                rel = str(p.relative_to(output_dir)).replace("\\", "/")
                outputs.append({"path": rel, "bytes": p.stat().st_size, "sha256": sha256_file(p)})
                checks[rel] = sha256_file(p)
    manifest["outputs"] = outputs
    manifest["output_checksums"] = checks
    manifest["completed_utc"] = utc_now()
    manifest["status"] = status
    if warnings:
        manifest.setdefault("warnings", []).extend(warnings)
    if errors:
        manifest.setdefault("errors", []).extend(errors)
    return manifest


class ExperimentStore:
    def __init__(self, cfg: Config) -> None:
        self.cfg = cfg
        cfg.ensure_dirs()

    def category_dir(self, category: str) -> Path:
        if category not in VALID_CATEGORIES:
            raise ValueError(f"Invalid experiment category: {category}")
        return self.cfg.experiments_dir / category

    def experiment_dir(self, category: str, experiment_id: str) -> Path:
        base = self.category_dir(category).resolve()
        target = (base / experiment_id).resolve()
        if base not in target.parents and target != base:
            raise ValueError("Invalid experiment id")
        return target

    def create(self, category: str, prefix: str | None = None, experiment_id: str | None = None) -> tuple[str, Path]:
        eid = experiment_id or new_experiment_id(prefix or category[:4])
        d = self.experiment_dir(category, eid)
        if d.exists():
            raise FileExistsError(f"Experiment {eid} already exists; results are never overwritten")
        (d / "outputs").mkdir(parents=True, exist_ok=True)
        (d / "inputs").mkdir(parents=True, exist_ok=True)
        return eid, d

    def save_manifest(self, category: str, experiment_id: str, manifest: dict[str, Any]) -> Path:
        d = self.experiment_dir(category, experiment_id)
        return write_json(d / "manifest.json", manifest)

    def load_manifest(self, category: str, experiment_id: str) -> dict[str, Any] | None:
        return read_json(self.experiment_dir(category, experiment_id) / "manifest.json", None)

    def list_experiments(self, category: str | None = None) -> list[dict[str, Any]]:
        out: list[dict[str, Any]] = []
        cats = [category] if category else sorted(VALID_CATEGORIES)
        for cat in cats:
            cdir = self.category_dir(cat)
            if not cdir.exists():
                continue
            for sub in sorted(cdir.iterdir(), reverse=True):
                if not sub.is_dir():
                    continue
                m = read_json(sub / "manifest.json", None)
                if not m:
                    continue
                out.append(
                    {
                        "experiment_id": m.get("experiment_id", sub.name),
                        "category": m.get("category", cat),
                        "description": m.get("description", ""),
                        "created_utc": m.get("created_utc", ""),
                        "completed_utc": m.get("completed_utc", ""),
                        "status": m.get("status", ""),
                        "n_warnings": len(m.get("warnings", [])),
                        "n_errors": len(m.get("errors", [])),
                        "summary": m.get("extra", {}).get("summary", {}),
                        "path": str(sub),
                        "manifest": m,
                    }
                )
        out.sort(key=lambda x: x.get("created_utc", ""), reverse=True)
        return out

    def delete(self, category: str, experiment_id: str) -> bool:
        d = self.experiment_dir(category, experiment_id)
        if not d.exists():
            return False
        shutil.rmtree(d)
        return True


def verify_manifest_outputs(category_dir: Path, manifest: dict[str, Any]) -> dict[str, Any]:
    """Verify recorded output checksums against files on disk."""
    outputs_dir = category_dir / "outputs"
    missing, mismatch, checked = [], [], 0
    for rel, sha in (manifest.get("output_checksums") or {}).items():
        p = outputs_dir / rel
        if not p.exists():
            missing.append(rel)
            continue
        checked += 1
        if sha256_file(p) != sha:
            mismatch.append(rel)
    return {"valid": not missing and not mismatch, "checked": checked, "missing": missing, "mismatch": mismatch}
