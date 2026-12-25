"""Build the versioned FOSSILTRACE release ZIP and SHA-256 checksums.

Usage: python scripts/package_release.py
Output:
  dist/FOSSILTRACE-v<version>.zip
  dist/FOSSILTRACE-v<version>.zip.sha256
  dist/SHA256SUMS.txt
The ZIP contains a CHECKSUMS.sha256 manifest of every packaged file.
Excluded: .venv, build_cache, caches, git metadata, logs, temporary files, dist,
user upload experiments (only the empty experiments/user/.gitkeep placeholder).
"""
from __future__ import annotations

import hashlib
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import fossiltrace

EXCLUDE_DIRS = {".venv", "venv", "env", "build_cache", "dist", ".git", ".freebuff", "__pycache__", ".pytest_cache", ".mypy_cache", ".ruff_cache", ".idea", ".vscode", "htmlcov", "coverage_html", "node_modules", "temporal"}
EXCLUDE_SUFFIXES = {".pyc", ".pyo", ".log", ".tmp", ".bak"}
EXCLUDE_NAMES = {".coverage", "coverage.xml", ".DS_Store", "Thumbs.db", "_run_builtin_v110.py"}


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _include(rel: Path) -> bool:
    parts = rel.parts
    if any(p in EXCLUDE_DIRS for p in parts[:-1]) or rel.name in EXCLUDE_NAMES:
        return False
    if rel.suffix.lower() in EXCLUDE_SUFFIXES:
        return False
    if parts and parts[0] == "experiments" and len(parts) >= 3 and parts[1] == "user":
        return parts[-1] == ".gitkeep"
    if parts and parts[0] in ("results", "experiments") and any(seg.startswith(".") and seg not in ("", ".", "..") for seg in parts):
        return False
    return True


def main() -> int:
    version = fossiltrace.__version__
    dist = ROOT / "dist"
    dist.mkdir(exist_ok=True)
    zip_path = dist / f"FOSSILTRACE-v{version}.zip"
    files: list[Path] = []
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT)
        if _include(rel):
            files.append(rel)
    if not any(str(f) == "app.py" for f in files):
        print("app.py missing; aborting packaging")
        return 1
    file_hashes = []
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as zf:
        for rel in files:
            data = (ROOT / rel).read_bytes()
            arc = Path(f"FOSSILTRACE-v{version}") / rel
            zf.writestr(str(arc).replace("\\", "/"), data)
            file_hashes.append(f"{_sha256_bytes(data)}  {rel.as_posix()}")
        manifest = "\n".join(file_hashes) + "\n"
        zf.writestr(str(Path(f"FOSSILTRACE-v{version}") / "CHECKSUMS.sha256").replace("\\", "/"), manifest)
    zip_sha = _sha256_bytes(zip_path.read_bytes())
    (dist / f"{zip_path.name}.sha256").write_text(f"{zip_sha}  {zip_path.name}\n", encoding="utf-8")
    sums = []
    for p in sorted(dist.iterdir()):
        if p.is_file() and p.name != "SHA256SUMS.txt":
            sums.append(f"{_sha256_bytes(p.read_bytes())}  {p.name}")
    (dist / "SHA256SUMS.txt").write_text("\n".join(sums) + "\n", encoding="utf-8")
    # integrity test
    with zipfile.ZipFile(zip_path) as zf:
        bad = zf.testzip()
        n = len(zf.namelist())
    print(f"Files packaged: {len(files)} (+ CHECKSUMS.sha256)")
    print(f"ZIP entries: {n}; bad entry: {bad}")
    print(f"ZIP size: {zip_path.stat().st_size / (1024 * 1024):.2f} MB")
    print(f"ZIP SHA-256: {zip_sha}")
    print(f"ZIP path: {zip_path}")
    return 0 if bad is None else 2


if __name__ == "__main__":
    raise SystemExit(main())
