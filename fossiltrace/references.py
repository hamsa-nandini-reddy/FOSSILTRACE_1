"""Versioned curated protein reference library.

The library combines:
  * Pfam profile HMMs (curated domain models, downloaded from InterPro/Pfam);
  * representative seed proteins from each Pfam seed alignment;
  * curated NCBI Protein records for mobile-element proteins.

Every entry carries accession, family, description, source, version, sequence or
profile checksum and licence information. Validation checks checksums and duplicates.
"""
from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from .hmm import ProfileModel, load_hmm
from .utils import read_json, sha256_file, sha256_text, write_json


def parse_stockholm(text: str) -> list[dict[str, Any]]:
    """Minimal Stockholm parser returning unaligned sequences and annotation coordinates."""
    records: list[dict[str, Any]] = []
    seqs: dict[str, list[str]] = {}
    order: list[str] = []
    for raw in text.splitlines():
        line = raw.rstrip("\n")
        if not line or line.startswith("#"):
            continue
        if line.startswith("//"):
            break
        parts = line.split()
        if len(parts) < 2:
            continue
        name, chunk = parts[0], parts[1]
        if name not in seqs:
            seqs[name] = []
            order.append(name)
        seqs[name].append(chunk)
    for name in order:
        aligned = "".join(seqs[name]).upper()
        ungapped = re.sub(r"[.\-]", "", aligned)
        m = re.search(r"/(\d+)-(\d+)$", name)
        start = int(m.group(1)) if m else 1
        end = int(m.group(2)) if m else start + len(ungapped) - 1
        records.append(
            {
                "id": name,
                "accession": name.split("/")[0],
                "aligned": aligned,
                "sequence": ungapped.replace("*", ""),
                "domain_start": start,
                "domain_end": end,
                "length": len(ungapped),
                "gaps": aligned.count("-") + aligned.count("."),
            }
        )
    return records


@dataclass
class ReferenceProtein:
    id: str
    family: str
    accession: str
    description: str
    source: str
    version: str
    sequence: str
    domain_start: int = 1
    domain_end: int = 0
    organism: str = ""
    license: str = ""
    provenance: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["length"] = len(self.sequence)
        d["sequence_sha256"] = sha256_text(self.sequence)
        return d


@dataclass
class ProfileEntry:
    key: str
    family: str
    accession: str
    label: str
    hmm_file: str
    hmm_sha256: str
    name: str
    description: str
    length: int
    nseq: int | None = None
    ga: float | None = None
    license: str = "Pfam data are freely available (CC0 1.0 per InterPro/Pfam release notes)"
    provenance: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


class ReferenceLibrary:
    def __init__(self, data_dir: str | Path | None = None) -> None:
        self.data_dir = Path(data_dir) if data_dir else None
        self.profiles: dict[str, ProfileEntry] = {}
        self.models: dict[str, ProfileModel] = {}
        self.proteins: list[ReferenceProtein] = []
        self.meta: dict[str, Any] = {}
        self.validation: dict[str, Any] = {}

    # ------------------------------------------------------------------ loading
    @classmethod
    def from_builtin(cls, data_dir: str | Path) -> "ReferenceLibrary":
        lib = cls(data_dir)
        lib.load(Path(data_dir))
        return lib

    def load(self, data_dir: str | Path) -> None:
        data_dir = Path(data_dir)
        # Accept either the dataset root (containing references/) or the references/ dir itself.
        if not (data_dir / "reference_library.json").exists() and (data_dir / "references" / "reference_library.json").exists():
            self.meta_dir = data_dir / "references"
            self.dataset_root = data_dir
        else:
            self.meta_dir = data_dir
            self.dataset_root = data_dir
        self.data_dir = self.meta_dir
        manifest = read_json(self.meta_dir / "reference_library.json", None)
        if not manifest:
            raise FileNotFoundError(f"No reference library manifest at {data_dir / 'reference_library.json'}")
        self.meta = manifest
        for p in manifest.get("profiles", []):
            entry = ProfileEntry(**{k: p[k] for k in ProfileEntry.__dataclass_fields__ if k in p})
            self.profiles[entry.key] = entry
            hmm_path = self.dataset_root / entry.hmm_file
            if not hmm_path.exists():
                hmm_path = self.meta_dir / entry.hmm_file
            if hmm_path.exists():
                self.models[entry.key] = load_hmm(hmm_path)
        self.proteins = []
        for r in manifest.get("proteins", []):
            fields = {k: r[k] for k in ReferenceProtein.__dataclass_fields__ if k in r}
            self.proteins.append(ReferenceProtein(**fields))

    def save(self, data_dir: str | Path) -> Path:
        data_dir = Path(data_dir)
        manifest = {
            "library_name": "FOSSILTRACE curated mobile-element domain reference library",
            "library_version": self.meta.get("library_version", "1.0.0"),
            "created_utc": self.meta.get("created_utc", ""),
            "profiles": [p.to_dict() for p in self.profiles.values()],
            "proteins": [r.to_dict() for r in self.proteins],
            "provenance": self.meta.get("provenance", {}),
        }
        return write_json(data_dir / "reference_library.json", manifest)

    # --------------------------------------------------------------- validation
    def validate(self, data_dir: str | Path | None = None) -> dict[str, Any]:
        data_dir = Path(data_dir) if data_dir else self.data_dir
        errors: list[str] = []
        warnings: list[str] = []
        checked = 0
        if data_dir is None:
            return {"valid": False, "errors": ["no data directory"], "warnings": [], "checked": 0}
        root = getattr(self, "dataset_root", None) or Path(data_dir)
        for key, entry in self.profiles.items():
            path = root / entry.hmm_file
            if not path.exists():
                path = Path(data_dir) / entry.hmm_file
            if not path.exists():
                errors.append(f"missing HMM file for {key}: {entry.hmm_file}")
                continue
            checked += 1
            if sha256_file(path) != entry.hmm_sha256:
                errors.append(f"checksum mismatch for HMM {key}")
        seen_ids: set[str] = set()
        seen_seq: set[str] = set()
        for r in self.proteins:
            checked += 1
            if not r.sequence:
                errors.append(f"empty sequence for reference {r.id}")
            if r.id in seen_ids:
                errors.append(f"duplicate reference id {r.id}")
            seen_ids.add(r.id)
            h = sha256_text(r.sequence)
            if h in seen_seq:
                warnings.append(f"duplicate sequence content for {r.id}")
            seen_seq.add(h)
            if r.sequence and any(c not in "ACDEFGHIKLMNPQRSTVWYXBZ" for c in r.sequence):
                errors.append(f"invalid characters in reference {r.id}")
        self.validation = {
            "valid": not errors,
            "errors": errors,
            "warnings": warnings,
            "checked": checked,
            "n_profiles": len(self.profiles),
            "n_proteins": len(self.proteins),
        }
        return self.validation

    # ------------------------------------------------------------------ queries
    def family_of(self, key: str) -> str:
        if key in self.profiles:
            return self.profiles[key].family
        return "unknown"

    def proteins_for_family(self, family: str) -> list[ReferenceProtein]:
        return [p for p in self.proteins if p.family == family]

    def summary(self) -> dict[str, Any]:
        fam_counts: dict[str, int] = {}
        for p in self.proteins:
            fam_counts[p.family] = fam_counts.get(p.family, 0) + 1
        return {
            "n_profiles": len(self.profiles),
            "n_proteins": len(self.proteins),
            "families": fam_counts,
            "profiles": [
                {
                    "key": k,
                    "accession": e.accession,
                    "family": e.family,
                    "label": e.label,
                    "length": e.length,
                    "nseq": e.nseq,
                    "ga": e.ga,
                }
                for k, e in self.profiles.items()
            ],
        }


def build_library_from_dir(data_dir: str | Path, library_version: str = "1.0.0", created_utc: str = "") -> ReferenceLibrary:
    """Assemble a ReferenceLibrary from downloaded Pfam/NCBI files in data_dir."""
    data_dir = Path(data_dir)
    meta = read_json(data_dir / "library_sources.json", {})
    lib = ReferenceLibrary(data_dir)
    lib.dataset_root = data_dir.parent
    lib.meta_dir = data_dir
    lib.meta = {"library_version": library_version, "created_utc": created_utc, "provenance": meta}
    for entry in meta.get("profiles", []):
        hmm_rel = entry["hmm_file"]
        # hmm_file is relative to the dataset root (data_dir.parent = references/)
        hmm_path = data_dir.parent / hmm_rel
        if not hmm_path.exists():
            hmm_path = data_dir / hmm_rel
        model = load_hmm(hmm_path)
        pe = ProfileEntry(
            key=entry["key"],
            family=entry["family"],
            accession=entry.get("accession", model.accession),
            label=entry.get("label", model.description),
            hmm_file=hmm_rel,
            hmm_sha256=sha256_file(hmm_path),
            name=model.name,
            description=model.description,
            length=model.length,
            nseq=model.nseq,
            ga=model.ga,
            provenance=entry.get("provenance", {}),
        )
        lib.profiles[pe.key] = pe
        lib.models[pe.key] = model
    for p in meta.get("proteins", []):
        fields = {k: p[k] for k in ReferenceProtein.__dataclass_fields__ if k in p}
        lib.proteins.append(ReferenceProtein(**fields))
    return lib
