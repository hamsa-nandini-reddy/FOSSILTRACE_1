"""Configuration management for FOSSILTRACE.

All paths are relative to the project root so the application is environment independent.
Environment variables can override the writable locations.
"""
from __future__ import annotations

import logging
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]


def _env_path(name: str, default: Path) -> Path:
    raw = os.environ.get(name)
    return Path(raw).expanduser().resolve() if raw else default


@dataclass
class Config:
    """Runtime configuration. Created per process; values can be overridden."""

    root: Path = field(default_factory=lambda: ROOT)
    data_dir: Path = field(default_factory=lambda: _env_path("FOSSILTRACE_DATA_DIR", ROOT / "data" / "builtin"))
    results_dir: Path = field(default_factory=lambda: _env_path("FOSSILTRACE_RESULTS_DIR", ROOT / "results" / "builtin"))
    experiments_dir: Path = field(default_factory=lambda: _env_path("FOSSILTRACE_EXPERIMENTS_DIR", ROOT / "experiments"))
    reports_dir: Path = field(default_factory=lambda: _env_path("FOSSILTRACE_REPORTS_DIR", ROOT / "reports"))
    docs_dir: Path = field(default_factory=lambda: ROOT / "docs")

    # Analysis defaults (documented in the manifest of every run)
    min_fragment_aa: int = 50
    min_orf_aa: int = 50
    shuffle_replicates: int = 49  # stage-1 pairwise null replicates
    calibration_replicates: int = 99  # stage-1 profile-HMM null replicates
    adaptive_calibration: bool = True
    adaptive_hmm_replicates: int = 499  # maximum HMM null replicates after adaptive extension (resolution 0.002)
    adaptive_pairwise_replicates: int = 99  # maximum pairwise null replicates after adaptive extension (resolution 0.01)
    tail_model_enabled: bool = False  # optional diagnostic only; never used for classification
    random_seed: int = 20261224
    pairwise_min_score: float = 25.0
    hmm_prescreen_bits: float = 5.0
    fdr_threshold: float = 0.05
    min_coverage: float = 0.20
    max_upload_mb: int = 60
    max_sequence_length: int = 50_000_000

    @property
    def pfam_dir(self) -> Path:
        return self.data_dir / "references" / "pfam"

    @property
    def genomes_dir(self) -> Path:
        return self.data_dir / "genomes"

    @property
    def annotations_dir(self) -> Path:
        return self.data_dir / "annotations"

    @property
    def user_experiments_dir(self) -> Path:
        return self.experiments_dir / "user"

    @property
    def builtin_experiments_dir(self) -> Path:
        return self.experiments_dir / "builtin"

    @property
    def benchmark_experiments_dir(self) -> Path:
        return self.experiments_dir / "benchmark"

    @property
    def simulation_experiments_dir(self) -> Path:
        return self.experiments_dir / "simulation"

    def ensure_dirs(self) -> None:
        for p in (
            self.data_dir,
            self.results_dir,
            self.experiments_dir,
            self.reports_dir,
            self.user_experiments_dir,
            self.builtin_experiments_dir,
            self.benchmark_experiments_dir,
            self.simulation_experiments_dir,
        ):
            p.mkdir(parents=True, exist_ok=True)

    def as_dict(self) -> dict[str, Any]:
        return {
            "root": str(self.root),
            "data_dir": str(self.data_dir),
            "results_dir": str(self.results_dir),
            "experiments_dir": str(self.experiments_dir),
            "reports_dir": str(self.reports_dir),
            "min_fragment_aa": self.min_fragment_aa,
            "min_orf_aa": self.min_orf_aa,
            "shuffle_replicates": self.shuffle_replicates,
            "calibration_replicates": self.calibration_replicates,
            "adaptive_calibration": self.adaptive_calibration,
            "adaptive_hmm_replicates": self.adaptive_hmm_replicates,
            "adaptive_pairwise_replicates": self.adaptive_pairwise_replicates,
            "random_seed": self.random_seed,
            "pairwise_min_score": self.pairwise_min_score,
            "hmm_prescreen_bits": self.hmm_prescreen_bits,
            "fdr_threshold": self.fdr_threshold,
            "min_coverage": self.min_coverage,
        }


def get_config(**overrides: Any) -> Config:
    cfg = Config()
    for key, value in overrides.items():
        if hasattr(cfg, key) and value is not None:
            setattr(cfg, key, value)
    return cfg


_LOGGING_CONFIGURED = False


def get_logger(name: str = "fossiltrace") -> logging.Logger:
    global _LOGGING_CONFIGURED
    if not _LOGGING_CONFIGURED:
        logging.basicConfig(
            level=os.environ.get("FOSSILTRACE_LOG_LEVEL", "INFO"),
            format="%(asctime)s | %(levelname)s | %(name)s | %(message)s",
        )
        _LOGGING_CONFIGURED = True
    return logging.getLogger(name)


# Domain panel used by the built-in investigation and the default reference library.
PFAM_PANEL = [
    {"accession": "PF00078", "family": "RVT_1", "label": "Reverse transcriptase (RVT_1)"},
    {"accession": "PF07727", "family": "RVT_2", "label": "Reverse transcriptase (RVT_2)"},
    {"accession": "PF00075", "family": "RNase_H", "label": "Ribonuclease H"},
    {"accession": "PF00665", "family": "rve", "label": "Integrase core domain"},
    {"accession": "PF02022", "family": "zf-Integrase", "label": "Integrase zinc-binding domain"},
    {"accession": "PF00077", "family": "RVP", "label": "Retroviral aspartyl protease"},
    {"accession": "PF00607", "family": "Gag_p24", "label": "Gag capsid p24 N-terminal domain"},
]

# Unrelated family used only for negative controls in benchmarks.
PFAM_NEGATIVE = {"accession": "PF00042", "family": "Globin", "label": "Globin"}

# Reference species panel for the built-in investigation.
SPECIES_PANEL = [
    {"species": "homo_sapiens", "label": "Human", "clade": "Primates"},
    {"species": "pan_troglodytes", "label": "Chimpanzee", "clade": "Primates"},
    {"species": "gorilla_gorilla", "label": "Gorilla", "clade": "Primates"},
    {"species": "pongo_abelii", "label": "Orangutan", "clade": "Primates"},
    {"species": "macaca_mulatta", "label": "Rhesus macaque", "clade": "Primates"},
    {"species": "mus_musculus", "label": "House mouse", "clade": "Rodentia"},
    {"species": "bos_taurus", "label": "Cattle", "clade": "Artiodactyla"},
    {"species": "canis_lupus_familiaris", "label": "Dog", "clade": "Carnivora"},
    {"species": "gallus_gallus", "label": "Chicken", "clade": "Aves"},
    {"species": "danio_rerio", "label": "Zebrafish", "clade": "Actinopterygii"},
    {"species": "latimeria_chalumnae", "label": "Coelacanth", "clade": "Sarcopterygii"},
]

# Human ERV-containing loci (GRCh38 / hg38, 1-based inclusive windows).
BUILTIN_LOCI = [
    {
        "locus_id": "L1_chr1_ERVK",
        "label": "chr1q22 HERVK-int locus",
        "chrom": "chr1",
        "start": 155_600_000,
        "end": 155_680_000,
        "anchor_gene": "ENSG00000125459",  # MSTO1
        "anchor_symbol": "MSTO1",
        "rationale": "Conserved vertebrate gene flanking a long HERVK-int internal region; broad ortholog coverage.",
    },
    {
        "locus_id": "L2_chr19_ERV1_ERVK",
        "label": "chr19p12 HERV-H / HERV-K locus",
        "chrom": "chr19",
        "start": 21_840_000,
        "end": 21_900_000,
        "anchor_gene": "ENSG00000198521",  # ZNF43
        "anchor_symbol": "ZNF43",
        "rationale": "Primate-specific KRAB zinc-finger region with dense ERV1 and ERVK internal regions.",
    },
    {
        "locus_id": "L3_chr4_ERV1",
        "label": "chr4q13 HERV3 / Harlequin locus",
        "chrom": "chr4",
        "start": 69_035_000,
        "end": 69_095_000,
        "anchor_gene": "ENSG00000171234",  # UGT2B7
        "anchor_symbol": "UGT2B7",
        "rationale": "HERV3-int and Harlequin-int internal regions next to UGT2B7; orthologs span primates to coelacanth.",
    },
    {
        "locus_id": "L4_chrX_ERV1",
        "label": "chrXq13 HERVI / HERVK locus",
        "chrom": "chrX",
        "start": 73_200_000,
        "end": 73_280_000,
        "anchor_gene": "ENSG00000186462",  # NAP1L2
        "anchor_symbol": "NAP1L2",
        "rationale": "HERVI-int and HERVK9-int near NAP1L2; orthologs in primates, mouse and zebrafish.",
    },
]

# Optional external tools: reported accurately, never required by the core pipeline.
OPTIONAL_TOOLS = ["blastp", "blastx", "tblastn", "hmmsearch", "mafft"]


def detect_optional_tools() -> dict[str, bool]:
    import shutil

    found: dict[str, bool] = {t: bool(shutil.which(t)) for t in OPTIONAL_TOOLS}
    try:
        import pyhmmer  # noqa: F401

        found["pyhmmer"] = True
    except Exception:
        found["pyhmmer"] = False
    return found
