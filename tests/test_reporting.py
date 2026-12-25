"""Tests for scientific report generation (v1.1.0, 25 sections + version comparison)."""
from __future__ import annotations

import pandas as pd

from fossiltrace.config import Config
from fossiltrace.pipeline import load_results
from fossiltrace.reporting import SECTION_ORDER, build_report_sections, generate_report, load_verified_references

REQUIRED_SECTIONS = [
    "abstract", "research_question", "background", "literature", "dataset", "provenance",
    "methods", "genome_processing", "six_frame", "profile_hmm", "pairwise_alignment",
    "null_models", "statistical_calibration", "multiple_testing", "cross_species",
    "candidate_classification", "benchmark_design", "benchmark_results", "evolutionary_analysis",
    "biological_findings", "limitations", "reproducibility", "conclusions", "future", "references",
]


def test_builtin_results_exist_and_are_corrected_v11():
    cfg = Config()
    res = load_results(cfg.results_dir)
    summary = res["summary"]
    assert summary["mode"] == "builtin_biological"
    counts = summary["counts"]
    assert counts["regions"] > 20
    assert counts["fragments"] > 1000
    assert counts["calibrated_candidates"] > 0
    cands: pd.DataFrame = res["candidates"]
    assert len(cands) == counts["calibrated_candidates"]
    for col in ["query_id", "category", "category_label", "hmm_profile", "hmm_score_bits", "hmm_p", "hmm_q", "hmm_resolution", "hmm_at_resolution_floor", "hmm_replicates", "hmm_tail_status", "pair_ref", "pairwise_score", "pairwise_p", "pairwise_q", "pairwise_resolution", "cross_species_status", "inconclusive_resolution", "category_reason", "alternative_explanations"]:
        assert col in cands.columns, f"missing column {col}"
    assert cands["category"].between(1, 5).all()
    assert set(cands["category_label"]) <= {"Uninformative similarity", "Exploratory candidate", "Statistically supported candidate", "Independently supported candidate", "Biologically validated candidate"}
    # empirical p-values: never zero, never below the reached resolution, and method is empirical only
    assert (cands["hmm_p"] > 0).all() and (cands["pairwise_p"] > 0).all()
    assert (cands["hmm_p_method"] == "empirical").all() and (cands["pairwise_p_method"] == "empirical").all()
    assert (cands["hmm_p"] >= 1.0 / (cands["hmm_replicates"] + 1) - 1e-12).all()
    assert (cands["pairwise_p"] >= 1.0 / (cands["pairwise_replicates"] + 1) - 1e-12).all()
    assert "gumbel_tail" not in set(cands["hmm_p_method"]) | set(cands["pairwise_p_method"])
    # no category 5 by similarity alone; category 4 requires the new cross-species status
    cat4 = cands[cands["category"] == 4]
    if len(cat4):
        assert (cat4["cross_species_status"] == "supported_ancestral_consistent").all()
        assert cat4["in_erv_context"].astype(bool).all()
    assert summary.get("testing_family", {}).get("global_fdr_claim") is False
    assert summary["engine"].startswith("ftpv")
    assert res["manifest"] and res["manifest"]["status"] == "completed"
    assert res["qc"] and res["evolution"] and res["phylogeny"]
    assert res["cross_species"] and res["statistics_metadata"]
    assert (cfg.results_dir / "figures").exists() and any((cfg.results_dir / "figures").glob("*.png"))


def test_report_sections_and_pdf(tmp_path):
    cfg = Config()
    res = load_results(cfg.results_dir)
    refs = load_verified_references(cfg)
    assert len(refs) >= 30
    sections = build_report_sections(res, refs)
    for key in REQUIRED_SECTIONS:
        assert key in sections, f"missing section {key}"
        assert len(sections[key]) > 100, f"section {key} too short"
    assert len(SECTION_ORDER) == 26 and "version_comparison" in SECTION_ORDER
    for key in ["version_comparison"]:
        assert len(sections[key]) > 200
    md_all = sections["biological_findings"] + sections["version_comparison"]
    counts = res["summary"]["counts"]
    assert str(counts["fragments"]) in md_all or str(counts["fragments"]) in sections["abstract"]
    assert "RQ1" in sections["research_question"] and "RQ7" in sections["research_question"]
    assert "v1.0.0" in sections["version_comparison"] and "v1.1.0" in sections["version_comparison"]
    assert "family-separated" in sections["benchmark_results"].lower() or "No benchmark results" in sections["benchmark_results"]
    for ref in refs[:5]:
        assert ref["title"][:12] in sections["references"] or ref.get("authors", "")[:6] in sections["references"]
    figs = sorted((cfg.results_dir / "figures").glob("*.png"))
    out = generate_report(res, tmp_path / "report", references=refs, title="FOSSILTRACE test report", figure_paths=figs)
    md = (tmp_path / "report" / "FOSSILTRACE_scientific_report.md").read_text(encoding="utf-8")
    assert len(md) > 15000
    assert "25. Conclusions" in md and "26. References" in md
    assert out["markdown"].endswith(".md")
    pdf_path = tmp_path / "report" / "FOSSILTRACE_scientific_report.pdf"
    assert out["pdf"] and pdf_path.exists()
    raw = pdf_path.read_bytes()
    assert raw[:5] == b"%PDF-"
    assert len(raw) > 20_000
    text = md.lower()
    assert "synthetic" in text and "not biological validation" in text.replace("\n", " ")


def test_report_generation_with_empty_results_is_still_valid(tmp_path):
    minimal = {
        "summary": {"experiment_id": "user_test", "mode": "user_upload", "counts": {"regions": 0, "fragments": 0, "calibrated_candidates": 0, "categories": {}}, "warnings": ["empty test"]},
        "manifest": {"experiment_id": "user_test", "status": "completed", "input_checksums": {}, "parameters": {}, "processing_steps": self_steps()},
        "candidates": pd.DataFrame(),
        "elements": pd.DataFrame(),
        "qc": {},
        "evolution": None,
        "phylogeny": None,
        "cross_species": None,
        "statistics_metadata": None,
    }
    out = generate_report(minimal, tmp_path / "min", references=load_verified_references(Config()), title="Minimal test")
    assert (tmp_path / "min" / "FOSSILTRACE_scientific_report.md").exists()
    assert out["pdf"] and (tmp_path / "min" / "FOSSILTRACE_scientific_report.pdf").exists()


def self_steps():
    return ["load", "translate", "scan", "calibrate", "save"]
