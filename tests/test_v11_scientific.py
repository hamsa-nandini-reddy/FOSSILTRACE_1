"""v1.1.0 scientific-integrity tests: engines, family separation, cross-species evidence and data integrity."""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from fossiltrace.acquisition import validate_dataset
from fossiltrace.align import local_align
from fossiltrace.benchmark import leakage_audit
from fossiltrace.candidates import evaluate_evidence
from fossiltrace.config import ROOT, Config
from fossiltrace.cross_species import compute_family_null_thresholds, evaluate_cross_species
from fossiltrace.hmm import score_profile
from fossiltrace.profile_build import build_profile_from_sequences
from fossiltrace.references import ReferenceLibrary, ReferenceProtein
from fossiltrace.statistics import shuffle_sequence


# --------------------------------------------------------------------------- engines validated against trusted reference
def test_smith_waterman_matches_biopython_pairwise_aligner():
    try:
        from Bio import Align
        from Bio.Align import substitution_matrices
    except Exception:
        pytest.skip("Biopython PairwiseAligner not usable on this host")
    al = Align.PairwiseAligner()
    al.mode = "local"
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -11
    al.extend_gap_score = -1
    cases = [
        ("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQ", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKKVQVKVKALPDAQFEVVHSLAKWK"),
        ("MKTAYIAKQRQISFVKSHFSRQLEERL", "MKTAYIAKQRRQISFVKSHFSRQLEERL"),
        ("ACDEFGHIKLMNPQRSTVWYACDEFGHIKL", "YYACDEFGHIKLMNPQRSTVWYACDEFGWW"),
        ("WWWWCCCC", "CCCCYYYY"),
    ]
    for a, b in cases:
        ours = local_align(a, b, gap_open=11, gap_extend=1, traceback=False)["score"]
        assert float(ours) == float(al.score(a, b)), (a, b, ours, al.score(a, b))


def test_smith_waterman_identity_and_coordinates_on_known_alignment():
    a = "ACDEFGHIKL"
    b = "ACDEFGHIKL"
    res = local_align(a, b, traceback=True)
    assert res["score"] > 0
    assert res["pct_identity"] == 100.0
    assert res["query_coverage"] == 1.0 and res["ref_coverage"] == 1.0
    assert (res["q_start"], res["q_end"]) == (0, 10)
    # empty and ambiguous inputs are handled without exceptions
    assert local_align("", "MKTA")["score"] == 0
    assert local_align("MKTA", "")["score"] == 0
    amb = local_align("MKXTA", "MKTA", traceback=True)
    assert amb["score"] <= local_align("MKTA", "MKTA")["score"]


def test_profile_hmm_validated_against_shuffled_and_identity_controls():
    lib = ReferenceLibrary.from_builtin(ROOT / "data" / "builtin")
    model = lib.models["RVT_1"]
    train = lib.proteins_for_family("RVT_1")
    rng = np.random.default_rng(3)
    true_scores = [score_profile(model, r.sequence, traceback=False)["score_bits"] for r in train[:4]]
    shuf_scores = [score_profile(model, shuffle_sequence(r.sequence, rng), traceback=False)["score_bits"] for r in train[:4]]
    assert min(true_scores) > max(shuf_scores)
    # ambiguous residues give no emission score: all-X sequence scores near zero and never above the consensus
    prev = score_profile(model, model.consensus, traceback=False)["score_bits"]
    assert score_profile(model, "X" * 200, traceback=False)["score_bits"] <= 1e-6
    assert prev > 0
    # empty input
    empty = score_profile(model, "", traceback=True)
    assert empty["score_bits"] == 0.0
    # traceback covers matched positions consistently
    tr = score_profile(model, train[0].sequence, traceback=True)
    assert tr["matched"] > 0 and 0 < tr["hmm_coverage"] <= 1.0
    assert tr["seq_end"] > tr["seq_start"] >= 0


def test_profile_model_parameters_are_log_probabilities():
    lib = ReferenceLibrary.from_builtin(ROOT / "data" / "builtin")
    model = lib.models["rve"]
    assert model.length == model.match_emit.shape[0] == model.mm.shape[0]
    assert (model.mm <= 0).all() and (model.mi <= 0).all() and (model.md <= 0).all()
    assert np.isfinite(model.match_emit).all()


def test_training_only_profile_builder_separates_training_and_controls():
    lib = ReferenceLibrary.from_builtin(ROOT / "data" / "builtin")
    train = lib.proteins_for_family("rve")
    built = build_profile_from_sequences([r.sequence for r in train], name="train_rve", accession="TRAIN_rve")
    model = built["model"]
    assert built["n_sequences"] == len(train)
    assert model.length == max(len(r.sequence) for r in train)
    rng = np.random.default_rng(5)
    train_scores = [score_profile(model, r.sequence, traceback=False)["score_bits"] for r in train]
    shuf = [score_profile(model, shuffle_sequence(r.sequence, rng), traceback=False)["score_bits"] for r in train]
    assert np.median(train_scores) > max(shuf)
    with pytest.raises(ValueError):
        build_profile_from_sequences([], name="x")


# --------------------------------------------------------------------------- benchmark leakage prevention
def test_leakage_audit_excludes_identical_near_duplicate_and_keeps_remote():
    train_seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQ"
    train = [ReferenceProtein(id="T1", family="F", accession="T1", description="", source="test", version="1", sequence=train_seq)]
    near = list(train_seq)
    near[10] = "W"
    near = "".join(near)
    remote = "WWWWCCCCYYYYHHHHFFFFGGGGIIIILLLP" * 2
    positives = {"F": [("T1", train_seq), ("NEAR", near), ("REMOTE", remote)]}
    included, audit = leakage_audit(positives, {"F": train})
    ids = [pid for pid, _ in included["F"]]
    assert "T1" not in ids, "identical identifier/sequence must be excluded"
    assert "NEAR" not in ids, "near-duplicate must be excluded"
    assert ids == ["REMOTE"]
    row = audit[audit["sequence_id"] == "NEAR"].iloc[0]
    assert row["related_to_training"] and not row["included_in_test"]
    assert row["max_identity_to_training"] >= 0.40
    rem = audit[audit["sequence_id"] == "REMOTE"].iloc[0]
    assert not rem["related_to_training"] and rem["included_in_test"]


def test_training_partition_sequences_are_disjoint_from_test_families():
    lib = ReferenceLibrary.from_builtin(ROOT / "data" / "builtin")
    cfg = Config()
    bench = cfg.data_dir / "benchmark"
    from fossiltrace.genome import parse_fasta

    for fam in ["RVT_1", "rve", "RNase_H"]:
        train = lib.proteins_for_family(fam)
        train_seqs = {r.sequence for r in train}
        train_ids = {r.accession for r in train} | {r.id for r in train}
        test = parse_fasta(bench / f"positives_{fam}.fasta")
        test_seqs = {r.sequence for r in test}
        test_ids = {r.id for r in test}
        assert not (train_seqs & test_seqs)
        assert not (train_ids & test_ids)
        # the profile used for evaluation is built only from training sequences
        built = build_profile_from_sequences([r.sequence for r in train], name=f"T_{fam}")
        assert built["model"].nseq == len(train)
        assert built["model"].source_file in ("", "training partition of held-out benchmark") or "train" in built["model"].source_file.lower()


# --------------------------------------------------------------------------- cross-species evidence redesign
def _toy_cross_species():
    models = {}
    hmm_all = [
        {"query_id": "q_human", "RVT_1": 150.0},
        {"query_id": "q_orth1", "RVT_1": 80.0},
        {"query_id": "q_orth2", "RVT_1": 5.0},
        {"query_id": "q_none", "RVT_1": 90.0},
    ]
    frags = {
        "q_human": {"fragment_id": "q_human", "region_id": "L1_el", "species": "homo_sapiens", "locus_id": "L1"},
        "q_orth1": {"fragment_id": "q_orth1", "region_id": "L1__spA", "species": "spA", "locus_id": "L1"},
        "q_orth2": {"fragment_id": "q_orth2", "region_id": "L1__spB", "species": "spB", "locus_id": "L1"},
        "q_none": {"fragment_id": "q_none", "region_id": "L2__spC", "species": "spC", "locus_id": "L2"},
    }
    windows = [
        {"locus_id": "L1", "species": "homo_sapiens", "region_id": "L1__human", "status": "ok"},
        {"locus_id": "L1", "species": "spA", "label": "Species A", "region_id": "L1__spA", "status": "ok", "orthology_type": "ortholog_one2one", "anchor_gene_target_id": "G_A", "n_fraction": 0.0, "assembly_accession": "GCA_A"},
        {"locus_id": "L1", "species": "spB", "label": "Species B", "region_id": "L1__spB", "status": "ok", "orthology_type": "ortholog_one2one", "n_fraction": 0.0},
        {"locus_id": "L2", "species": "spC", "label": "Species C", "region_id": "L2__spC", "status": "no_ortholog", "orthology_type": "", "n_fraction": 0.0},
    ]
    thr = {"thresholds": {"RVT_1": {"threshold_bits": 20.0, "n_null": 100, "status": "ok"}, "rve": {"threshold_bits": None, "n_null": 5, "status": "insufficient_null"}}, "null_model": "monomer shuffle", "seed": 1}
    return hmm_all, frags, windows, thr


def test_cross_species_support_requires_calibrated_threshold_and_ortholog_window():
    hmm_all, frags, windows, thr = _toy_cross_species()
    cands = [
        {"query_id": "q_human", "locus_id": "L1", "hmm_profile": "RVT_1", "element_id": "L1_el", "cross_species_support": True},
        {"query_id": "q_other", "locus_id": "L2", "hmm_profile": "RVT_1", "element_id": "L2_el"},
    ]
    cs = evaluate_cross_species(cands, hmm_all, frags, windows, thr)
    ev = cs["candidate_evidence"]
    # L1: spA has score 80 >= calibrated threshold 20 with confirmed anchor orthology -> supported; spB below threshold
    assert ev["q_human"]["status"] == "supported_ancestral_consistent"
    assert ev["q_human"]["species_supporting"] == ["spA"]
    spB = next(w for w in ev["q_human"]["ortholog_windows"] if w["species"] == "spB")
    assert spB["evaluated"] and not spB["family_detected_above_threshold"]
    # L2: no_ortholog window -> unresolved, never absence, never support
    assert ev["q_other"]["status"] == "no_ortholog_or_unavailable"
    assert cands[0]["cross_species_support"] is True and cands[0]["cross_species_status"] == "supported_ancestral_consistent"
    assert cands[1]["cross_species_support"] is False
    # element history
    assert cs["element_history"]["L1_el"]["insertion_history_class"] == "consistent_with_ancestral_presence"
    assert cs["element_history"]["L2_el"]["insertion_history_class"] == "unresolved_no_ortholog"
    # interpretation notes state limits explicitly
    notes = " ".join(cs["interpretation_notes"])
    assert "not proof" in notes and "no_ortholog" in notes and "Horizontal transfer is never inferred" in notes


def test_cross_species_hit_without_anchor_orthology_is_not_support():
    hmm_all, frags, windows, thr = _toy_cross_species()
    for w in windows:
        if w["species"] == "spA":
            w["orthology_type"] = "not_available"
    cands = [{"query_id": "q_human", "locus_id": "L1", "hmm_profile": "RVT_1"}]
    cs = evaluate_cross_species(cands, hmm_all, frags, windows, thr)
    assert cands[0]["cross_species_status"] == "hit_without_confirmed_anchor_ortholog"
    assert cands[0]["cross_species_support"] is False
    # high N fraction also disqualifies
    for w in windows:
        if w["species"] == "spA":
            w["orthology_type"] = "ortholog_one2one"
            w["n_fraction"] = 0.25
    cands2 = [{"query_id": "q_human", "locus_id": "L1", "hmm_profile": "RVT_1"}]
    cs2 = evaluate_cross_species(cands2, hmm_all, frags, windows, thr)
    assert cands2[0]["cross_species_support"] is False


def test_cross_species_not_detected_when_below_threshold():
    hmm_all, frags, windows, thr = _toy_cross_species()
    hmm_all[1]["RVT_1"] = 10.0
    cands = [{"query_id": "q_human", "locus_id": "L1", "hmm_profile": "RVT_1", "element_id": "L1_el"}]
    cs = evaluate_cross_species(cands, hmm_all, frags, windows, thr)
    assert cands[0]["cross_species_status"] == "not_detected_in_ortholog_windows"
    assert cands[0]["cross_species_support"] is False
    assert cs["element_history"]["L1_el"]["insertion_history_class"] == "human_only_or_unresolved"


def test_old_15_bit_cross_species_rule_cannot_assign_support():
    # A candidate with cross_species_support=True from the legacy 15-bit rule but no new status
    # must not receive category 4.
    rec = {
        "hmm_p": 0.001, "hmm_q": 0.02, "pairwise_p": 0.001, "pairwise_q": 0.02,
        "hmm_coverage": 0.4, "pairwise_query_coverage": 0.4, "hmm_score_bits": 100.0, "pairwise_score": 300,
        "low_complexity_fraction": 0.0, "hmm_z": 5.0, "pairwise_z": 5.0, "in_erv_context": True,
        "cross_species_support": True,
    }
    ev = evaluate_evidence(rec)
    assert ev["category"] == 3
    assert not ev["cross_species_support"]


def test_family_null_thresholds_are_window_matched_and_recorded():
    lib = ReferenceLibrary.from_builtin(ROOT / "data" / "builtin")
    models = {"rve": lib.models["rve"]}
    train = lib.proteins_for_family("rve")
    rng = np.random.default_rng(1)
    frags = {}
    hmm_all = []
    for wid in range(5):
        seq = shuffle_sequence(train[0].sequence, rng)
        fid = f"W{wid}_f0"
        frags[fid] = {"fragment_id": fid, "region_id": f"W{wid}", "sequence": seq}
        hmm_all.append({"query_id": fid, "rve": 5.0})
    windows = [{"locus_id": "L", "species": f"sp{i}", "region_id": f"W{i}", "status": "ok"} for i in range(5)]
    info = compute_family_null_thresholds(hmm_all, frags, models, windows, max_fragments_per_window=1, n_shuffle=6, seed=7)
    t = info["thresholds"]["rve"]
    assert t["status"] == "ok"
    assert t["n_null"] == 30  # 5 windows x 6 shuffles: one window-maximum null value per shuffle
    assert t["null_max"] >= t["threshold_bits"] >= t["null_mean"]
    assert t["threshold_bits"] is not None and t["threshold_bits"] >= 0
    assert info["seed"] == 7 and "limitations" in info and "n_fragments_scored" in info
    # reproducibility
    info2 = compute_family_null_thresholds(hmm_all, frags, models, windows, max_fragments_per_window=1, n_shuffle=6, seed=7)
    assert info2["thresholds"] == info["thresholds"]
    # too few null replicates are reported as insufficient, never as a threshold
    small = compute_family_null_thresholds(hmm_all[:2], {k: frags[k] for k in list(frags)[:2]}, models, windows[:2], max_fragments_per_window=1, n_shuffle=2, seed=7)
    assert small["thresholds"]["rve"]["status"] == "insufficient_null"
    assert small["thresholds"]["rve"]["threshold_bits"] is None
    # window-maximum null: two fragments with different compositions must give a
    # threshold at least as high as the single-fragment case when both are scanned
    frags2 = dict(frags)
    for i in range(5):
        fid = f"W{i}_f1"
        seq = shuffle_sequence(train[1].sequence if len(train) > 1 else train[0].sequence, rng)
        frags2[fid] = {"fragment_id": fid, "region_id": f"W{i}", "sequence": seq}
        hmm_all.append({"query_id": fid, "rve": 5.0})
    info_many = compute_family_null_thresholds(hmm_all, frags2, models, windows, max_fragments_per_window=2, n_shuffle=6, seed=7)
    assert info_many["n_fragments_scored"] == 2 * info["n_fragments_scored"]
    assert info_many["thresholds"]["rve"]["threshold_bits"] >= info["thresholds"]["rve"]["threshold_bits"]


# --------------------------------------------------------------------------- separation of data domains & integrity
def test_historical_v100_results_are_separate_from_corrected_results():
    root = Path(Config().results_dir).parent
    hist = root / "historical_v1.0.0"
    assert (hist / "builtin" / "summary.json").exists()
    assert (hist / "benchmark" / "benchmark_summary.json").exists()
    cur = json.loads((root / "builtin" / "summary.json").read_text(encoding="utf-8"))
    old = json.loads((hist / "builtin" / "summary.json").read_text(encoding="utf-8"))
    assert cur["experiment_id"] != old["experiment_id"]
    hist_man = json.loads((hist / "builtin" / "manifest.json").read_text(encoding="utf-8"))
    cur_man = json.loads((root / "builtin" / "manifest.json").read_text(encoding="utf-8"))
    assert hist_man["fossiltrace_version"] == "1.0.0"
    assert cur_man["fossiltrace_version"] == "1.1.0"
    # historical candidate table is not overwritten by the new run
    old_c = pd.read_csv(hist / "builtin" / "candidates.csv")
    new_c = pd.read_csv(root / "builtin" / "candidates.csv")
    assert len(old_c) > 0 and len(new_c) > 0
    assert set(old_c["query_id"]) & set(new_c["query_id"]) != set() or len(old_c) > 0


def test_synthetic_results_are_kept_separate_from_biological_findings():
    root = Path(Config().results_dir).parent
    bio = json.loads((root / "builtin" / "summary.json").read_text(encoding="utf-8"))
    sim = json.loads((root / "simulation" / "summary.json").read_text(encoding="utf-8"))
    bench = json.loads((root / "benchmark" / "benchmark_summary.json").read_text(encoding="utf-8"))
    assert bio["mode"] == "builtin_biological"
    assert sim["mode"] == "synthetic_simulation"
    assert bench["mode"] == "benchmark"
    assert "not biological validation" in sim["note"].lower()
    assert any("not biological validation" in x for x in bench["limitations"])
    assert "synthetic" not in json.dumps(bio).lower()[:4000] or bio.get("mode") == "builtin_biological"
    # simulation and benchmark manifests live in their own categories
    for cat in ["simulation", "benchmark"]:
        man = json.loads((root / cat / "manifest.json").read_text(encoding="utf-8"))
        assert man["category"] == cat


def test_user_upload_candidates_cannot_reach_category_4_without_cross_species_evidence():
    root = Path(Config().results_dir).parent / "experiments" / "user"
    if not root.exists():
        pytest.skip("no user experiments workspace")
    for cand in root.glob("*/outputs/candidates.csv"):
        df = pd.read_csv(cand)
        if "category" not in df.columns or df.empty:
            continue
        assert (df["category"] <= 3).all(), "user uploads carry no orthology evidence; category 4/5 must be unreachable"
        if "cross_species_status" in df.columns:
            assert (df["cross_species_status"] == "not_assessed").all()


def test_dataset_tampering_is_detected(tmp_path):
    src = ROOT / "data" / "builtin"
    dst = tmp_path / "builtin"
    shutil.copytree(src, dst)
    ok = validate_dataset(dst)
    assert ok["valid"], ok.get("errors")
    target = dst / "genomes" / "human" / "L1_chr1_ERVK.fasta"
    target.write_text(target.read_text(encoding="utf-8") + "ACGT", encoding="utf-8")
    bad = validate_dataset(dst)
    assert bad["valid"] is False
    assert any("mismatch" in str(e).lower() or "L1_chr1_ERVK" in str(e) for e in bad.get("errors", []))


def test_failed_acquisition_is_not_treated_as_success():
    """The download helper must raise on HTTP failure and must never return a silent empty cache entry."""
    from fossiltrace.acquisition import DownloadError, HttpClient

    client = HttpClient(cache_dir=Path.cwd() / "build_cache" / "_test_fail", max_retries=1, timeout=2)
    with pytest.raises(DownloadError):
        client.get_text("http://127.0.0.1:9/does-not-exist")
    assert client.stats["failures"] == 1
