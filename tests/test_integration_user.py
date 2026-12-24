"""Integration tests: real analysis engine on uploaded data, experiment isolation, manifests and reruns."""
from __future__ import annotations

import json
import shutil

import numpy as np
from pathlib import Path

import pandas as pd
import pytest

from fossiltrace.candidates import CATEGORIES
from fossiltrace.config import ROOT, get_config
from fossiltrace.evolution import build_evolution_tables, window_erosion
from fossiltrace.experiments import ExperimentStore, verify_manifest_outputs
from fossiltrace.phylogeny import bootstrap_tree, center_star_msa, neighbor_joining, run_phylogeny, tree_to_newick
from fossiltrace.pipeline import load_results, rerun_experiment, submit_user_experiment
from fossiltrace.references import ReferenceLibrary
from fossiltrace.simulation import degrade_protein, detect_protein_sequence, mutate_dna, protein_to_dna
from fossiltrace.utils import sha256_file


@pytest.fixture(scope="module")
def tmp_cfg(tmp_path_factory):
    root = tmp_path_factory.mktemp("ft_user")
    return get_config(experiments_dir=root / "experiments", results_dir=root / "results" / "builtin", reports_dir=root / "reports")


@pytest.fixture(scope="module")
def rvt_protein():
    lib = ReferenceLibrary.from_builtin(ROOT / "data" / "builtin")
    return lib.proteins_for_family("RVT_1")[0].sequence


# ---------------------------------------------------------------- user upload integration
def test_user_protein_upload_runs_real_engine_and_is_isolated(tmp_cfg, rvt_protein):
    seq = rvt_protein[:400]
    fasta = f">uploaded_rvt test protein\n" + "\n".join(seq[i : i + 60] for i in range(0, len(seq), 60)) + "\n"
    opts = {"min_fragment_aa": 50, "calibration_cap": 3, "calibration_replicates": 19, "pairwise_replicates": 9, "fdr_threshold": 0.05, "min_coverage": 0.2, "random_seed": 7, "use_builtin_profiles": True, "nonfocal_cap": 2}
    res = submit_user_experiment(tmp_cfg, [{"name": "my_rvt.faa", "bytes": fasta.encode(), "role": "protein", "kind": "protein"}], options=opts, description="unit-test upload")
    eid = res["experiment_id"]
    assert eid.startswith("FT-USER-")
    exp_dir = Path(res["experiment_dir"])
    assert exp_dir.parent == tmp_cfg.experiments_dir / "user"
    # uploaded file preserved byte-for-byte with a checksum in the manifest
    inp = exp_dir / "inputs" / "my_rvt.faa"
    assert inp.exists() and inp.read_text() == fasta
    out = exp_dir / "outputs"
    for name in ["candidates.csv", "candidates.fasta", "pairwise_hits.csv", "hmm_hits.csv", "fragments.csv", "fragments.fasta", "alignments.json", "null_distributions.json", "summary.json", "manifest.json"]:
        assert (out / name).exists(), f"missing {name}"
    data = load_results(out)
    cands = data["candidates"]
    assert len(cands) >= 1
    assert cands["hmm_profile"].iloc[0] in ("RVT_1", "RVT_2")
    assert cands["hmm_score_bits"].iloc[0] > 30
    assert set(cands["category_label"]).issubset(set(CATEGORIES.values()))
    assert (cands["hmm_p"] > 0).all() and (cands["pairwise_p"] > 0).all()
    assert (cands["hmm_p"] <= 1).all()
    # results were written only under the user experiment; built-in mirror untouched
    assert not (tmp_cfg.results_dir / "summary.json").exists()
    manifest = data["manifest"]
    assert manifest["category"] == "user"
    assert manifest["input_checksums"], "input checksums recorded"
    assert sha256_file(inp) in manifest["input_checksums"].values() or sha256_file(inp) in json.dumps(manifest["input_checksums"])
    v = verify_manifest_outputs(exp_dir, manifest)
    assert v["valid"], v
    # user label attached if metadata provided
    assert manifest["statistical_assumptions"]["empirical_p_estimator"].startswith("p = (1 +")


def test_user_dna_upload_with_annotation_and_labels(tmp_cfg):
    lib = ReferenceLibrary.from_builtin(ROOT / "data" / "builtin")
    prot = lib.proteins_for_family("RVE")[0].sequence if "RVE" in lib.models else lib.proteins_for_family("rve")[0].sequence
    import numpy as np

    rng = np.random.default_rng(3)
    dna = protein_to_dna(prot[:260], rng) + "TAATAA" + protein_to_dna(lib.proteins_for_family("rve")[0].sequence[:260], rng)
    fasta = ">dna_construct1 synthetic construct encoding integrase\n" + "\n".join(dna[i : i + 70] for i in range(0, len(dna), 70)) + "\n"
    gff = "##gff-version 3\ndna_construct1\trmsk\tLTR\t1\t200\t.\t+\t.\tID=erv1;Name=LTR7-int\n"
    labels = "id,label\nprot:uploaded,known_homolog\n"
    opts = {"min_fragment_aa": 50, "calibration_cap": 3, "calibration_replicates": 19, "pairwise_replicates": 9, "fdr_threshold": 0.05, "min_coverage": 0.2, "random_seed": 11, "use_builtin_profiles": True, "nonfocal_cap": 2}
    res = submit_user_experiment(
        tmp_cfg,
        [
            {"name": "construct.fna", "bytes": fasta.encode(), "role": "genome", "kind": "dna"},
            {"name": "construct.gff3", "bytes": gff.encode(), "role": "annotation"},
            {"name": "labels.csv", "bytes": labels.encode(), "role": "metadata"},
        ],
        options=opts,
        description="unit-test DNA upload",
    )
    data = load_results(Path(res["experiment_dir"]) / "outputs")
    assert data["summary"]["counts"]["regions"] == 1
    assert data["summary"]["counts"]["fragments"] >= 2
    qc = data["qc"]
    assert qc["n_regions"] == 1
    assert qc.get("n_annotations", 0) >= 1
    assert data["manifest"]["extra"]["labels"].get("prot:uploaded") == "known_homolog"
    assert data["summary"]["privacy"].startswith("All processing was local")


def test_rerun_creates_new_experiment_without_overwriting(tmp_cfg, rvt_protein):
    seq = rvt_protein[:320]
    fasta = f">rerun_seq\n{seq}\n".encode()
    opts = {"min_fragment_aa": 50, "calibration_cap": 2, "calibration_replicates": 19, "pairwise_replicates": 9, "random_seed": 5, "use_builtin_profiles": True, "nonfocal_cap": 1}
    first = submit_user_experiment(tmp_cfg, [{"name": "a.faa", "bytes": fasta, "role": "protein", "kind": "protein"}], options=opts, description="rerun source")
    eid1 = first["experiment_id"]
    out1 = Path(first["experiment_dir"]) / "outputs" / "summary.json"
    mtime1 = out1.stat().st_mtime_ns
    second = rerun_experiment(tmp_cfg, "user", eid1)
    eid2 = second["experiment_id"]
    assert eid2 != eid1
    assert Path(second["experiment_dir"]).parent == tmp_cfg.experiments_dir / "user"
    assert out1.stat().st_mtime_ns == mtime1, "original experiment must not be overwritten"
    m2 = json.loads((Path(second["experiment_dir"]) / "outputs" / "manifest.json").read_text(encoding="utf-8"))
    assert m2["extra"]["rerun_of"] == eid1
    s1 = json.loads(out1.read_text(encoding="utf-8"))
    s2 = json.loads((Path(second["experiment_dir"]) / "outputs" / "summary.json").read_text(encoding="utf-8"))
    assert s1["counts"]["fragments"] == s2["counts"]["fragments"]
    assert s1["counts"]["calibrated_candidates"] == s2["counts"]["calibrated_candidates"]
    # tamper detection
    exp_dir = Path(first["experiment_dir"])
    man = json.loads((exp_dir / "manifest.json").read_text(encoding="utf-8"))
    assert verify_manifest_outputs(exp_dir, man)["valid"]
    target = exp_dir / "outputs" / "candidates.csv"
    original = target.read_bytes()
    target.write_bytes(original + b"\n# tampered\n")
    v = verify_manifest_outputs(exp_dir, man)
    assert not v["valid"] and "candidates.csv" in v["mismatch"]
    target.write_bytes(original)
    assert verify_manifest_outputs(exp_dir, man)["valid"]


def test_rerun_refuses_tampered_input(tmp_cfg, rvt_protein):
    fasta = f">tamper\n{rvt_protein[:300]}\n".encode()
    opts = {"min_fragment_aa": 50, "calibration_cap": 1, "calibration_replicates": 19, "pairwise_replicates": 9, "use_builtin_profiles": True, "nonfocal_cap": 0}
    res = submit_user_experiment(tmp_cfg, [{"name": "t.faa", "bytes": fasta, "role": "protein", "kind": "protein"}], options=opts, description="tamper source")
    inp = Path(res["experiment_dir"]) / "inputs" / "t.faa"
    inp.write_text(">tamper\nMKTAYIAKQRQ\n")
    with pytest.raises(ValueError, match="Checksum mismatch"):
        rerun_experiment(tmp_cfg, "user", res["experiment_id"])


def test_store_delete_removes_files(tmp_cfg):
    store = ExperimentStore(tmp_cfg)
    eid, d = store.create("user", prefix="user")
    (d / "inputs" / "x.txt").write_text("x")
    assert store.delete("user", eid)
    assert not d.exists()
    assert not store.delete("user", eid)
    with pytest.raises(ValueError):
        store.experiment_dir("user", "../escape")


# ---------------------------------------------------------------- phylogeny
def test_phylogeny_requires_sufficient_data():
    res = run_phylogeny({"a": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAE", "b": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAE"})
    assert res["status"] == "insufficient_taxa"
    assert "newick" not in res
    rng = np.random.default_rng(5)
    unrelated = {f"s{i}": "".join("ACDEFGHIKLMNPQRSTVWY"[int(x)] for x in rng.integers(0, 20, 90)) for i in range(5)}
    res2 = run_phylogeny(unrelated)
    assert res2["status"] == "insufficient_similarity"


def test_phylogeny_valid_tree_and_bootstrap():
    base = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKG"
    seqs = {
        "sp1": base,
        "sp2": base.replace("K", "R", 4),
        "sp3": base[:10] + "GG" + base[12:].replace("A", "S", 6),
        "sp4": base[20:],
        "sp5": base.replace("L", "I", 8),
    }
    msa = center_star_msa(seqs)
    assert set(msa["alignment"]) == set(seqs)
    assert msa["columns"] >= max(len(s) for s in seqs.values())
    res = run_phylogeny(seqs, n_boot=25, seed=3)
    assert res["status"] == "ok"
    assert res["newick"].endswith(";")
    assert res["bootstrap_replicates"] == 25
    from fossiltrace.phylogeny import leaves

    assert sorted(leaves(res["tree"])) == sorted(seqs)
    for _, node in __import__("fossiltrace.phylogeny", fromlist=["clades"]).clades(res["tree"]).items():
        assert 0 <= node.get("support", 0) <= 100
    # NJ on a simple additive-ish matrix gives a binary tree with all leaves
    names = ["a", "b", "c", "d"]
    D = [[0, 2, 7, 7], [2, 0, 7, 7], [7, 7, 0, 2], [7, 7, 2, 0]]
    t = neighbor_joining(names, D)
    assert sorted(leaves(t)) == names


# ---------------------------------------------------------------- simulation / evolution unit logic
def test_simulation_functions_deterministic():
    import numpy as np

    seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQH"
    a = degrade_protein(seq, substitution_rate=0.3, rng=np.random.default_rng(1))
    b = degrade_protein(seq, substitution_rate=0.3, rng=np.random.default_rng(1))
    assert a == b and a != seq
    assert len(a[0]) == len(seq)
    dna = protein_to_dna(seq, np.random.default_rng(2))
    assert len(dna) == 3 * len(seq) + 3  # includes the appended TAA stop codon
    m1 = mutate_dna(dna, subst_rate=0.05, frameshift_count=3, stop_introduction_rate=0.02, rng=np.random.default_rng(4))
    m2 = mutate_dna(dna, subst_rate=0.05, frameshift_count=3, stop_introduction_rate=0.02, rng=np.random.default_rng(4))
    assert m1 == m2 and m1 != dna
    assert set(m1) <= set("ACGT")
    thresholds = {"hmm": 15.0, "pairwise": 40.0, "integrated_components": (15.0, 40.0)}
    lib = ReferenceLibrary.from_builtin(ROOT / "data" / "builtin")
    full = lib.proteins_for_family("RVT_1")[0].sequence
    d = detect_protein_sequence(full, lib.models["RVT_1"], lib.proteins_for_family("RVT_1"), thresholds)
    assert d["detected_hmm"] and d["detected_pairwise"] and d["detected_integrated"]
    shuffled = degrade_protein(full, substitution_rate=1.0, rng=np.random.default_rng(9))[0]
    neg = detect_protein_sequence(shuffled, lib.models["RVT_1"], lib.proteins_for_family("RVT_1"), thresholds)
    assert not neg["detected_integrated"]


def test_window_erosion_and_evolution_tables():
    dna = "ATG" + "GCT" * 60 + "TAA" + "CCC" * 10 + "ATG" + "GAT" * 60 + "TGA"
    m = window_erosion(dna, min_aa=30)
    assert m["stop_density_per_kb"] > 0
    assert m["max_fragment_aa"] >= 50
    rows = [{"locus_id": "L1", "region_id": "L1__homo_sapiens", "species": "homo_sapiens", "label": "Human", "clade": "Primates", "status": "ok_human", "chrom": "chr1", "window_start_1based": 1, "window_end_1based": len(dna), "length_bp": len(dna), "gc_content": 0.5, "n_fraction": 0.0, "notes": ""}]
    hmm_rows = [{"species": "homo_sapiens", "locus_id": "L1", "profile_key": "RVT_1", "score_bits": 120.0, "region_id": "L1__homo_sapiens"}]
    evo = build_evolution_tables(rows, {"L1__homo_sapiens": dna}, hmm_rows, min_aa=30)
    assert evo["presence_absence"] and evo["presence_absence"][0]["RVT_1"] == 1
    assert evo["families"] == ["RVT_1"]
    assert evo["interpretation_notes"]
