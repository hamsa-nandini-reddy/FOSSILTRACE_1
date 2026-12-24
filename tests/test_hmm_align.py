"""Tests for the ftpv profile-HMM engine, Smith-Waterman aligner and homology wrappers."""
from __future__ import annotations

import numpy as np
import pytest

from fossiltrace.align import format_alignment, load_matrix, local_align
from fossiltrace.config import Config
from fossiltrace.hmm import load_hmm, parse_hmm, pyhmmer_available, scan_profiles, score_profile
from fossiltrace.homology import pairwise_hit, pairwise_search, prefilter_references, profile_scan
from fossiltrace.references import ReferenceLibrary
from fossiltrace.statistics import shuffle_sequence


@pytest.fixture(scope="module")
def library():
    return ReferenceLibrary.from_builtin(Config().data_dir)


@pytest.fixture(scope="module")
def rvt_model(library):
    return library.models["RVT_1"]


@pytest.fixture(scope="module")
def rvt_ref(library):
    return library.proteins_for_family("RVT_1")[0]


# ---------------------------------------------------------------- HMM
def test_parse_hmm_structure(rvt_model):
    assert rvt_model.accession.startswith("PF00078")
    assert rvt_model.length > 100
    assert rvt_model.match_emit.shape == (rvt_model.length, 20)
    assert len(rvt_model.consensus) == rvt_model.length
    # emissions are finite log-odds relative to the HMMER background (can be positive or negative)
    assert np.all(np.isfinite(rvt_model.match_emit))
    assert float(rvt_model.match_emit.std()) > 0.1


def test_parse_hmm_rejects_garbage():
    with pytest.raises(Exception):
        parse_hmm("not an hmm file")


def test_score_profile_true_sequence_vs_shuffle(rvt_model, rvt_ref):
    seq = rvt_ref.sequence
    res = score_profile(rvt_model, seq, traceback=True)
    assert res["score_bits"] > 50
    assert 0.5 <= res["hmm_coverage"] <= 1.0
    assert res["hmm_start"] >= 1 and res["hmm_end"] <= rvt_model.length
    assert res["seq_start"] < res["seq_end"] <= len(seq)
    assert len(res["q_aligned"]) == len(res["t_aligned"]) > 0
    rng = np.random.default_rng(7)
    sh = shuffle_sequence(seq, rng)
    res_sh = score_profile(rvt_model, sh, traceback=True)
    assert res_sh["score_bits"] < res["score_bits"] - 20
    # rescoring is deterministic
    again = score_profile(rvt_model, seq, traceback=False)
    assert again["score_bits"] == pytest.approx(score_profile(rvt_model, seq, traceback=False)["score_bits"])


def test_score_profile_edge_cases(rvt_model):
    assert score_profile(rvt_model, "", traceback=True)["score_bits"] == 0.0
    short = score_profile(rvt_model, "MKTAYIAKQRQ", traceback=True)
    assert short["score_bits"] < 20
    xseq = score_profile(rvt_model, "X" * 80 + "ACDEFGHIKL" * 4, traceback=True)
    assert np.isfinite(xseq["score_bits"])


def test_scan_and_profile_scan(rvt_model, library, rvt_ref):
    res = scan_profiles(library.models, rvt_ref.sequence)
    assert res["profile"] == "RVT_1"
    assert set(res["all_scores"]) == set(library.models)
    ps = profile_scan(library.models, rvt_ref.sequence, "q1", traceback=True, build_strings=False)
    assert ps["profile_key"] == "RVT_1"
    assert ps["score_bits"] == pytest.approx(res["score_bits"])
    assert not ps.get("q_aligned")
    ps_str = profile_scan(library.models, rvt_ref.sequence, "q1", traceback=True, build_strings=True)
    assert ps_str["q_aligned"]


def test_pyhmmer_status_is_triple():
    ok, msg = pyhmmer_available()
    assert isinstance(ok, bool) and isinstance(msg, str) and msg


# ---------------------------------------------------------------- alignment
def test_blosum62_matrix_loaded():
    m = load_matrix("BLOSUM62")
    assert m is not None


def test_local_align_identity_and_similarity():
    seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQAGVWPAAVRESVPSLL"
    res = local_align(seq, seq, traceback=True)
    assert res["score"] > 0
    assert res["pct_identity"] == pytest.approx(100.0)
    assert res["query_coverage"] == pytest.approx(1.0)
    assert res["ref_coverage"] == pytest.approx(1.0)
    assert res["alignment_length"] == len(seq)
    assert res["identities"] == len(seq)
    assert res["aligned_query"] == seq and res["aligned_ref"] == seq
    assert res["q_start"] == 0 and res["q_end"] == len(seq)
    assert res["algorithm"] and res["software_version"]


def test_local_align_close_homologue_has_gaps():
    seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRL"
    mut = seq[:20] + "GGG" + seq[20:50] + seq[53:80] + "WW" + seq[80:]
    res = local_align(seq, mut, traceback=True)
    assert res["score"] > 100
    assert 70 < res["pct_identity"] < 100
    assert res["gaps"] >= 3
    assert res["query_coverage"] > 0.6
    txt = format_alignment(res["aligned_query"], res["aligned_ref"], width=40)
    assert len(txt) > 100 and "|" in txt


def test_local_align_unrelated_and_edge_cases():
    a = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRL"
    b = "WWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWW"
    res = local_align(a, b, traceback=True)
    assert res["score"] >= 0
    assert res["pct_identity"] >= 0
    empty = local_align("", a, traceback=True)
    assert empty["score"] == 0 and empty["alignment_length"] == 0
    score_only = local_align(a, a, traceback=False)
    assert score_only["score"] == local_align(a, a, traceback=True)["score"]


def test_pairwise_hit_and_search(rvt_ref, library):
    hit = pairwise_hit(rvt_ref.sequence, "q", rvt_ref)
    assert hit["ref_id"] == rvt_ref.id
    assert hit["pct_identity"] == pytest.approx(100.0)
    assert hit["algorithm"] and hit["software_version"]
    assert hit["family"] == "RVT_1"
    best = pairwise_search(rvt_ref.sequence, "q", library.proteins, top_n=4)
    assert best["score"] > 100
    assert best["ref_id"]
    cands = prefilter_references(rvt_ref.sequence, library.proteins, top_n=3)
    assert len(cands) == 3
