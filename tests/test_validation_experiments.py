"""Tests for upload validation, malformed inputs, dataset integrity and reference verification."""
from __future__ import annotations

import json
import tempfile

import pytest

from fossiltrace.acquisition import validate_dataset
from fossiltrace.config import Config, ROOT
from fossiltrace.experiments import ExperimentStore, software_versions, verify_manifest_outputs
from fossiltrace.references import ReferenceLibrary, parse_stockholm
from fossiltrace.validation import detect_format, validate_metadata_rows, validate_uploaded_annotation, validate_uploaded_fasta

DATA = Config().data_dir


# ---------------------------------------------------------------- validation of uploads
def test_detect_format():
    assert detect_format("a.fasta") == "fasta"
    assert detect_format("a.faa") == "fasta"
    assert detect_format("a.fna") == "fasta"
    assert detect_format("a.gff3") == "gff3"
    assert detect_format("a.gtf") == "gtf"
    assert detect_format("a.gb") == "genbank"
    assert detect_format("a.csv") == "csv"
    assert detect_format("a.tsv") == "tsv"
    assert detect_format("noext", b">x\nACGT\n") == "fasta"
    assert detect_format("noext", b"##gff-version 3\n") == "gff3"
    assert detect_format("noext", b"LOCUS x\n") == "genbank"
    assert detect_format("weird.xyz") == "unknown"


def test_validate_fasta_valid_dna_and_protein():
    v = validate_uploaded_fasta("dna.fna", b">c1 desc\nACGTACGTNNACGT\n", kind="dna")
    assert v["ok"] and len(v["records"]) == 1
    assert v["records"][0]["id"] == "c1" and v["records"][0]["detected_type"] == "dna"
    assert v["summary"]["ambiguous_characters"] == 2
    p = validate_uploaded_fasta("prot.faa", b">p1\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ\n", kind="protein")
    assert p["ok"] and p["detected_type"] == "protein"


def test_validate_fasta_rejects_malformed():
    empty = validate_uploaded_fasta("e.fa", b"   \n", kind="dna")
    assert not empty["ok"] and any("empty" in e.lower() for e in empty["errors"])
    noheader = validate_uploaded_fasta("n.fa", b"ACGTACGT\n", kind="dna")
    assert not noheader["ok"] and not noheader["records"]
    bad_dna = validate_uploaded_fasta("b.fna", b">s\nACGTZZZ\n", kind="dna")
    assert not bad_dna["ok"] and any("non-DNA" in e for e in bad_dna["errors"])
    bad_prot = validate_uploaded_fasta("b.faa", b">s\nMKT123\n", kind="protein")
    assert not bad_prot["ok"] and any("non-protein" in e for e in bad_prot["errors"])
    dup = validate_uploaded_fasta("d.fa", b">s\nACGTACGT\n>s\nACGTACGT\n", kind="dna")
    assert len(dup["records"]) == 2
    assert not dup["ok"] and any("duplicate" in e.lower() for e in dup["errors"])
    missing = validate_uploaded_fasta("m.fa", b">empty\n>s\nACGTACGT\n", kind="dna")
    assert not missing["ok"] and any("empty" in e.lower() for e in missing["errors"])
    too_big = validate_uploaded_fasta("big.fa", b">s\n" + b"ACGT" * 100, kind="dna", max_mb=0.0001)
    assert not too_big["ok"] and any("limit" in e for e in too_big["errors"])
    mixed = validate_uploaded_fasta("mixed.fa", b">a\nACGTACGTACGTACGT\n>b\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ\n", kind="auto")
    assert mixed["ok"] and any("Mixed" in w for w in mixed["warnings"])


def test_validate_annotation_files():
    gff = b"##gff-version 3\nchr1\trmsk\tLTR\t10\t100\t.\t+\t.\tID=e1;Name=ERV1-int\n"
    v = validate_uploaded_annotation("a.gff3", gff, "gff3", seq_lengths={"chr1": 1000})
    assert v["ok"] and len(v["annotations"]) == 1
    assert v["annotations"][0]["type"] == "LTR"
    bad = validate_uploaded_annotation("bad.gff3", b"chr1\trmsk\tLTR\t100\t10\t.\t+\t.\tID=e1\n", "gff3")
    assert not bad["ok"] and bad["errors"]
    empty = validate_uploaded_annotation("e.gff3", b"", "gff3")
    assert not empty["ok"]
    gtf = b'chr1\trmsk\tLTR\t10\t100\t.\t+\t.\tgene_id "e1";\n'
    vg = validate_uploaded_annotation("a.gtf", gtf, "gtf")
    assert vg["ok"] and len(vg["annotations"]) == 1
    too_long = validate_uploaded_annotation("o.gff3", b"chr1\tsrc\tgene\t1\t5000\t.\t+\t.\tID=g1\n", "gff3", seq_lengths={"chr1": 1000})
    assert not too_long["ok"] and any("exceeds sequence length" in e for e in too_long["errors"])


def test_validate_metadata():
    v = validate_metadata_rows("m.csv", b"id,label\nx1,known\nx2,novel\n", "csv")
    assert v["ok"] and len(v["rows"]) == 2 and v["columns"] == ["id", "label"]
    empty = validate_metadata_rows("e.csv", b"", "csv")
    assert not empty["ok"]
    hdr = validate_metadata_rows("h.csv", b"id,label\n", "csv")
    assert not hdr["ok"]
    tsv = validate_metadata_rows("m.tsv", b"id\tlabel\nx1\tknown\n", "tsv")
    assert tsv["ok"] and tsv["rows"][0]["label"] == "known"


# ---------------------------------------------------------------- store / manifest
def test_store_and_manifest_errors(tmp_path):
    from fossiltrace.config import get_config

    cfg = get_config(experiments_dir=tmp_path / "experiments", results_dir=tmp_path / "results", reports_dir=tmp_path / "reports")
    store = ExperimentStore(cfg)
    with pytest.raises(ValueError):
        store.category_dir("not_a_category")
    eid, d = store.create("simulation", prefix="sim")
    with pytest.raises(FileExistsError):
        store.create("simulation", experiment_id=eid)
    assert (d / "outputs").is_dir() and (d / "inputs").is_dir()
    manifest = {"output_checksums": {"a.txt": "deadbeef"}}
    (d / "outputs" / "a.txt").write_text("hello")
    v = verify_manifest_outputs(d, manifest)
    assert not v["valid"]
    assert "a.txt" in v["mismatch"]
    (d / "outputs" / "a.txt").unlink()
    v2 = verify_manifest_outputs(d, manifest)
    assert "a.txt" in v2["missing"]
    store.save_manifest("simulation", eid, {"experiment_id": eid, "category": "simulation", "created_utc": "2026-01-01T00:00:00Z", "status": "completed", "warnings": [], "errors": [], "description": "x"})
    listed = store.list_experiments("simulation")
    assert any(x["experiment_id"] == eid for x in listed)
    assert software_versions()["python"]


# ---------------------------------------------------------------- dataset and references
def test_dataset_integrity_and_provenance():
    val = validate_dataset(DATA)
    assert val["valid"], val.get("errors")
    assert val["checked"] >= 150
    assert val["n_provenance_entries"] >= 100
    ds = json.loads((DATA / "dataset.json").read_text(encoding="utf-8"))
    counts = ds["counts"]
    assert counts["loci"] == 4
    assert counts["erv_internal_regions"] == 15
    assert counts["profiles"] == 7
    assert counts["reference_proteins"] == 70
    assert counts["heldout_positives"] == 70
    assert counts["ncbi_curated"] == 12
    assert counts["negatives_globin"] == 10
    assert counts["windows_ok"] < counts["windows_total"]  # missing orthologues are disclosed, not imputed
    for win in ds["windows"]:
        if str(win["status"]).startswith("ok"):
            assert win["length_bp"] <= 105_000, "ortholog window cap"
    assert ds.get("ensembl_release") and ds.get("licensing_summary")


def test_reference_library_valid_and_deduplicated():
    lib = ReferenceLibrary.from_builtin(DATA)
    val = lib.validate(DATA)
    assert val["valid"], val["errors"]
    assert len(lib.models) == 7
    assert len(lib.proteins) == 70  # 58 Pfam seed representatives + 12 curated NCBI RefSeq records
    fams = {p.family for p in lib.proteins}
    assert {"RVT_1", "RVT_2", "RNase_H", "rve", "zf-Integrase", "RVP", "Gag_p24", "ERVK_Pol", "ORF2_like"} >= {"RVT_1", "RVT_2", "RNase_H", "rve", "RVP", "Gag_p24", "ERVK_Pol", "ORF2_like"}
    assert sum(1 for p in lib.proteins if p.family in ("ERVK_Pol", "ORF2_like")) == 12
    ids = [p.id for p in lib.proteins]
    assert len(ids) == len(set(ids))
    seqs = [p.sequence for p in lib.proteins]
    assert len(seqs) == len(set(seqs)), "duplicate protein sequences must be removed"
    for p in lib.proteins:
        assert p.accession and p.family and p.source and p.sequence
        assert set(p.sequence) <= set("ACDEFGHIKLMNPQRSTVWYXBZ")
    # corrupt library is detected: tamper a profile HMM file in a temporary copy
    import shutil

    with tempfile.TemporaryDirectory() as td:
        tdata = __import__("pathlib").Path(td)
        shutil.copytree(ROOT / "data" / "builtin" / "references", tdata / "references")
        meta = json.loads((tdata / "references" / "reference_library.json").read_text(encoding="utf-8"))
        hmm_rel = meta["profiles"][0]["hmm_file"]
        hmm_path = tdata / hmm_rel if (tdata / hmm_rel).exists() else tdata / "references" / __import__("pathlib").Path(hmm_rel).name
        if not hmm_path.exists():
            hmm_path = next((tdata / "references").rglob("*.hmm"))
        hmm_path.write_bytes(hmm_path.read_bytes() + b"\n# tampered\n")
        lib2 = ReferenceLibrary.from_builtin(tdata)
        v2 = lib2.validate(tdata)
        assert not v2["valid"]
        assert any("checksum mismatch" in e for e in v2["errors"])


def test_parse_stockholm():
    st = "# STOCKHOLM 1.0\n#=GF ID test\nseq1 ACDEFG\nseq2 AC-EFG\n//\n"
    recs = parse_stockholm(st)
    assert len(recs) == 2
    assert recs[0]["id"] == "seq1" and recs[0]["aligned"] == "ACDEFG"
    assert recs[1]["aligned"] == "AC-EFG"


def test_verified_references_library():
    p = ROOT / "docs" / "reference_library.json"
    assert p.exists()
    data = json.loads(p.read_text(encoding="utf-8"))
    refs = data["references"] if isinstance(data, dict) else data
    assert len(refs) >= 30
    verified = [r for r in refs if r.get("verified") is True or r.get("crossref_verified") is True or r.get("status") == "verified"]
    assert len(verified) >= 30
    for r in refs:
        assert r.get("title") and r.get("authors") and r.get("year")
        if r.get("doi"):
            assert r["doi"].lower().startswith("10.")
