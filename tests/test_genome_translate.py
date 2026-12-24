"""Tests for FASTA/GFF3/GTF/GenBank parsing, coordinates and six-frame translation."""
from __future__ import annotations

import math

import pytest

from fossiltrace.genome import (
    ParseReport,
    annotation_to_gff3,
    detect_sequence_type,
    gc_content,
    low_complexity_fraction,
    map_coordinates,
    parse_fasta_text,
    parse_gff_text,
    shannon_entropy,
    slice_region,
    validate_nucleotide,
    validate_protein,
)
from fossiltrace.translate import (
    find_stop_delimited_segments,
    protein_to_genomic,
    reverse_complement,
    six_frame_translate,
    translate_codon,
    translate_region,
    translate_sequence,
)


# ---------------------------------------------------------------- FASTA
def test_fasta_multiline_and_duplicates():
    text = ">seq1 first record\nACGTACGT\nACGT\n>seq2 second\nTTTTGGGGCCCC\n"
    rep = ParseReport()
    recs = parse_fasta_text(text, rep)
    assert [r.id for r in recs] == ["seq1", "seq2"]
    assert recs[0].sequence == "ACGTACGTACGT"
    assert recs[0].description == "first record"
    assert len(recs[0].sequence) == 12
    assert not rep.errors


def test_fasta_empty_and_malformed():
    rep = ParseReport()
    recs = parse_fasta_text("", rep)
    assert recs == []
    assert any(i.code == "empty_file" for i in rep.errors)
    rep2 = ParseReport()
    recs2 = parse_fasta_text(">a\nACGT\n>a\nACGT\n", rep2)
    assert len(recs2) == 2
    assert any(i.code == "duplicate_id" and i.level == "error" for i in rep2.issues)
    rep3 = ParseReport()
    recs3 = parse_fasta_text(">empty\n>seq\nACGT\n", rep3)
    assert [r.id for r in recs3] == ["seq"]
    assert any(i.code == "empty_sequence" and i.level == "error" for i in rep3.issues)
    rep4 = ParseReport()
    assert parse_fasta_text("ACGT\n", rep4) == []
    assert any(i.code == "data_before_header" for i in rep4.issues)


def test_fasta_invalid_characters_reported():
    rep = ParseReport()
    recs = parse_fasta_text(">bad\nACGT!!ZZ\n", rep)
    assert len(recs) == 1
    assert any(i.level in ("error", "warning") and "unexpected" in i.message.lower() for i in rep.issues)


# ---------------------------------------------------------------- validation
def test_validate_nucleotide_and_protein():
    v = validate_nucleotide("ACGTNNacgt")
    assert v["valid"] and v["length"] == 10
    assert v["ambiguous_bases"] == 2
    assert math.isclose(v["gc_content"], 4 / 8)  # GC among A+C+G+T only
    bad = validate_nucleotide("ACGTZZ")
    assert not bad["valid"] and "Z" in bad["invalid_characters"]
    p = validate_protein("MKT*X")
    assert p["valid"]
    assert not validate_protein("MKT123")["valid"]
    assert detect_sequence_type("ACGTACGTACGT") == "dna"
    assert detect_sequence_type("MKTLLLTLVV") == "protein"


def test_basic_sequence_stats():
    assert math.isclose(gc_content("GGCCAT"), 4 / 6)
    assert shannon_entropy("AAAA") == 0.0
    assert shannon_entropy("ACGT") == 2.0
    assert low_complexity_fraction("AAAAAAAAAAAAAAAAAAAA") > 0.9
    assert low_complexity_fraction("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ") < 0.5


# ---------------------------------------------------------------- coordinates
def test_reverse_complement_and_slice():
    assert reverse_complement("ATGCC") == "GGCAT"
    assert reverse_complement("NNACGT") == "ACGTNN"
    assert slice_region("AAACCCGGGTTT", 4, 6, "+") == "CCC"
    assert slice_region("AAACCCGGGTTT", 4, 6, "-") == "GGG"


def test_map_coordinates_plus_and_minus():
    # sub-interval coordinates are relative to the region in its own 5'->3' orientation
    assert map_coordinates(101, 200, "+", 11, 20) == (111, 120, "+")
    s, e, strand = map_coordinates(101, 200, "-", 11, 20)
    assert strand == "-"
    assert (s, e) == (181, 190)
    with pytest.raises(ValueError):
        map_coordinates(101, 200, "+", 1, 200)


# ---------------------------------------------------------------- translation
def test_translate_codon_and_frames():
    assert translate_codon("ATG") == "M"
    assert translate_codon("TAA") == "*"
    assert translate_codon("NNN") == "X"
    assert translate_codon("GCN") == "A"
    assert translate_sequence("ATGGCTTAA", 0) == "MA*"
    frames = six_frame_translate("ATGGCTTAA")
    assert set(frames) == {"f1", "f2", "f3", "r1", "r2", "r3"}
    assert frames["f1"]["protein"] == "MA*"
    assert frames["r1"]["strand"] == "-"
    assert frames["r1"]["offset"] == 0
    assert frames["r2"]["offset"] == 1


def test_stop_delimited_segments():
    prot = "M" * 30 + "*" + "K" * 10 + "*" + "A" * 25
    segs = find_stop_delimited_segments(prot, min_aa=20)
    assert segs == [(0, 30), (42, 67)]
    assert not find_stop_delimited_segments("MK*", min_aa=5)


def test_translate_region_plus_strand_coordinates():
    dna = "TAA" + "ATG" + "GCT" * 20 + "TAA" + "GGG" * 5
    region_start = 5000
    res = translate_region(dna, "reg", "chr1", region_start, min_aa=15)
    frags = [f for f in res["fragments"] if f.frame_name == "f1"]
    assert len(frags) == 1
    f = frags[0]
    assert f.sequence == "M" + "A" * 20
    assert f.strand == "+" and f.frame == 1
    assert f.aa_start == 1 and f.aa_end == 22
    assert f.genomic_start == region_start + 3
    assert f.genomic_end == region_start + 3 + 3 * 21
    assert f.partial_5prime is False  # preceded by TAA stop codon
    assert f.partial_3prime is False  # followed by TAA stop codon
    # coordinate consistency: translated genomic slice equals the fragment
    assert translate_sequence(dna[3 : 3 + 63], 0) == f.sequence


def test_translate_region_minus_strand_coordinates():
    plus_orf = "ATG" + "GCT" * 10 + "TAA"
    dna = reverse_complement(plus_orf)
    region_start = 800
    res = translate_region(dna, "reg", "chr2", region_start, min_aa=10)
    minus = [f for f in res["fragments"] if f.strand == "-" and f.frame_name == "r1" and f.sequence == "M" + "A" * 10]
    assert len(minus) == 1
    f = minus[0]
    assert f.sequence == "M" + "A" * 10  # 11 sense codons; the TAA stop is not part of the fragment
    assert f.frame_name.startswith("r")
    # plus-strand interval: [start+3, start+36) -> 33 bp, 11 codons
    assert f.genomic_start == region_start + 3
    assert f.genomic_end == region_start + 36
    assert f.genomic_end - f.genomic_start == 3 * len(f.sequence)
    sub = dna[f.genomic_start - region_start : f.genomic_end - region_start]
    assert translate_sequence(reverse_complement(sub), 0) == f.sequence


def test_translate_region_ambiguous_and_multiple_fragments():
    dna = "ATG" + "NNN" + "GCT" * 8 + "TAA" + "CCC" + "ATG" + "GAT" * 8 + "TGA"
    res = translate_region(dna, "reg", "chr3", 100, min_aa=6)
    seqs = [f.sequence for f in res["fragments"]]
    assert any("X" in s for s in seqs)
    assert len(res["fragments"]) >= 2
    assert res["n_fragments"] == len(res["fragments"])
    for f in res["fragments"]:
        assert f.genomic_end > f.genomic_start
        assert 0 <= f.genomic_start - 100 < len(dna)
        assert f.genomic_end - 100 <= len(dna)


def test_protein_to_genomic_mapping():
    gs, ge = protein_to_genomic("f1", 300, 1000, 2, 5, 0)
    assert (gs, ge) == (1006, 1015)
    gs, ge = protein_to_genomic("r1", 300, 1000, 0, 3, 0)
    assert (gs, ge) == (1300 - 9, 1300 - 0)


# ---------------------------------------------------------------- GFF / GTF / GenBank helpers
def test_parse_gff3_and_gtf():
    gff = "##gff-version 3\nchr1\trmsk\tLTR\t101\t200\t.\t+\t.\tID=erv1;Name=LTR7-int\nchr1\trmsk\tLTR\t301\t400\t.\t-\t.\tID=erv2\n"
    rep = ParseReport()
    anns = parse_gff_text(gff, style="gff3", report=rep, seq_lengths={"chr1": 1000})
    assert len(anns) == 2
    assert anns[0].seqid == "chr1" and anns[0].start == 101 and anns[0].end == 200
    assert anns[0].strand == "+" and anns[0].type == "LTR"
    assert anns[0].get("Name") == "LTR7-int"
    assert not rep.errors
    bad = ParseReport()
    anns_bad = parse_gff_text("chr1\trmsk\tLTR\t500\t100\t.\t+\t.\tID=oops\nchr1\trmsk\tLTR\tabc\t200\t.\t+\t.\tID=oops2\n", report=bad)
    assert len(anns_bad) == 0
    assert bad.errors
    gtf = 'chr1\trmsk\tLTR\t101\t200\t.\t+\t.\tgene_id "erv1"; transcript_id "t1";\n'
    anns2 = parse_gff_text(gtf, style="gtf")
    assert len(anns2) == 1
    assert anns2[0].start == 101 and anns2[0].end == 200
    roundtrip = annotation_to_gff3([a.to_dict() for a in anns])
    assert "##gff-version 3" in roundtrip and "LTR" in roundtrip


def test_gff_out_of_range_annotation_flagged():
    rep = ParseReport()
    anns = parse_gff_text("chr1\tsrc\tgene\t1\t5000\t.\t+\t.\tID=g1\n", report=rep, seq_lengths={"chr1": 1000})
    assert len(anns) == 0
    assert any(i.level == "error" and i.code == "out_of_bounds" for i in rep.issues)


def test_genbank_minimal_parse(tmp_path):
    gb = (
        "LOCUS       TEST0001                  30 bp    DNA     linear   UNK\n"
        "DEFINITION  synthetic test record.\n"
        "ACCESSION   TEST0001\n"
        "FEATURES             Location/Qualifiers\n"
        "     source          1..24\n"
        "                     /organism=\"synthetic construct\"\n"
        "     gene            4..21\n"
        "                     /gene=\"orf1\"\n"
        "ORIGIN\n"
        "        1 atggctgctg ctgctgctgc tgcttaaggg\n"
        "//\n"
    )
    p = tmp_path / "t.gb"
    p.write_text(gb, encoding="utf-8")
    from fossiltrace.genome import parse_genbank

    recs = parse_genbank(p)
    assert len(recs) == 1
    assert recs[0]["id"].startswith("TEST")
    assert len(recs[0]["sequence"]) == 30
    feats = {a["type"] for a in recs[0]["annotations"]}
    assert "gene" in feats
    gene = [a for a in recs[0]["annotations"] if a["type"] == "gene"][0]
    assert gene["start"] == 4 and gene["end"] == 21
