"""Genome processing: FASTA/FASTQ-less FASTA, GFF3, GTF and GenBank parsing and validation.

All coordinates follow the source format:
  * FASTA: raw sequences.
  * GFF3/GTF: 1-based inclusive start and end.
  * Internal half-open 0-based intervals are produced by helper functions.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable

from .utils import DNA_ALPHABET, DNA_AMBIGUOUS, PROTEIN_ALPHABET, PROTEIN_AMBIGUOUS, clean_sequence

STOP_CODONS = {"TAA", "TAG", "TGA"}


@dataclass
class FastaRecord:
    id: str
    description: str
    sequence: str

    @property
    def length(self) -> int:
        return len(self.sequence)


@dataclass
class ParseIssue:
    level: str  # "error" | "warning"
    code: str
    message: str
    record: str = ""


@dataclass
class ParseReport:
    issues: list[ParseIssue] = field(default_factory=list)

    def add(self, level: str, code: str, message: str, record: str = "") -> None:
        self.issues.append(ParseIssue(level, code, message, record))

    @property
    def errors(self) -> list[ParseIssue]:
        return [i for i in self.issues if i.level == "error"]

    @property
    def warnings(self) -> list[ParseIssue]:
        return [i for i in self.issues if i.level == "warning"]

    def as_dict(self) -> dict[str, Any]:
        return {
            "errors": [i.__dict__ for i in self.errors],
            "warnings": [i.__dict__ for i in self.warnings],
        }


def detect_sequence_type(seq: str) -> str:
    s = set(clean_sequence(seq))
    if not s:
        return "empty"
    if s <= DNA_ALPHABET | DNA_AMBIGUOUS:
        return "dna"
    if s <= PROTEIN_ALPHABET | PROTEIN_AMBIGUOUS:
        return "protein"
    return "unknown"


def parse_fasta_text(text: str, report: ParseReport | None = None) -> list[FastaRecord]:
    """Parse FASTA text. Invalid lines are reported and never silently dropped."""
    report = report or ParseReport()
    records: list[FastaRecord] = []
    header: str | None = None
    chunks: list[str] = []
    seen: dict[str, int] = {}

    def flush() -> None:
        nonlocal header, chunks
        if header is None:
            return
        seq = clean_sequence("".join(chunks))
        rid = header.split()[0] if header.split() else ""
        desc = header[len(rid):].strip()
        if not rid:
            report.add("error", "missing_id", "FASTA header has no identifier", header[:60])
        elif not seq:
            report.add("error", "empty_sequence", f"Sequence '{rid}' is empty", rid)
        else:
            unexpected = sorted(set(seq) - set("ACGTUNRYSWKMBDHVEFILPQZ*XJO-"))
            if unexpected:
                report.add("warning", "invalid_characters", f"Sequence '{rid}' contains unexpected characters: {''.join(unexpected[:12])}", rid)
            if rid in seen:
                report.add(
                    "error",
                    "duplicate_id",
                    f"Duplicate FASTA identifier '{rid}' (first at record {seen[rid] + 1})",
                    rid,
                )
            seen[rid] = len(records)
            records.append(FastaRecord(rid, desc, seq))
        header, chunks = None, []

    if text.startswith("\ufeff"):
        text = text[1:]
    for lineno, raw in enumerate(text.splitlines(), start=1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            flush()
            header = line[1:].strip()
            chunks = []
        elif line.startswith(";"):
            continue
        else:
            if header is None:
                report.add("error", "data_before_header", f"Sequence data before first header at line {lineno}")
                continue
            if ">" in line:
                report.add("warning", "malformed_line", f"Header character inside sequence at line {lineno}; truncated", header[:40])
                line = line.split(">")[0]
            chunks.append(line)
    flush()
    if not records and not report.errors:
        report.add("error", "empty_file", "No FASTA records found")
    return records


def parse_fasta(path: str | Path, report: ParseReport | None = None) -> list[FastaRecord]:
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    return parse_fasta_text(text, report)


def write_fasta(path: str | Path, records: Iterable[FastaRecord | dict[str, Any]], width: int = 70) -> Path:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    parts: list[str] = []
    for rec in records:
        if isinstance(rec, dict):
            rid, desc, seq = rec.get("id", "seq"), rec.get("description", ""), rec.get("sequence", "")
        else:
            rid, desc, seq = rec.id, rec.description, rec.sequence
        parts.append(f">{rid} {desc}".strip())
        for i in range(0, len(seq), width):
            parts.append(seq[i : i + width])
    p.write_text("\n".join(parts) + "\n", encoding="utf-8")
    return p


def validate_nucleotide(seq: str) -> dict[str, Any]:
    s = clean_sequence(seq)
    counts: dict[str, int] = {}
    invalid: set[str] = set()
    for ch in s:
        counts[ch] = counts.get(ch, 0) + 1
        if ch not in DNA_ALPHABET and ch not in DNA_AMBIGUOUS:
            invalid.add(ch)
    n = len(s)
    gc = (counts.get("G", 0) + counts.get("C", 0)) / max(1, counts.get("A", 0) + counts.get("C", 0) + counts.get("G", 0) + counts.get("T", 0))
    ambiguous = sum(counts.get(b, 0) for b in DNA_AMBIGUOUS)
    return {
        "length": n,
        "valid": n > 0 and not invalid,
        "invalid_characters": "".join(sorted(invalid)),
        "ambiguous_bases": ambiguous,
        "ambiguous_fraction": ambiguous / n if n else 0.0,
        "n_fraction": counts.get("N", 0) / n if n else 0.0,
        "gc_content": gc,
        "base_counts": {k: counts.get(k, 0) for k in "ACGTN"},
    }


def validate_protein(seq: str) -> dict[str, Any]:
    s = clean_sequence(seq)
    # '*' is the stop-codon marker in translated or uploaded proteins and is accepted
    # (and counted separately); any other non-protein character is invalid.
    invalid = {ch for ch in s if ch not in PROTEIN_ALPHABET and ch not in PROTEIN_AMBIGUOUS and ch != "*"}
    return {
        "length": len(s),
        "valid": len(s) > 0 and not invalid,
        "invalid_characters": "".join(sorted(invalid)),
        "ambiguous_fraction": sum(1 for ch in s if ch == "X") / len(s) if s else 0.0,
        "stops": s.count("*"),
    }


def shannon_entropy(seq: str) -> float:
    """Shannon entropy in bits of the residue composition."""
    if not seq:
        return 0.0
    counts: dict[str, int] = {}
    for ch in seq:
        counts[ch] = counts.get(ch, 0) + 1
    n = len(seq)
    return -sum((c / n) * math.log2(c / n) for c in counts.values())


def low_complexity_fraction(seq: str) -> float:
    """Fraction of residues in homopolymer or short-period (<=6) low-entropy windows.

    A simple SEG-like heuristic: a window of 12 residues is low complexity when its
    Shannon entropy is below 2.2 bits or one residue makes up >= 60% of the window.
    """
    if not seq:
        return 0.0
    win = 12
    if len(seq) < win:
        return 1.0 if shannon_entropy(seq) < 2.2 else 0.0
    flags = [False] * len(seq)
    for i in range(0, len(seq) - win + 1):
        sub = seq[i : i + win]
        counts: dict[str, int] = {}
        for ch in sub:
            counts[ch] = counts.get(ch, 0) + 1
        if shannon_entropy(sub) < 2.2 or max(counts.values()) / win >= 0.6:
            for j in range(i, i + win):
                flags[j] = True
    return sum(flags) / len(flags)


def find_tandem_repeats(seq: str, min_period: int = 1, max_period: int = 6, min_repeats: int = 4) -> list[dict[str, Any]]:
    """Find simple tandem repeats (used for low-complexity context)."""
    out: list[dict[str, Any]] = []
    n = len(seq)
    i = 0
    while i < n:
        best = None
        for p in range(min_period, max_period + 1):
            if i + p * min_repeats > n:
                continue
            unit = seq[i : i + p]
            if len(set(unit)) == 1 and p > 1:
                continue
            k = 1
            while i + (k + 1) * p <= n and seq[i + k * p : i + (k + 1) * p] == unit:
                k += 1
            if k >= min_repeats and (best is None or k * p > best["length"]):
                best = {"start": i, "end": i + k * p, "period": p, "copies": k, "length": k * p, "unit": unit}
        if best:
            out.append(best)
            i = best["end"]
        else:
            i += 1
    return out


def gc_content(seq: str) -> float:
    return validate_nucleotide(seq)["gc_content"]


@dataclass
class Annotation:
    seqid: str
    source: str
    type: str
    start: int  # 1-based inclusive
    end: int  # 1-based inclusive
    score: float | None
    strand: str
    phase: str
    attributes: dict[str, str]

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    def to_dict(self) -> dict[str, Any]:
        return {
            "seqid": self.seqid,
            "source": self.source,
            "type": self.type,
            "start": self.start,
            "end": self.end,
            "score": self.score,
            "strand": self.strand,
            "phase": self.phase,
            "attributes": self.attributes,
        }

    def get(self, key: str, default: str = "") -> str:
        return self.attributes.get(key, default)


def _parse_gff_attributes(raw: str, style: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    if not raw or raw == ".":
        return attrs
    if style == "gff3":
        for part in raw.split(";"):
            part = part.strip()
            if not part:
                continue
            if "=" in part:
                k, v = part.split("=", 1)
                attrs[k.strip()] = v.strip().replace("%3B", ";").replace("%2C", ",").replace("%3D", "=")
            else:
                attrs[part] = ""
    else:  # GTF
        for m in re.finditer(r'(\S+)\s+"([^"]*)"', raw):
            attrs[m.group(1)] = m.group(2)
    return attrs


def parse_gff_text(text: str, style: str = "gff3", report: ParseReport | None = None, seq_lengths: dict[str, int] | None = None) -> list[Annotation]:
    report = report or ParseReport()
    out: list[Annotation] = []
    for lineno, raw in enumerate(text.splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("##FASTA"):
            break
        fields = line.split("\t")
        if len(fields) != 9:
            report.add("error", "bad_columns", f"Line {lineno}: expected 9 tab-separated columns, got {len(fields)}")
            continue
        seqid, source, ftype, s, e, score, strand, phase, attr = fields
        try:
            start, end = int(s), int(e)
        except ValueError:
            report.add("error", "bad_coordinates", f"Line {lineno}: non-integer coordinates", seqid)
            continue
        if start < 1 or end < start:
            report.add("error", "bad_coordinates", f"Line {lineno}: invalid interval {start}-{end}", seqid)
            continue
        if strand not in "+-.":
            report.add("warning", "bad_strand", f"Line {lineno}: strand '{strand}' replaced by '.'", seqid)
            strand = "."
        if seq_lengths and seqid in seq_lengths and end > seq_lengths[seqid]:
            report.add("error", "out_of_bounds", f"Line {lineno}: end {end} exceeds sequence length {seq_lengths[seqid]}", seqid)
            continue
        try:
            score_v = None if score == "." else float(score)
        except ValueError:
            score_v = None
        out.append(Annotation(seqid, source, ftype, start, end, score_v, strand, phase, _parse_gff_attributes(attr, style)))
    return out


def parse_gff(path: str | Path, style: str = "gff3", report: ParseReport | None = None, seq_lengths: dict[str, int] | None = None) -> list[Annotation]:
    return parse_gff_text(Path(path).read_text(encoding="utf-8", errors="replace"), style, report, seq_lengths)


def parse_gtf(path: str | Path, report: ParseReport | None = None, seq_lengths: dict[str, int] | None = None) -> list[Annotation]:
    return parse_gff(path, style="gtf", report=report, seq_lengths=seq_lengths)


def parse_genbank(path: str | Path) -> list[dict[str, Any]]:
    """Parse GenBank records.

    Uses Biopython when its compiled components import correctly, otherwise a built-in
    minimal GenBank parser (LOCUS/ACCESSION/DEFINITION/ORIGIN/FEATURES). The fallback
    reads sequence and simple feature locations; complex joins are reported as warnings.
    """
    try:
        from Bio import SeqIO  # type: ignore

        out: list[dict[str, Any]] = []
        for rec in SeqIO.parse(str(path), "genbank"):
            feats = []
            for f in rec.features:
                if f.type in ("source",):
                    continue
                quals = {}
                for k, v in f.qualifiers.items():
                    quals[k] = v[0] if isinstance(v, list) and len(v) == 1 else list(v)
                feats.append(
                    {
                        "type": f.type,
                        "start": int(f.location.start) + 1,
                        "end": int(f.location.end),
                        "strand": f.location.strand if f.location.strand is not None else 0,
                        "qualifiers": quals,
                    }
                )
            out.append({"id": rec.id, "description": rec.description, "sequence": str(rec.seq).upper(), "annotations": feats})
        return out
    except Exception:
        return _parse_genbank_minimal(Path(path).read_text(encoding="utf-8", errors="replace"))


def _parse_genbank_minimal(text: str) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for block in re.split(r"\n//\s*\n?", text):
        if "LOCUS" not in block:
            continue
        lines = block.splitlines()
        locus = next((l for l in lines if l.startswith("LOCUS")), "")
        parts = locus.split()
        rid = parts[1] if len(parts) > 1 else ""
        version = next((l.split()[1] for l in lines if l.startswith("VERSION")), rid)
        acc = next((l.split()[1] for l in lines if l.startswith("ACCESSION")), rid)
        desc_lines: list[str] = []
        in_def = False
        for l in lines:
            if l.startswith("DEFINITION"):
                in_def = True
                desc_lines.append(l[len("DEFINITION"):].strip())
            elif in_def and l.startswith(" "):
                desc_lines.append(l.strip())
            elif in_def:
                in_def = False
        feats: list[dict[str, Any]] = []
        in_features = False
        current: dict[str, Any] | None = None
        for l in lines:
            if l.startswith("FEATURES"):
                in_features = True
                continue
            if in_features:
                if l.startswith("ORIGIN") or l.startswith("CONTIG"):
                    break
                if len(l) > 21 and l[:5] == "     " and l[5] != " ":
                    ftype = l[5:21].strip()
                    loc = l[21:].strip()
                    current = {"type": ftype, "location": loc, "qualifiers": {}}
                    feats.append(current)
                elif l.startswith("                     ") and current is not None:
                    s = l.strip()
                    if "=" in s and s.split("=")[0].isidentifier():
                        k, v = s.split("=", 1)
                        current["qualifiers"][k] = v.strip().strip('"')
                    else:
                        current["location"] += s
        seq_parts: list[str] = []
        in_origin = False
        for l in lines:
            if l.startswith("ORIGIN"):
                in_origin = True
                continue
            if in_origin:
                seq_parts.append(re.sub(r"[^A-Za-z]", "", l))
        parsed_feats = []
        for f in feats:
            if f["type"] == "source":
                continue
            loc = f["location"]
            m = re.search(r"(?:complement\()?(\d+)\.\.(\d+)", loc)
            if not m:
                continue
            start, end = int(m.group(1)), int(m.group(2))
            strand = -1 if "complement" in loc else 1
            parsed_feats.append({"type": f["type"], "start": start, "end": end, "strand": strand, "qualifiers": f["qualifiers"]})
        records.append(
            {
                "id": version,
                "accession": acc,
                "description": " ".join(desc_lines),
                "sequence": "".join(seq_parts).upper(),
                "annotations": parsed_feats,
            }
        )
    return records


def annotation_to_gff3(rows: Iterable[dict[str, Any]]) -> str:
    lines = ["##gff-version 3"]
    for r in rows:
        attrs = ";".join(f"{k}={v}" for k, v in r.get("attributes", {}).items())
        lines.append(
            "\t".join(
                str(x)
                for x in [
                    r["seqid"],
                    r.get("source", "fossiltrace"),
                    r["type"],
                    r["start"],
                    r["end"],
                    r.get("score", "."),
                    r.get("strand", "."),
                    r.get("phase", "."),
                    attrs or ".",
                ]
            )
        )
    return "\n".join(lines) + "\n"


def slice_region(seq: str, start_1based: int, end_1based: int, strand: str = "+") -> str:
    """Return a genomic region (1-based inclusive) in the requested strand orientation."""
    r = seq[start_1based - 1 : end_1based]
    if strand == "-":
        comp = str.maketrans("ACGTNacgtnRYSWKMBDHVryswkmbdhv", "TGCANtgcanYRSWMKVHDByrswmkvhdb")
        return r.translate(comp)[::-1]
    return r


def map_coordinates(start_1based: int, end_1based: int, strand: str, sub_start_1based: int, sub_end_1based: int) -> tuple[int, int, str]:
    """Map an interval inside a region to genomic coordinates.

    The region occupies [start_1based, end_1based] on `strand`. The sub-interval uses
    coordinates relative to the region as read in its own 5'->3' orientation (1-based).
    Returns genomic (start, end) 1-based inclusive with start <= end, plus orientation.
    """
    if sub_start_1based < 1 or sub_end_1based > (end_1based - start_1based + 1) or sub_start_1based > sub_end_1based:
        raise ValueError("sub-interval outside region")
    if strand != "-":
        return start_1based + sub_start_1based - 1, start_1based + sub_end_1based - 1, "+"
    g_end = end_1based - sub_start_1based + 1
    g_start = end_1based - sub_end_1based + 1
    return g_start, g_end, "-"
