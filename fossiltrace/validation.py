"""Validation of uploaded biological datasets.

Invalid data is never silently discarded: every issue is returned with a clear message
and the caller must show it to the user.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

from .genome import ParseReport, detect_sequence_type, parse_fasta_text, parse_gff_text, validate_nucleotide, validate_protein
from .utils import clean_sequence

SUPPORTED_EXTENSIONS = {
    ".fasta": "fasta", ".fa": "fasta", ".fna": "fasta", ".faa": "fasta", ".fas": "fasta",
    ".gff": "gff3", ".gff3": "gff3", ".gtf": "gtf", ".gb": "genbank", ".gbk": "genbank", ".genbank": "genbank",
    ".csv": "csv", ".tsv": "tsv", ".txt": "text",
}
ERV_KEYWORDS = ("erv", "ltr", "retrotransposon", "endogenous", "herv", "gypsy", "copia", "line-1", "l1", "transposable", "repeat")


def detect_format(filename: str, content: bytes | None = None) -> str:
    suffix = Path(filename).suffix.lower()
    fmt = SUPPORTED_EXTENSIONS.get(suffix)
    if fmt:
        return fmt
    if content:
        head = content[:200].decode("utf-8", errors="replace").lstrip()
        if head.startswith(">"):
            return "fasta"
        if head.startswith("LOCUS"):
            return "genbank"
        if head.startswith("##gff-version"):
            return "gff3"
    return "unknown"


def validate_uploaded_fasta(name: str, raw_bytes: bytes, kind: str = "auto", max_mb: int = 60) -> dict[str, Any]:
    """Validate a FASTA upload of DNA or protein sequences.

    kind: "dna", "protein" or "auto".
    Returns records, sequence type, issues and summary. Errors block the analysis.
    """
    result: dict[str, Any] = {"name": name, "kind": kind, "records": [], "issues": [], "errors": [], "warnings": [], "ok": False, "summary": {}}
    size_mb = len(raw_bytes) / (1024 * 1024)
    if size_mb > max_mb:
        result["errors"].append(f"File is {size_mb:.1f} MB, above the {max_mb} MB upload limit.")
        result["issues"].append({"level": "error", "code": "too_large", "message": result["errors"][-1]})
        return result
    if not raw_bytes or not raw_bytes.strip():
        result["errors"].append("The uploaded FASTA file is empty.")
        result["issues"].append({"level": "error", "code": "empty_file", "message": "Empty file"})
        return result
    text = raw_bytes.decode("utf-8", errors="replace")
    report = ParseReport()
    try:
        records = parse_fasta_text(text, report)
    except Exception as exc:  # noqa: BLE001
        result["errors"].append(f"FASTA parsing failed: {exc}")
        return result
    for issue in report.issues:
        result["issues"].append({"level": issue.level, "code": issue.code, "message": issue.message, "record": issue.record})
        (result["errors"] if issue.level == "error" else result["warnings"]).append(issue.message)
    if not records:
        if not result["errors"]:
            result["errors"].append("No sequences were found in the FASTA file.")
        return result
    bad: list[str] = []
    total_len = 0
    n_ambig = 0
    for rec in records:
        seq = clean_sequence(rec.sequence)
        stype = detect_sequence_type(seq)
        if len(seq) > 20_000_000:
            bad.append(f"Sequence '{rec.id}' is longer than 20,000,000 residues and cannot be processed interactively.")
            continue
        if kind == "dna":
            v = validate_nucleotide(seq)
            if not v["valid"]:
                bad.append(f"Sequence '{rec.id}' has non-DNA characters: {v['invalid_characters'][:10]}")
                continue
            n_ambig += v["ambiguous_bases"]
        elif kind == "protein":
            v = validate_protein(seq)
            if not v["valid"]:
                bad.append(f"Sequence '{rec.id}' has non-protein characters: {v['invalid_characters'][:10]}")
                continue
            n_ambig += int(v["ambiguous_fraction"] * v["length"])
        else:
            if stype not in ("dna", "protein"):
                bad.append(f"Sequence '{rec.id}' has characters that are neither DNA nor protein: {''.join(sorted(set(seq) - set('ACGTNRYSWKMBDHVACDEFGHIKLMNPQRSTVWYXBZUO*J')))[:10]}")
                continue
        total_len += len(seq)
        result["records"].append({"id": rec.id, "description": rec.description, "sequence": seq, "detected_type": stype, "length": len(seq)})
    for b in bad:
        result["errors"].append(b)
        result["issues"].append({"level": "error", "code": "invalid_sequence", "message": b})
    detected = sorted({r["detected_type"] for r in result["records"]})
    result["detected_type"] = detected[0] if len(detected) == 1 else ("mixed" if detected else "none")
    result["summary"] = {"n_records": len(result["records"]), "total_length": total_len, "ambiguous_characters": n_ambig, "detected_types": detected}
    if not result["records"]:
        if not result["errors"]:
            result["errors"].append("No valid sequences remained after validation.")
        return result
    if len(detected) > 1:
        result["warnings"].append("Mixed DNA and protein sequences detected; specify the input type explicitly.")
        result["issues"].append({"level": "warning", "code": "mixed_types", "message": "Mixed DNA and protein sequences"})
    result["ok"] = not result["errors"]
    return result


def validate_uploaded_annotation(name: str, raw_bytes: bytes, fmt: str, seq_lengths: dict[str, int] | None = None) -> dict[str, Any]:
    result: dict[str, Any] = {"name": name, "format": fmt, "annotations": [], "issues": [], "errors": [], "warnings": [], "ok": False}
    if not raw_bytes or not raw_bytes.strip():
        result["errors"].append("The annotation file is empty.")
        return result
    text = raw_bytes.decode("utf-8", errors="replace")
    if fmt == "genbank":
        from .genome import parse_genbank

        try:
            tmp = Path(name).with_suffix(".gb")
            import tempfile

            with tempfile.NamedTemporaryFile("w", suffix=".gb", delete=False, encoding="utf-8") as fh:
                fh.write(text)
                tmp_path = Path(fh.name)
            try:
                recs = parse_genbank(tmp_path)
            finally:
                tmp_path.unlink(missing_ok=True)
            anns = []
            for r in recs:
                for a in r.get("annotations", []):
                    anns.append({"seqid": r["id"], "source": "genbank", "type": a["type"], "start": a["start"], "end": a["end"], "strand": "+" if a["strand"] >= 0 else "-", "attributes": a.get("qualifiers", {})})
            result["annotations"] = anns
            result["ok"] = True
            if not anns:
                result["warnings"].append("No features with numeric coordinates were found.")
            return result
        except Exception as exc:  # noqa: BLE001
            result["errors"].append(f"GenBank parsing failed: {exc}")
            return result
    style = "gtf" if fmt == "gtf" else "gff3"
    report = ParseReport()
    anns = parse_gff_text(text, style=style, report=report, seq_lengths=seq_lengths)
    for issue in report.issues:
        result["issues"].append({"level": issue.level, "code": issue.code, "message": issue.message, "record": issue.record})
        (result["errors"] if issue.level == "error" else result["warnings"]).append(issue.message)
    result["annotations"] = [a.to_dict() for a in anns]
    if not anns and not result["errors"]:
        result["warnings"].append("No annotation features were parsed. Check that the file is GFF3 or GTF.")
    result["ok"] = not result["errors"] and bool(anns)
    return result


def validate_metadata_rows(name: str, raw_bytes: bytes, fmt: str) -> dict[str, Any]:
    """Validate a CSV/TSV metadata or label table."""
    import csv
    import io

    result: dict[str, Any] = {"name": name, "rows": [], "columns": [], "errors": [], "warnings": [], "ok": False}
    if not raw_bytes or not raw_bytes.strip():
        result["errors"].append("The metadata file is empty.")
        return result
    text = raw_bytes.decode("utf-8", errors="replace")
    delim = "\t" if fmt == "tsv" else ","
    try:
        reader = csv.DictReader(io.StringIO(text), delimiter=delim)
        rows = list(reader)
        result["columns"] = list(reader.fieldnames or [])
    except Exception as exc:  # noqa: BLE001
        result["errors"].append(f"Table parsing failed: {exc}")
        return result
    if not rows:
        result["errors"].append("The table has a header but no data rows.")
        return result
    if not result["columns"] or any(not c for c in result["columns"]):
        result["warnings"].append("Some column names are empty.")
    result["rows"] = rows
    result["ok"] = True
    return result


def is_erv_annotation(ann: dict[str, Any]) -> bool:
    blob = " ".join(
        str(x)
        for x in [
            ann.get("type", ""),
            ann.get("source", ""),
            " ".join(str(v) for v in (ann.get("attributes") or {}).values()),
        ]
    ).lower()
    return any(k in blob for k in ERV_KEYWORDS)


def annotate_fragment_context(fragments: list[dict[str, Any]], annotations: list[dict[str, Any]]) -> int:
    """Set in_erv_context on fragments overlapping annotated ERV/repeat features. Returns count flagged."""
    flagged = 0
    anns = [a for a in annotations if is_erv_annotation(a)]
    for f in fragments:
        chrom = f.get("chrom", "")
        gs, ge = int(f.get("genomic_start", 0)), int(f.get("genomic_end", 0))
        hit = None
        for a in anns:
            if chrom and a.get("seqid") and str(a["seqid"]) != str(chrom):
                continue
            # annotation coords are 1-based inclusive; fragment coords are 0-based half-open
            a_start0 = int(a["start"]) - 1
            a_end0 = int(a["end"])
            if gs < a_end0 and ge > a_start0:
                hit = a
                break
        if hit is not None:
            f["in_erv_context"] = True
            f["erv_feature"] = f"{hit.get('type', '')}:{','.join(str(v) for v in list((hit.get('attributes') or {}).values())[:3])}"
            flagged += 1
        else:
            f["in_erv_context"] = False
    return flagged
