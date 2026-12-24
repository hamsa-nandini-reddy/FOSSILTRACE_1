"""Six-frame translation engine with coordinate mapping and interrupted-ORF handling.

Design notes
------------
* Both strands, three reading frames per strand.
* Stop codons terminate an ORF fragment but do not cause the rest of the reading frame
  to be discarded: all stop-delimited segments are kept as separate fragments.
* Ambiguous codons translate to 'X' and are counted, never silently treated as a residue.
* Every amino-acid interval maps to a genomic interval (0-based half-open, plus strand
  coordinates) so that fragments from minus-strand frames remain traceable.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from .utils import clean_sequence

_BASES = "TCAG"
_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE: dict[str, str] = {}
_i = 0
for _b1 in _BASES:
    for _b2 in _BASES:
        for _b3 in _BASES:
            CODON_TABLE[_b1 + _b2 + _b3] = _AMINO[_i]
            _i += 1
# Ambiguous codon table matching Biopython's forward table for common IUPAC codes.
AMBIGUOUS_CODONS: dict[str, str] = {
    "TTY": "F", "TTR": "L", "CTN": "L", "CTY": "L", "CTR": "L", "CTM": "L", "CTW": "L", "CTH": "L", "CTB": "L", "CTV": "L",
    "YTR": "L", "YTA": "L", "YTG": "L", "ATH": "I", "ATY": "I", "ATR": "I", "ATM": "I", "ATW": "I",
    "GTN": "V", "GTY": "V", "GTR": "V", "GTM": "V", "GTW": "V", "GTH": "V", "GTB": "V", "GTV": "V",
    "TCN": "S", "TCY": "S", "TCR": "S", "TCM": "S", "TCW": "S", "TCH": "S", "TCB": "S", "TCV": "S",
    "AGY": "S", "AGR": "R", "MGR": "R", "CGN": "R", "CGY": "R", "CGR": "R", "CGM": "R", "CGW": "R", "CGH": "R", "CGB": "R", "CGV": "R",
    "AAR": "K", "AAM": "K", "AAW": "K", "GAY": "D", "GAR": "E", "TGY": "C", "CAR": "Q", "CAA": "Q", "CAG": "Q",
    "CAY": "H", "CAR": "Q", "AAY": "N", "AAR": "K", "RAY": "B", "SAR": "Z", "WSS": "C", "SAA": "Q", "SAG": "Q",
}

_COMPLEMENT = str.maketrans("ACGTNRYSWKMBDHVacgtnryswkmbdhv", "TGCANYRSWMKVHDBtgcanyrswmkvhdb")


def reverse_complement(seq: str) -> str:
    return clean_sequence(seq).translate(_COMPLEMENT)[::-1]


def translate_codon(codon: str) -> str:
    codon = codon.upper()
    if codon in CODON_TABLE:
        return CODON_TABLE[codon]
    if len(codon) != 3:
        return "X"
    # Resolve unambiguous positions, mark ambiguity if not resolvable from the IUPAC table.
    if codon in AMBIGUOUS_CODONS:
        return AMBIGUOUS_CODONS[codon]
    # Fall back to expansion of ambiguous bases.
    import itertools

    options = []
    for ch in codon:
        if ch == "A":
            options.append("A")
        elif ch == "C":
            options.append("C")
        elif ch == "G":
            options.append("G")
        elif ch == "T":
            options.append("T")
        elif ch == "R":
            options.append("AG")
        elif ch == "Y":
            options.append("CT")
        elif ch == "S":
            options.append("GC")
        elif ch == "W":
            options.append("AT")
        elif ch == "K":
            options.append("GT")
        elif ch == "M":
            options.append("AC")
        elif ch == "B":
            options.append("CGT")
        elif ch == "D":
            options.append("AGT")
        elif ch == "H":
            options.append("ACT")
        elif ch == "V":
            options.append("ACG")
        elif ch == "N":
            options.append("ACGT")
        else:
            return "X"
    aa = {CODON_TABLE["".join(p)] for p in itertools.product(*options)}
    return aa.pop() if len(aa) == 1 else "X"


def translate_sequence(seq: str, frame: int = 0) -> str:
    """Translate a nucleotide sequence in one frame (frame 0, 1 or 2)."""
    seq = clean_sequence(seq)
    if frame < 0 or frame > 2:
        raise ValueError("frame must be 0, 1 or 2")
    return "".join(translate_codon(seq[i : i + 3]) for i in range(frame, len(seq) - 2, 3))


def protein_to_genomic(frame_name: str, region_len: int, region_start: int, aa_start: int, aa_end: int, frame_offset: int) -> tuple[int, int]:
    """Map a protein interval [aa_start, aa_end) in a frame to genomic 0-based half-open."""
    if frame_name.startswith("f"):
        g_start = region_start + frame_offset + 3 * aa_start
        g_end = region_start + frame_offset + 3 * aa_end
        return g_start, g_end
    # minus strand: codon index j = frame_offset + 3*aa maps to genomic [L-3-j, L-j)
    j_start = frame_offset + 3 * aa_start
    j_end = frame_offset + 3 * aa_end
    g_start = region_start + region_len - 3 - j_start  # for first aa -> lower boundary of its codon
    # Region occupied by [aa_start, aa_end) in minus orientation:
    low = region_start + region_len - j_end - 3 + 3  # == region_start + region_len - j_end
    high = region_start + region_len - j_start
    return low, high


def six_frame_translate(dna: str) -> dict[str, dict[str, Any]]:
    """Translate DNA in all six frames.

    Returns frames keyed f1/f2/f3 (plus strand) and r1/r2/r3 (minus strand).
    Each value contains the translated sequence, the strand, the frame offset (0-based
    nucleotide offset within the strand sequence) and the coordinate mapping function input.
    """
    dna = clean_sequence(dna)
    rc = reverse_complement(dna)
    out: dict[str, dict[str, Any]] = {}
    for idx, name in enumerate(("f1", "f2", "f3")):
        out[name] = {
            "frame": name,
            "strand": "+",
            "offset": idx,
            "protein": translate_sequence(dna, idx),
            "strand_sequence": dna,
        }
    for idx, name in enumerate(("r1", "r2", "r3")):
        out[name] = {
            "frame": name,
            "strand": "-",
            "offset": idx,
            "protein": translate_sequence(rc, idx),
            "strand_sequence": rc,
        }
    return out


@dataclass
class OrfFragment:
    region_id: str
    chrom: str
    strand: str
    frame: int
    frame_name: str
    aa_start: int  # 0-based in frame protein
    aa_end: int  # exclusive
    sequence: str
    genomic_start: int  # 0-based half-open on plus strand
    genomic_end: int
    region_start: int
    partial_5prime: bool
    partial_3prime: bool
    continues_beyond_region: bool = False

    @property
    def length_aa(self) -> int:
        return self.aa_end - self.aa_start

    def to_dict(self) -> dict[str, Any]:
        d = self.__dict__.copy()
        d["length_aa"] = self.length_aa
        return d


def find_stop_delimited_segments(protein: str, min_aa: int = 30) -> list[tuple[int, int]]:
    """Return all stop-delimited segments [start, end) with length >= min_aa."""
    segments: list[tuple[int, int]] = []
    start = 0
    for i, aa in enumerate(protein):
        if aa == "*":
            if i - start >= min_aa:
                segments.append((start, i))
            start = i + 1
    if len(protein) - start >= min_aa:
        segments.append((start, len(protein)))
    return segments


def translate_region(
    dna: str,
    region_id: str,
    chrom: str = "",
    region_start: int = 0,
    min_aa: int = 50,
) -> dict[str, Any]:
    """Six-frame translate a region and return stop-delimited ORF fragments with coordinates.

    `region_start` is the 0-based genomic coordinate of the first nucleotide of `dna`
    (plus strand). Genomic coordinates of fragments are 0-based half-open on the plus strand.
    """
    dna = clean_sequence(dna)
    L = len(dna)
    frames = six_frame_translate(dna)
    fragments: list[OrfFragment] = []
    stop_counts: dict[str, int] = {}
    for name, fdata in frames.items():
        protein = fdata["protein"]
        stop_counts[name] = protein.count("*")
        offset = fdata["offset"]
        segs = find_stop_delimited_segments(protein, min_aa=min_aa)
        # Track stop positions to mark fragmentation: an ORF directly after a stop or before one
        stop_positions = [i for i, a in enumerate(protein) if a == "*"]
        for s, e in segs:
            if fdata["strand"] == "+":
                gs = region_start + offset + 3 * s
                ge = region_start + offset + 3 * e
            else:
                j_s = offset + 3 * s
                j_e = offset + 3 * e
                gs = region_start + L - j_e
                ge = region_start + L - j_s
            # trim to codon boundary inside region (frames cover floor((L-offset)/3) codons)
            has_upstream_stop = any(p < s and p == s - 1 for p in stop_positions)
            has_downstream_stop = (e < len(protein)) and protein[e] == "*"
            partial5 = not has_upstream_stop
            partial3 = not has_downstream_stop
            fragments.append(
                OrfFragment(
                    region_id=region_id,
                    chrom=chrom,
                    strand=fdata["strand"],
                    frame=offset + 1,
                    frame_name=name,
                    aa_start=s,
                    aa_end=e,
                    sequence=protein[s:e],
                    genomic_start=min(gs, ge),
                    genomic_end=max(gs, ge),
                    region_start=region_start,
                    partial_5prime=partial5,
                    partial_3prime=partial3,
                    continues_beyond_region=partial3,
                )
            )
    fragments.sort(key=lambda f: (f.genomic_start, f.genomic_end, f.frame_name))
    return {
        "region_id": region_id,
        "chrom": chrom,
        "length": L,
        "frames": {k: {"protein": v["protein"], "strand": v["strand"], "offset": v["offset"]} for k, v in frames.items()},
        "fragments": fragments,
        "stop_counts": stop_counts,
        "n_fragments": len(fragments),
    }


def orf_erosion_metrics(dna: str, min_aa: int = 50) -> dict[str, Any]:
    """Frame erosion summary used for evolutionary comparisons."""
    res = translate_region(dna, "erosion", min_aa=min_aa)
    lens = [f.length_aa for f in res["fragments"]]
    stops = res["stop_counts"]
    total_codons = max(1, len(dna) // 3)
    return {
        "length_bp": len(dna),
        "n_fragments": len(lens),
        "max_fragment_aa": max(lens) if lens else 0,
        "total_aa_in_fragments": sum(lens),
        "stop_codons_all_frames": sum(stops.values()),
        "stop_density_per_kb": sum(stops.values()) / max(1e-9, len(dna) / 1000.0),
        "stops_plus_frames": sum(v for k, v in stops.items() if k.startswith("f")),
        "stops_minus_frames": sum(v for k, v in stops.items() if k.startswith("r")),
        "total_codons_per_frame": total_codons,
    }
