"""Evolutionary comparison: presence/absence matrices, ORF erosion, domain retention."""
from __future__ import annotations

from typing import Any

import numpy as np

from .translate import orf_erosion_metrics, six_frame_translate


def window_erosion(sequence: str, min_aa: int = 50) -> dict[str, Any]:
    """Summary of coding-potential erosion in six frames for one genomic window."""
    m = orf_erosion_metrics(sequence, min_aa=min_aa)
    # Also compute stop density in the three plus and three minus frames per kb.
    m["length_kb"] = round(len(sequence) / 1000.0, 2)
    m["longest_orf_fraction_of_window"] = round((m["max_fragment_aa"] * 3) / max(1, len(sequence)), 4)
    return m


def build_evolution_tables(
    ortholog_rows: list[dict[str, Any]],
    region_sequences: dict[str, str],
    profile_hits: list[dict[str, Any]],
    profile_positive_bits: float = 15.0,
    min_aa: int = 50,
) -> dict[str, Any]:
    """Assemble comparative tables from real ortholog windows and profile hits.

    region_sequences: region_id -> DNA sequence for every ok window.
    profile_hits: rows with region_id, profile_key, score_bits (best hit per fragment).
    """
    families = sorted({h["profile_key"] for h in profile_hits if h.get("profile_key")})
    # map region_id -> set of profile families with a hit above threshold
    fam_by_region: dict[str, set[str]] = {}
    best_bits_by_region: dict[str, float] = {}
    for h in profile_hits:
        rid = h.get("region_id", "")
        if not rid:
            continue
        key = h.get("profile_key", "")
        bits = float(h.get("score_bits", 0.0) or 0.0)
        if key and bits >= profile_positive_bits:
            fam_by_region.setdefault(rid, set()).add(key)
        best_bits_by_region[rid] = max(best_bits_by_region.get(rid, 0.0), bits)

    windows: list[dict[str, Any]] = []
    for row in ortholog_rows:
        rid = row.get("region_id", "")
        seq = region_sequences.get(rid, "")
        status = row.get("status", "")
        rec = {
            "locus_id": row.get("locus_id", ""),
            "species": row.get("species", ""),
            "label": row.get("label", ""),
            "clade": row.get("clade", ""),
            "status": status,
            "chrom": row.get("chrom", ""),
            "window_start_1based": row.get("window_start_1based", ""),
            "window_end_1based": row.get("window_end_1based", ""),
            "length_bp": len(seq) if seq else 0,
            "gc_content": "",
            "n_fraction": "",
        }
        if seq:
            from .genome import validate_nucleotide

            v = validate_nucleotide(seq)
            rec["gc_content"] = round(v["gc_content"], 4)
            rec["n_fraction"] = round(v["n_fraction"], 4)
            rec.update({f"erosion_{k}": v for k, v in window_erosion(seq, min_aa=min_aa).items()})
        rec["profiles_detected"] = sorted(fam_by_region.get(rid, set()))
        rec["best_profile_bits"] = round(best_bits_by_region.get(rid, 0.0), 2)
        windows.append(rec)

    # presence/absence matrix: rows = (locus, species), columns = profile family
    presence: list[dict[str, Any]] = []
    ok_species_by_locus: dict[str, list[str]] = {}
    for w in windows:
        row = {"locus_id": w["locus_id"], "species": w["species"], "status": w["status"]}
        for fam in families:
            row[fam] = int(w["status"].startswith("ok") and fam in (w.get("profiles_detected") or []))
        presence.append(row)
        if w["status"].startswith("ok"):
            ok_species_by_locus.setdefault(w["locus_id"], []).append(w["species"])

    # summary per family: number of loci with presence in >=1 non-human species
    family_summary: list[dict[str, Any]] = []
    for fam in families:
        hits = [p for p in presence if p.get(fam)]
        nonhuman = [p for p in hits if p["species"] != "homo_sapiens"]
        loci_hit = sorted({p["locus_id"] for p in hits})
        family_summary.append(
            {
                "profile_key": fam,
                "windows_with_hit": len(hits),
                "nonhuman_windows_with_hit": len(nonhuman),
                "loci_with_hit": loci_hit,
                "species_with_hit": sorted({p["species"] for p in hits}),
            }
        )

    # ORF erosion summary by locus
    erosion_by_locus: dict[str, list[dict[str, Any]]] = {}
    for w in windows:
        if not w["status"].startswith("ok"):
            continue
        erosion_by_locus.setdefault(w["locus_id"], []).append(
            {
                "species": w["species"],
                "length_bp": w["length_bp"],
                "stop_density_per_kb": w.get("erosion_stop_density_per_kb", 0.0),
                "max_fragment_aa": w.get("erosion_max_fragment_aa", 0),
                "n_fragments": w.get("erosion_n_fragments", 0),
            }
        )
    return {
        "families": families,
        "windows": windows,
        "presence_absence": presence,
        "family_summary": family_summary,
        "erosion_by_locus": erosion_by_locus,
        "ok_species_by_locus": ok_species_by_locus,
        "thresholds": {"profile_positive_bits": profile_positive_bits, "min_aa": min_aa},
        "interpretation_notes": [
            "Presence/absence is based on a profile-HMM score threshold in gene-anchored orthologous windows; it is not proof of element orthology at base-pair level.",
            "Failure to detect a profile is not proof of biological absence; divergence below the detection limit and incomplete assemblies can both cause absence.",
            "A shared hit in two species does not by itself indicate horizontal transfer or a shared integration event; phylogenetic and synteny evidence would be needed.",
            "No insertion ages are inferred from sequence divergence.",
        ],
    }
