"""Recompute the exploratory phylogenetic analysis for the bundled built-in results.

Reads results/builtin/fragments.fasta, fragments.csv and hmm_hits.csv, selects the
strongest fragments per profile family exactly as the built-in pipeline does
(profile bits >= 30, length >= 60 aa, max 2 per species, max 12 sequences),
builds centre-star MSA + Neighbor-Joining trees with bootstrap support using the
current gap-inclusive identity/p-distance definitions, updates phylogeny.json,
figures and summary.json, and regenerates the scientific report.

Usage: python scripts/recompute_phylogeny.py
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import pandas as pd

from fossiltrace.config import Config
from fossiltrace.genome import parse_fasta
from fossiltrace.phylogeny import draw_tree, run_phylogeny
from fossiltrace.reporting import generate_report, load_verified_references
from fossiltrace.pipeline import load_results
from fossiltrace.utils import read_json, write_json

FAMILIES = ("RVT_1", "RVT_2", "rve")


def main() -> int:
    cfg = Config()
    out = cfg.results_dir
    hmm = pd.read_csv(out / "hmm_hits.csv")
    frags = pd.read_csv(out / "fragments.csv")
    seqs_all = {r.id: r.sequence for r in parse_fasta(out / "fragments.fasta")}
    best = {row["query_id"]: row for _, row in hmm.iterrows()}
    frag_meta = {row["fragment_id"]: row for _, row in frags.iterrows()}
    phylogeny = {}
    for fam in FAMILIES:
        pool = []
        for fid, h in best.items():
            meta = frag_meta.get(fid)
            if meta is None or h.get("profile_key") != fam:
                continue
            if float(h.get("score_bits", 0)) >= 30.0 and int(meta["length_aa"]) >= 60 and fid in seqs_all:
                pool.append((float(h["score_bits"]), fid))
        pool.sort(reverse=True)
        per_species: dict[str, int] = {}
        seqs: dict[str, str] = {}
        for bits, fid in pool:
            meta = frag_meta[fid]
            sp = str(meta.get("species") or "unknown")
            if per_species.get(sp, 0) >= 2:
                continue
            per_species[sp] = per_species.get(sp, 0) + 1
            seqs[f"{sp}:{fid.split('__')[-1]}:{len(seqs) + 1}"] = seqs_all[fid]
            if len(seqs) >= 12:
                break
        phy = run_phylogeny(seqs, n_boot=100, seed=cfg.random_seed + len(fam))
        if phy.get("status") == "ok":
            phy["figure_png"] = f"figures/tree_{fam}.png"
            phy["figure_svg"] = f"figures/tree_{fam}.svg"
            draw_tree(phy["tree"], str(out / phy["figure_png"]), str(out / phy["figure_svg"]), title=f"{fam}: exploratory NJ tree (bootstrap {phy['bootstrap_replicates']})")
        phy["family"] = fam
        phy["n_used"] = len(seqs)
        phylogeny[fam] = phy
        print(fam, phy["status"], "n_used=", len(seqs), "identity=", round(phy.get("mean_pairwise_identity", 0), 1), "cols=", phy.get("alignment_columns"), "newick=", (phy.get("newick") or "")[:120])
    write_json(out / "phylogeny.json", phylogeny)
    summary = read_json(out / "summary.json", {}) or {}
    summary["phylogeny_status"] = {k: v.get("status") for k, v in phylogeny.items()}
    summary["metric_definitions"] = {"path": "gap-inclusive p-distance (differing or gapped columns / alignment columns); mean pairwise identity is gap-inclusive"}
    write_json(out / "summary.json", summary)
    # refresh the mirror copy of summary.json
    (out / "manifest.json")
    results = load_results(out)
    figs = sorted((out / "figures").glob("*.png"))
    rep = generate_report(results, cfg.reports_dir / "builtin", references=load_verified_references(cfg), title="FOSSILTRACE Scientific Report — Built-in Biological Investigation", figure_paths=figs)
    print("Report regenerated:", rep)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
