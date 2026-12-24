"""Exploratory phylogenetic analysis: center-star MSA, distances, Neighbor-Joining, bootstrap.

All trees are explicitly labelled exploratory. A tree is only constructed when enough
homologous sequences pass identity/length thresholds, and the caller must show the
alignment diagnostics together with the tree.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np

from .align import local_align


# ---------------------------------------------------------------- MSA
def center_star_msa(seqs: dict[str, str]) -> dict[str, Any]:
    """Build a center-star multiple alignment from pairwise local alignments."""
    names = list(seqs)
    if len(names) < 2:
        return {"alignment": {k: v for k, v in seqs.items()}, "center": names[0] if names else "", "columns": len(names[0]) if names else 0, "mean_pairwise_identity": 100.0}
    # choose center with highest total alignment score
    totals = {n: 0 for n in names}
    pair_scores: dict[tuple[str, str], float] = {}
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            sc = local_align(seqs[a], seqs[b], traceback=False)["score"]
            pair_scores[(a, b)] = sc
            totals[a] += sc
            totals[b] += sc
    center = max(names, key=lambda n: totals[n])
    cseq = seqs[center]
    L = len(cseq)
    # For each sequence, build columns relative to center positions/slots.
    # slot s in 0..L: insertion characters before center residue s (slot L = after last)
    merged: dict[str, list[str]] = {}
    slot_widths = [0] * (L + 1)
    per_seq_slots: dict[str, list[str]] = {}
    per_seq_center: dict[str, list[str]] = {}
    for n in names:
        if n == center:
            per_seq_slots[n] = [""] * (L + 1)
            per_seq_center[n] = list(cseq)
            continue
        aln = local_align(seqs[n], cseq, traceback=True)
        q = aln["aligned_query"]
        t = aln["aligned_ref"]
        slots = [""] * (L + 1)
        cchars = ["-"] * L
        cpos = aln["r_start"]  # 0-based position in center of first aligned ref residue
        for qc, tc in zip(q, t):
            if tc == "-":
                slots[min(cpos, L)] += qc
            else:
                if 0 <= cpos < L:
                    cchars[cpos] = qc
                cpos += 1
        # residues outside alignment are not represented; count them
        per_seq_slots[n] = slots
        per_seq_center[n] = cchars
        for s in range(L + 1):
            slot_widths[s] = max(slot_widths[s], len(slots[s]))
    # build merged alignment
    for n in names:
        chars: list[str] = []
        slots = per_seq_slots[n]
        cchars = per_seq_center[n]
        for s in range(L):
            ins = slots[s]
            chars.append(ins + "-" * (slot_widths[s] - len(ins)))
            chars.append(cchars[s])
        ins = slots[L]
        chars.append(ins + "-" * (slot_widths[L] - len(ins)))
        merged[n] = chars
    aln_strings = {n: "".join(chars) for n, chars in merged.items()}
    ident = mean_pairwise_identity(aln_strings)
    return {"alignment": aln_strings, "center": center, "columns": len(next(iter(aln_strings.values()))), "mean_pairwise_identity": ident}


def mean_pairwise_identity(aln: dict[str, str]) -> float:
    """Mean gap-inclusive pairwise identity (same residue / all alignment columns).

    Gap columns count as mismatches so that unrelated sequences aligned only over a
    short local segment are not mistaken for highly similar ones.
    """
    names = list(aln)
    vals = []
    total_cols = len(next(iter(aln.values()))) if aln else 0
    if total_cols < 10:
        return 0.0
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = aln[names[i]], aln[names[j]]
            same = 0
            for x, y in zip(a, b):
                if x == y and x != "-":
                    same += 1
            vals.append(same / total_cols)
    return float(100.0 * sum(vals) / len(vals)) if vals else 0.0


def p_distance_matrix(aln: dict[str, str]) -> tuple[list[str], list[list[float]]]:
    """Gap-inclusive p-distance: differing or gapped columns / all alignment columns."""
    names = list(aln)
    n = len(names)
    cols = len(next(iter(aln.values()))) if aln else 0
    D = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            a, b = aln[names[i]], aln[names[j]]
            diff = sum(1 for x, y in zip(a, b) if not (x == y and x != "-"))
            d = diff / cols if cols >= 5 else 1.0
            D[i][j] = D[j][i] = d
    return names, D


# ---------------------------------------------------------------- NJ
def neighbor_joining(names: list[str], D: list[list[float]]) -> dict[str, Any]:
    """Neighbor-Joining. Returns a nested tree: {'name', 'length', 'children'}."""
    n = len(names)
    nodes: dict[str, dict[str, Any]] = {str(i): {"name": nm, "length": 0.0, "children": []} for i, nm in enumerate(names)}
    active = list(range(n))
    dist = {(i, j): D[i][j] for i in active for j in active}
    next_id = n
    while len(active) > 2:
        m = len(active)
        r = {i: sum(dist[(i, j)] for j in active if j != i) for i in active}
        best = None
        for ai in range(m):
            for bj in range(ai + 1, m):
                i, j = active[ai], active[bj]
                q = (m - 2) * dist[(i, j)] - r[i] - r[j]
                if best is None or q < best[0]:
                    best = (q, i, j)
        _, i, j = best
        dij = dist[(i, j)]
        li = 0.5 * dij + (r[i] - r[j]) / (2 * (m - 2))
        lj = dij - li
        li = max(0.0, li)
        lj = max(0.0, lj)
        newnode = {"name": f"internal_{next_id}", "length": 0.0, "children": []}
        ni = nodes[str(i)]
        nj = nodes[str(j)]
        child_i = {**ni}
        child_j = {**nj}
        child_i["length"] = li
        child_j["length"] = lj
        newnode["children"] = [child_i, child_j]
        nodes[str(next_id)] = newnode
        # update distances
        for k in active:
            if k in (i, j):
                continue
            dnew = 0.5 * (dist[(i, k)] + dist[(j, k)] - dij)
            dist[(next_id, k)] = dist[(k, next_id)] = dnew
        active = [a for a in active if a not in (i, j)] + [next_id]
        for a in (i, j):
            for k in list(dist):
                if a in k:
                    dist.pop(k, None)
        next_id += 1
    if len(active) == 2:
        i, j = active
        d = dist[(i, j)]
        root = {
            "name": "root",
            "length": 0.0,
            "children": [
                {**nodes[str(i)], "length": max(0.0, d / 2)},
                {**nodes[str(j)], "length": max(0.0, d / 2)},
            ],
        }
    elif active:
        root = nodes[str(active[0])]
    else:
        root = {"name": "empty", "length": 0.0, "children": []}
    return root


def leaves(tree: dict[str, Any]) -> list[str]:
    if not tree.get("children"):
        return [tree["name"]]
    out: list[str] = []
    for c in tree["children"]:
        out.extend(leaves(c))
    return out


def clades(tree: dict[str, Any]) -> dict[frozenset[str], dict[str, Any]]:
    out: dict[frozenset[str], dict[str, Any]] = {}

    def rec(node: dict[str, Any]) -> frozenset[str]:
        if not node.get("children"):
            s = frozenset([node["name"]])
        else:
            s = frozenset().union(*[rec(c) for c in node["children"]])
            out[s] = node
        return s

    rec(tree)
    return out


def tree_to_newick(tree: dict[str, Any]) -> str:
    def rec(node: dict[str, Any]) -> str:
        length = node.get("length", 0.0)
        if not node.get("children"):
            return f"{node['name']}:{length:.5f}"
        inner = ",".join(rec(c) for c in node["children"])
        support = node.get("support")
        lab = f"{support:.0f}" if support is not None else ""
        return f"({inner}){lab}:{length:.5f}"

    return rec(tree) + ";"


def bootstrap_tree(aln: dict[str, str], n_boot: int = 100, seed: int = 1) -> dict[str, Any]:
    """NJ tree with non-parametric bootstrap support from resampled alignment columns."""
    names, D = p_distance_matrix(aln)
    tree = neighbor_joining(names, D)
    cols = len(next(iter(aln.values())))
    rng = np.random.default_rng(seed)
    ref_clades = clades(tree)
    counts: dict[frozenset[str], int] = {k: 0 for k in ref_clades}
    arrays = {n: np.array(list(aln[n])) for n in names}
    ok = 0
    for _ in range(n_boot):
        idx = rng.integers(0, cols, size=cols)
        boot_aln = {n: "".join(arrays[n][idx]) for n in names}
        _, Db = p_distance_matrix(boot_aln)
        tb = neighbor_joining(names, Db)
        cb = clades(tb)
        ok += 1
        for cl in ref_clades:
            if len(cl) < 2:
                continue
            if cl in cb:
                counts[cl] += 1
    for cl, node in ref_clades.items():
        if len(cl) >= 2:
            node["support"] = 100.0 * counts.get(cl, 0) / max(1, ok)
    return {"tree": tree, "newick": tree_to_newick(tree), "bootstrap_replicates": ok}


def run_phylogeny(
    seqs: dict[str, str],
    min_taxa: int = 4,
    min_mean_identity: float = 25.0,
    min_alignment_columns: int = 60,
    n_boot: int = 100,
    seed: int = 1,
) -> dict[str, Any]:
    """Construct an exploratory tree only if the input supports it."""
    clean = {k: "".join(ch for ch in v.upper().replace("*", "") if ch in "ACDEFGHIKLMNPQRSTVWYXBZ") for k, v in seqs.items()}
    clean = {k: v for k, v in clean.items() if len(v) >= 40}
    result: dict[str, Any] = {"status": "", "n_sequences": len(clean), "warning": "Exploratory analysis; not a substitute for curated multilocus phylogenetics."}
    if len(clean) < min_taxa:
        result["status"] = "insufficient_taxa"
        result["message"] = f"Only {len(clean)} homologous sequences of length >= 40 aa were available (minimum {min_taxa}). No tree was constructed."
        return result
    msa = center_star_msa(clean)
    result.update({"msa": msa["alignment"], "center_sequence": msa["center"], "alignment_columns": msa["columns"], "mean_pairwise_identity": msa["mean_pairwise_identity"]})
    if msa["columns"] < min_alignment_columns or msa["mean_pairwise_identity"] < min_mean_identity:
        result["status"] = "insufficient_similarity"
        result["message"] = f"Mean pairwise identity {msa['mean_pairwise_identity']:.1f}% over {msa['columns']} columns is below the threshold for reliable tree construction (>= {min_mean_identity}% and >= {min_alignment_columns} columns). No tree was constructed."
        return result
    boot = bootstrap_tree(msa["alignment"], n_boot=n_boot, seed=seed)
    names, D = p_distance_matrix(msa["alignment"])
    result.update({"status": "ok", "newick": boot["newick"], "tree": boot["tree"], "bootstrap_replicates": boot["bootstrap_replicates"], "distance_matrix": {"names": names, "values": D}, "distance_method": "gap-inclusive p-distance (differing or gapped columns / all alignment columns)"})
    return result


def draw_tree(tree: dict[str, Any], out_png: str | None = None, out_svg: str | None = None, title: str = "Exploratory Neighbor-Joining tree") -> dict[str, Any]:
    """Draw a rectangular phylogram with matplotlib. Returns leaf positions."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    leaf_names: list[str] = []
    pos_leaf: dict[str, tuple[float, float]] = {}
    segments: list[tuple[float, float, float, float]] = []
    labels: list[tuple[float, float, str]] = []

    def assign(node: dict[str, Any], depth: float) -> float:
        d = depth + node.get("length", 0.0)
        if not node.get("children"):
            y = len(leaf_names)
            leaf_names.append(node["name"])
            pos_leaf[node["name"]] = (d, float(y))
            return float(y)
        ys = [assign(c, d) for c in node["children"]]
        y = sum(ys) / len(ys)
        # vertical connector at depth
        segments.append((d, min(ys), d, max(ys)))
        for c in node["children"]:
            cy = pos_leaf[leaves(c)[0]][1] if not c.get("children") else sum(pos_leaf[l][1] for l in leaves(c)) / len(leaves(c))
            segments.append((d, cy, d + c.get("length", 0.0), cy))
            if len(leaves(c)) >= 2 and c.get("support") is not None:
                labels.append((d + c.get("length", 0.0), cy, f"{c['support']:.0f}"))
        return y

    assign(tree, 0.0)
    fig, ax = plt.subplots(figsize=(8, max(2.5, 0.38 * len(leaf_names) + 1.0)), dpi=150)
    for x1, y1, x2, y2 in segments:
        ax.plot([x1, x2], [y1, y2], color="#7fd1c1", lw=1.2)
    for name, (x, y) in pos_leaf.items():
        ax.text(x + 0.002, y, name, va="center", fontsize=8, color="#e6edf3")
    for x, y, lab in labels:
        ax.text(x, y + 0.18, lab, fontsize=6.5, color="#f2b880", ha="center")
    ax.set_yticks([])
    ax.set_xlabel("p-distance (substitutions per site)", fontsize=8)
    ax.set_title(title, fontsize=9)
    ax.invert_yaxis()
    fig.patch.set_facecolor("#0e141b")
    ax.set_facecolor("#0e141b")
    ax.tick_params(colors="#c9d1d9", labelsize=7)
    for sp in ax.spines.values():
        sp.set_color("#37414d")
    ax.xaxis.label.set_color("#c9d1d9")
    ax.title.set_color("#e6edf3")
    fig.tight_layout()
    out: dict[str, Any] = {"leaf_positions": {k: list(v) for k, v in pos_leaf.items()}}
    if out_png:
        fig.savefig(out_png, facecolor=fig.get_facecolor())
        out["png"] = out_png
    if out_svg:
        fig.savefig(out_svg, facecolor=fig.get_facecolor())
        out["svg"] = out_svg
    plt.close(fig)
    return out
