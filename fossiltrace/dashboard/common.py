"""Shared dashboard helpers: caching, theming, figure/table/download utilities."""
from __future__ import annotations

import io
import json
from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

from .. import __version__
from ..config import Config, PFAM_PANEL
from ..experiments import ExperimentStore, software_versions
from ..pipeline import load_results
from ..utils import read_json, sha256_file, utc_now

THEME = {
    "bg": "#0b1118",
    "panel": "#0e141b",
    "panel2": "#131c25",
    "line": "#37414d",
    "text": "#e6edf3",
    "muted": "#9aa7b4",
    "accent": "#7fd1c1",
    "accent2": "#f4a261",
    "blue": "#4cc9f0",
    "red": "#ef6f6c",
    "good": "#69d18b",
}

CATEGORY_COLORS = {
    "Uninformative similarity": "#5b6773",
    "Exploratory candidate": "#4cc9f0",
    "Statistically supported candidate": "#7fd1c1",
    "Independently supported candidate": "#f4a261",
    "Biologically validated candidate": "#69d18b",
}

CSS = f"""
<style>
:root {{ --bg: {THEME['bg']}; --panel: {THEME['panel']}; --line: {THEME['line']}; --text: {THEME['text']}; --muted: {THEME['muted']}; --accent: {THEME['accent']}; }}
.stApp {{ background: linear-gradient(180deg, #0b1118 0%, #0d141c 60%, #0b1118 100%); color: {THEME['text']}; }}
section[data-testid="stSidebar"] {{ background: #0a0f15; border-right: 1px solid {THEME['line']}; }}
section[data-testid="stSidebar"] .stRadio label {{ color: #cfd8e3; font-size: 0.92rem; }}
h1, h2, h3 {{ color: {THEME['text']} !important; letter-spacing: 0.2px; }}
.ft-hero {{ padding: 1.1rem 1.3rem; border: 1px solid {THEME['line']}; border-radius: 12px; background: radial-gradient(circle at 12% 10%, rgba(127,209,193,0.14), transparent 55%), {THEME['panel']}; margin-bottom: 0.9rem; }}
.ft-hero .name {{ font-size: 1.55rem; font-weight: 700; color: {THEME['accent']}; letter-spacing: 2px; }}
.ft-hero .sub {{ color: {THEME['muted']}; font-size: 0.92rem; margin-top: 0.15rem; }}
.ft-card {{ border: 1px solid {THEME['line']}; border-radius: 10px; padding: 0.75rem 0.9rem; background: {THEME['panel']}; margin-bottom: 0.6rem; }}
.ft-card .k {{ color: {THEME['muted']}; font-size: 0.76rem; text-transform: uppercase; letter-spacing: 0.6px; }}
.ft-card .v {{ font-size: 1.35rem; font-weight: 650; color: {THEME['accent']}; }}
.ft-note {{ color: {THEME['muted']}; font-size: 0.85rem; }}
.ft-badge {{ display: inline-block; padding: 0.12rem 0.5rem; border-radius: 999px; font-size: 0.74rem; border: 1px solid {THEME['line']}; color: {THEME['muted']}; margin-right: 0.3rem; }}
div[data-testid="stMetricValue"] {{ color: {THEME['accent']}; }}
.stTabs [data-baseweb="tab-list"] {{ gap: 0.3rem; }}
.stTabs [data-baseweb="tab"] {{ background: {THEME['panel']}; border: 1px solid {THEME['line']}; border-radius: 8px 8px 0 0; padding: 0.35rem 0.8rem; }}
code, pre {{ color: #d7e6ef !important; }}
.ft-footer {{ color: {THEME['muted']}; font-size: 0.78rem; border-top: 1px solid {THEME['line']}; padding-top: 0.5rem; margin-top: 1.2rem; }}
.ft-mono {{ font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: 0.8rem; white-space: pre; overflow-x: auto; background: #0a1017; border: 1px solid {THEME['line']}; border-radius: 8px; padding: 0.6rem; }}
</style>
"""


def get_cfg() -> Config:
    return Config()


def page_header(title: str, subtitle: str = "") -> None:
    st.markdown(f'<div class="ft-hero"><div class="name">{title}</div><div class="sub">{subtitle}</div></div>', unsafe_allow_html=True)


def footer() -> None:
    st.markdown(
        f'<div class="ft-footer">FOSSILTRACE v{__version__} — independent computational genomics and evolutionary biology research platform. '
        "Biological built-in data, user uploads and synthetic simulations are kept separate. Results are computational evidence, not clinical or curated biological conclusions.</div>",
        unsafe_allow_html=True,
    )


def metric_row(items: list[tuple[str, Any]]) -> None:
    cols = st.columns(len(items))
    for col, (k, v) in zip(cols, items):
        col.markdown(f'<div class="ft-card"><div class="k">{k}</div><div class="v">{v}</div></div>', unsafe_allow_html=True)


@st.cache_data(show_spinner=False)
def _builtin_cached(mtime: float) -> dict[str, Any]:
    res = load_results(get_cfg().results_dir)
    return res


def load_builtin() -> dict[str, Any]:
    cfg = get_cfg()
    p = cfg.results_dir / "summary.json"
    if not p.exists():
        return {"missing": True, "dir": cfg.results_dir, "candidates": pd.DataFrame(), "hmm_hits": pd.DataFrame(), "pairwise_hits": pd.DataFrame(), "fragments": pd.DataFrame(), "elements": pd.DataFrame(), "alignments": {}, "nulls": {}, "evolution": None, "phylogeny": None, "qc": {}, "summary": {}, "manifest": None, "hmm_all": pd.DataFrame()}
    return _builtin_cached(p.stat().st_mtime)


@st.cache_data(show_spinner=False)
def load_dataset_cached(mtime: float) -> dict[str, Any]:
    return read_json(get_cfg().data_dir / "dataset.json", {}) or {}


def load_dataset() -> dict[str, Any]:
    p = get_cfg().data_dir / "dataset.json"
    if not p.exists():
        return {}
    return load_dataset_cached(p.stat().st_mtime)


@st.cache_data(show_spinner=False)
def load_library_meta() -> dict[str, Any]:
    return read_json(get_cfg().data_dir / "references" / "reference_library.json", {}) or {}


@st.cache_data(show_spinner=False)
def load_provenance() -> pd.DataFrame:
    p = get_cfg().data_dir / "provenance_register.csv"
    if p.exists():
        try:
            return pd.read_csv(p)
        except Exception:
            pass
    return pd.DataFrame()


@st.cache_resource(show_spinner=False)
def get_library():
    from ..references import ReferenceLibrary

    try:
        return ReferenceLibrary.from_builtin(get_cfg().data_dir)
    except Exception:
        return None


def get_store() -> ExperimentStore:
    return ExperimentStore(get_cfg())


def get_benchmark_results() -> dict[str, Any]:
    d = get_cfg().results_dir.parent / "benchmark"
    return {
        "dir": d,
        "summary": read_json(d / "benchmark_summary.json", None),
        "metrics": _safe_csv(d / "benchmark_metrics.csv"),
        "scores": _safe_csv(d / "benchmark_scores.csv"),
        "degradation": _safe_csv(d / "benchmark_degradation_summary.csv"),
        "dna": _safe_csv(d / "benchmark_dna_summary.csv"),
        "calibration": _safe_csv(d / "benchmark_calibration.csv"),
        "figures": d / "figures",
    }


def get_simulation_results() -> dict[str, Any]:
    d = get_cfg().results_dir.parent / "simulation"
    return {"dir": d, "summary": read_json(d / "summary.json", None), "results": _safe_csv(d / "simulation_results.csv"), "summary_table": _safe_csv(d / "simulation_summary.csv"), "figures": d / "figures"}


def _safe_csv(path: Path) -> pd.DataFrame:
    if path.exists() and path.stat().st_size > 1:
        try:
            return pd.read_csv(path)
        except Exception:
            return pd.DataFrame()
    return pd.DataFrame()


def mpl_theme():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "figure.facecolor": THEME["panel"],
            "axes.facecolor": THEME["panel"],
            "savefig.facecolor": THEME["panel"],
            "axes.edgecolor": THEME["line"],
            "axes.labelcolor": THEME["text"],
            "axes.titlecolor": THEME["text"],
            "xtick.color": THEME["muted"],
            "ytick.color": THEME["muted"],
            "text.color": THEME["text"],
            "grid.color": "#24303c",
            "font.size": 8.5,
            "axes.titlesize": 10,
            "legend.fontsize": 7.5,
            "legend.facecolor": THEME["panel2"],
            "legend.edgecolor": THEME["line"],
        }
    )
    return plt


def show_fig(fig, name: str = "figure", width: float = 9.0, height: float = 4.2, dpi: int = 150) -> None:
    """Display a matplotlib figure and offer PNG/SVG downloads."""
    fig.set_size_inches(width, height)
    st.pyplot(fig, use_container_width=False)
    try:
        png = io.BytesIO()
        svg = io.BytesIO()
        fig.savefig(png, format="png", dpi=dpi, bbox_inches="tight")
        fig.savefig(svg, format="svg", bbox_inches="tight")
        c1, c2 = st.columns(2)
        c1.download_button("Download PNG", png.getvalue(), file_name=f"{name}.png", mime="image/png", key=f"png_{name}_{id(fig)}")
        c2.download_button("Download SVG", svg.getvalue(), file_name=f"{name}.svg", mime="image/svg+xml", key=f"svg_{name}_{id(fig)}")
    except Exception:
        pass
    import matplotlib.pyplot as plt

    plt.close(fig)


def download_df(df: pd.DataFrame, label: str, file_name: str, key: str) -> None:
    st.download_button(label, df.to_csv(index=False).encode("utf-8"), file_name=file_name, mime="text/csv", key=key)


def download_text(text: str, label: str, file_name: str, key: str, mime: str = "text/plain") -> None:
    st.download_button(label, text.encode("utf-8"), file_name=file_name, mime=mime, key=key)


def download_json(obj: Any, label: str, file_name: str, key: str) -> None:
    st.download_button(label, json.dumps(obj, indent=2, default=str).encode("utf-8"), file_name=file_name, mime="application/json", key=key)


def alignment_text(q: str, r: str, width: int = 70) -> str:
    lines = []
    for i in range(0, len(q), width):
        a = q[i : i + width]
        b = r[i : i + width]
        mid = "".join("|" if x == y and x != "-" else ("+" if x != "-" and y != "-" else " ") for x, y in zip(a, b))
        lines.extend([a, mid, b, ""])
    return "\n".join(lines)


def show_alignment_pair(q_aligned: str, r_aligned: str, label_q: str = "query", label_r: str = "reference") -> None:
    if not q_aligned:
        st.info("No alignment available.")
        return
    st.markdown(f"**{label_q} vs {label_r}**")
    st.markdown(f'<div class="ft-mono">{_html_escape(alignment_text(q_aligned, r_aligned))}</div>', unsafe_allow_html=True)


def _html_escape(text: str) -> str:
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def category_badge(label: str) -> str:
    color = CATEGORY_COLORS.get(label, THEME["muted"])
    return f'<span class="ft-badge" style="border-color:{color};color:{color}">{label}</span>'


def stack_integrity_note() -> None:
    st.caption(f"Software versions: " + ", ".join(f"{k} {v}" for k, v in list(software_versions().items())[:6]))
