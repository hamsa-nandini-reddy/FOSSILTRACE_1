"""FOSSILTRACE — Streamlit entry point.

Reconstructing Ancient Mobile-Element Evolution from Degraded Genomic Protein Fossils.
Run locally with:  streamlit run app.py
"""
from __future__ import annotations

import streamlit as st

st.set_page_config(page_title="FOSSILTRACE", page_icon="🧬", layout="wide", initial_sidebar_state="expanded")

from fossiltrace import __version__
from fossiltrace.dashboard.common import CSS, footer, page_header
from fossiltrace.dashboard.pages_overview import page_builtin_investigation, page_data_acquisition, page_research_overview
from fossiltrace.dashboard.pages_genome import page_genome_explorer, page_reference_library, page_six_frame
from fossiltrace.dashboard.pages_homology import page_candidate_discovery, page_homology_search, page_statistical_significance
from fossiltrace.dashboard.pages_evolution import page_candidate_evidence_viewer, page_evolutionary_comparison, page_phylogenetic_analysis
from fossiltrace.dashboard.pages_bench import page_benchmark_lab, page_report_generator, page_simulation_lab
from fossiltrace.dashboard.pages_user import page_analyze_own, page_documentation, page_experiment_manager
from fossiltrace.dashboard.pages_v11 import page_cross_species_evidence, page_reproducibility

PAGES = [
    ("Research Overview", page_research_overview),
    ("Built-in Research Investigation", page_builtin_investigation),
    ("Data Provenance", page_data_acquisition),
    ("Genome Explorer", page_genome_explorer),
    ("Six-Frame Translation", page_six_frame),
    ("Protein Reference Library", page_reference_library),
    ("Homology Search", page_homology_search),
    ("Statistical Significance", page_statistical_significance),
    ("Candidate Discovery", page_candidate_discovery),
    ("Cross-Species Evidence", page_cross_species_evidence),
    ("Evolutionary Comparison", page_evolutionary_comparison),
    ("Phylogenetic Analysis", page_phylogenetic_analysis),
    ("Benchmark Laboratory", page_benchmark_lab),
    ("Simulation Laboratory", page_simulation_lab),
    ("Candidate Evidence Viewer", page_candidate_evidence_viewer),
    ("Analyze Your Own Dataset", page_analyze_own),
    ("Experiment Manager", page_experiment_manager),
    ("Report Generator", page_report_generator),
    ("Reproducibility", page_reproducibility),
    ("Documentation and Limitations", page_documentation),
]


def main() -> None:
    st.markdown(CSS, unsafe_allow_html=True)
    with st.sidebar:
        st.markdown(
            '<div style="padding:0.2rem 0 0.6rem 0"><div style="font-size:1.45rem;font-weight:800;letter-spacing:3px;color:#7fd1c1">FOSSILTRACE</div>'
            '<div style="color:#9aa7b4;font-size:0.78rem;line-height:1.3">Reconstructing Ancient Mobile-Element Evolution from Degraded Genomic Protein Fossils</div></div>',
            unsafe_allow_html=True,
        )
        labels = [label for label, _ in PAGES]
        choice = st.radio("Navigation", labels, index=0, label_visibility="collapsed", key="nav")
        st.markdown("---")
        st.caption(f"FOSSILTRACE v{__version__} — independent scientific research platform. Two pathways: built-in biological investigation and user-uploaded datasets. Built-in, user and synthetic data stay separate.")
        st.caption("Evidence categories are computational: uninformative similarity → exploratory → statistically supported (empirical FDR within the declared testing family) → independently supported (FDR evidence + RepeatMasker ERV context + ortholog-window family presence) → biologically validated (curated external match required). No extrapolated p-value promotes a candidate.")
    page = dict(PAGES)[choice]
    try:
        page()
    except Exception as exc:  # noqa: BLE001
        st.error(f"This page could not render: {type(exc).__name__}: {exc}")
        st.caption("Check that the built-in dataset and results are present (run `python scripts/run_builtin.py`), or open Documentation and Reproducibility.")


if __name__ == "__main__":
    main()
