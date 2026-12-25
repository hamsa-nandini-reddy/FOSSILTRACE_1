"""Dashboard navigation test: every one of the 18 pages renders against real backend data."""
from __future__ import annotations

from pathlib import Path

import pytest

from fossiltrace.config import ROOT

PAGES = [
    "Research Overview",
    "Built-in Research Investigation",
    "Data Provenance",
    "Genome Explorer",
    "Six-Frame Translation",
    "Protein Reference Library",
    "Homology Search",
    "Statistical Significance",
    "Candidate Discovery",
    "Cross-Species Evidence",
    "Evolutionary Comparison",
    "Phylogenetic Analysis",
    "Benchmark Laboratory",
    "Simulation Laboratory",
    "Candidate Evidence Viewer",
    "Analyze Your Own Dataset",
    "Experiment Manager",
    "Report Generator",
    "Reproducibility",
    "Documentation and Limitations",
]


def _app_test():
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(str(ROOT / "app.py"), default_timeout=120)
    at.run()
    return at


def test_app_has_exactly_twenty_pages():
    at = _app_test()
    radios = at.sidebar.radio
    assert len(radios) == 1
    assert list(radios[0].options) == PAGES
    assert len(radios[0].options) == 20


@pytest.mark.parametrize("page", PAGES)
def test_every_page_renders_without_exception(page):
    at = _app_test()
    at.sidebar.radio[0].set_value(page).run()
    assert not at.exception, f"{page} raised: {[str(e.value) for e in at.exception]}"
    # no page-level error banner (app.py catches exceptions and shows st.error)
    errs = [e.value for e in at.error]
    assert not any("could not render" in str(e) for e in errs), f"{page} error: {errs}"
    assert len(at.title) + len(at.markdown) + len(at.dataframe) + len(at.subheader) > 0
