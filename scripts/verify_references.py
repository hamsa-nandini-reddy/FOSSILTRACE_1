"""Verify the FOSSILTRACE reference library against Crossref metadata.

Every reference used in the software, dashboard and report must resolve to real
Crossref metadata (title, authors, year, journal, DOI). Nothing is written from memory.
"""
from __future__ import annotations

import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "reference_library.json"
MD = ROOT / "docs" / "references.md"

EXPECTED_KEYWORDS = {
    "10.1016/j.chom.2011.09.002": "endogenous viral elements",
    "10.1016/S0092-8674(00)81997-2": "retrotransposon encodes a conserved endonuclease",
    "10.1016/j.coviro.2017.06.006": "origin of the retroviruses",
    "10.1093/nar/gkad1049": "ensembl",
    "10.1093/nar/gkac1072": "ucsc genome browser",
    "10.1093/nar/gkac1052": "uniprot",
    "10.1093/nar/gkaa913": "pfam",
    "10.1093/nar/gkaa977": "interpro",
}
CANDIDATE_DOIS = [
    "10.1002/j.1460-2075.1990.tb07536.x",
    "10.1371/journal.pcbi.1002195",
    "10.1093/nar/gkaa913",
    "10.1093/nar/gkaa977",
    "10.1016/S0022-2836(05)80360-2",
    "10.1093/nar/25.17.3389",
    "10.1093/bioinformatics/14.9.755",
    "10.1073/pnas.89.22.10915",
    "10.1016/0022-2836(81)90087-5",
    "10.1016/0022-2836(82)90398-9",
    "10.1016/j.coviro.2017.06.006",
    "10.1146/annurev.genet.42.110807.091501",
    "10.1016/j.chom.2011.09.002",
    "10.1371/journal.pgen.1001191",
    "10.1038/nrg3199",
    "10.1073/pnas.93.11.5177",
    "10.1101/gr.5565706",
    "10.1038/nmeth.1818",
    "10.1073/pnas.87.6.2264",
    "10.1038/ng0294-119",
    "10.1016/0097-8485(93)85006-X",
    "10.1111/j.2517-6161.1995.tb02031.x",
    "10.1093/oxfordjournals.molbev.a040454",
    "10.1111/j.1558-5646.1985.tb00420.x",
    "10.1093/nar/gkad1049",
    "10.1093/nar/gkac1072",
    "10.1093/nar/gkac1052",
    
    "10.1093/nar/gkh340",
    "10.1093/molbev/mst010",
    "10.1186/s13059-015-0607-3",
    "10.1002/0471250953.bi0410s25",
    "10.1073/pnas.94.15.7704",
    "10.1016/S0959-437X(99)00031-3",
    "10.1016/S0092-8674(00)81997-2",
    "10.1101/gr.1865504",
]


def fetch(doi: str) -> dict | None:
    url = "https://api.crossref.org/works/" + urllib.parse.quote(doi)
    req = urllib.request.Request(url, headers={"User-Agent": "FOSSILTRACE-reference-verifier/1.0 (mailto:research@fossiltrace.local)"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=40) as r:
                return json.loads(r.read().decode("utf-8"))["message"]
        except Exception as exc:  # noqa: BLE001
            print(f"  retry {doi}: {exc}")
            time.sleep(1.5 * (attempt + 1))
    return None


def main() -> int:
    records, failed = [], []
    for doi in CANDIDATE_DOIS:
        msg = fetch(doi)
        if not msg:
            failed.append(doi)
            continue
        authors = []
        for a in msg.get("author", []) or []:
            name = (a.get("family", "") + ", " + a.get("given", "")).strip(", ")
            if name:
                authors.append(name)
        year = None
        for key in ("published-print", "published-online", "issued", "created"):
            parts = (msg.get(key) or {}).get("date-parts")
            if parts and parts[0]:
                year = parts[0][0]
                break
        title = (msg.get("title") or [""])[0]
        journal = (msg.get("container-title") or [""])[0]
        expected = EXPECTED_KEYWORDS.get(doi)
        if expected and expected.lower() not in title.lower():
            print(f"MISMATCH {doi}: expected '{expected}' in title, got '{title[:80]}'")
            failed.append(doi)
            continue
        records.append(
            {
                "doi": doi,
                "title": title,
                "authors": "; ".join(authors) if authors else (msg.get("publisher", "") or ""),
                "year": year,
                "journal": journal,
                "volume": msg.get("volume", ""),
                "page": msg.get("page", ""),
                "type": msg.get("type", ""),
                "publisher": msg.get("publisher", ""),
                "verified": True,
                "verified_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                "source": "Crossref REST API https://api.crossref.org/works/" + doi,
            }
        )
        print(f"OK   {doi} | {year} | {title[:80]}")
        time.sleep(0.15)
    records.sort(key=lambda r: (r.get("authors", "").split(";")[0], r.get("year") or 0))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps({"library": "FOSSILTRACE verified reference library", "verification_method": "Crossref REST API metadata lookup per DOI", "references": records, "failed_dois": failed}, indent=2, ensure_ascii=False), encoding="utf-8")
    lines = ["# FOSSILTRACE Verified References", "", f"All {len(records)} references below were verified against Crossref metadata on {time.strftime('%Y-%m-%d')}. Failed candidate DOIs (excluded): {', '.join(failed) or 'none'}.", "", "| # | Authors | Year | Title | Journal | DOI |", "| --- | --- | --- | --- | --- | --- |"]
    for i, r in enumerate(records, start=1):
        lines.append(f"| {i} | {r['authors']} | {r['year']} | {r['title']} | {r['journal']} | https://doi.org/{r['doi']} |")
    MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Verified {len(records)} references; failed {len(failed)}: {failed}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
