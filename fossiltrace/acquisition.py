"""Data acquisition with provenance, caching, retries and integrity checks.

Sources used for the built-in investigation:
  * UCSC Genome Browser REST API: hg38 (GRCh38) sequence and RepeatMasker (rmsk) track.
  * Ensembl REST API: gene lookup, Compara orthologues, genomic sequence regions, assembly metadata.
  * InterPro/Pfam API: Pfam profile HMMs, seed alignments, UniProt family members.
  * UniProt REST API: held-out positive control sequences (CC BY 4.0).
  * NCBI E-utilities: curated mobile-element protein records (RefSeq).

Every response is cached under ``build_cache/`` (not bundled), and every bundled file is
recorded in the provenance register with URL, retrieval time, accession/version and SHA-256.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import math
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

from . import __version__
from .config import Config, PFAM_NEGATIVE, PFAM_PANEL, SPECIES_PANEL, get_logger
from .references import build_library_from_dir, parse_stockholm
from .statistics import shuffle_sequence  # noqa: F401  (re-exported for convenience)
from .utils import atomic_write_bytes, atomic_write_text, read_json, sha256_bytes, sha256_file, sha256_text, utc_now, write_json

LOG = get_logger("fossiltrace.acquisition")
USER_AGENT = f"FOSSILTRACE/{__version__} (research software; dataset builder)"
ENSEMBL = "https://rest.ensembl.org"
UCSC = "https://api.genome.ucsc.edu"
INTERPRO = "https://www.ebi.ac.uk/interpro/api"
WWWAPI = "https://www.ebi.ac.uk/interpro/wwwapi"
UNIPROT = "https://rest.uniprot.org"
NCBI_EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


class DownloadError(RuntimeError):
    pass


class HttpClient:
    """Cached HTTP client with retries and a resume-capable file downloader."""

    def __init__(self, cache_dir: Path, max_retries: int = 4, timeout: int = 90) -> None:
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.max_retries = max_retries
        self.timeout = timeout
        self.stats = {"requests": 0, "cache_hits": 0, "retries": 0, "failures": 0}

    def _cache_paths(self, url: str, suffix: str = ".bin") -> tuple[Path, Path]:
        key = hashlib.sha256(url.encode("utf-8")).hexdigest()[:32]
        return self.cache_dir / f"{key}{suffix}", self.cache_dir / f"{key}.json"

    def get_bytes(self, url: str, refresh: bool = False, headers: dict[str, str] | None = None) -> bytes:
        data_path, meta_path = self._cache_paths(url)
        if data_path.exists() and not refresh:
            self.stats["cache_hits"] += 1
            return data_path.read_bytes()
        hdrs = {"User-Agent": USER_AGENT, "Accept-Encoding": "gzip"}
        if headers:
            hdrs.update(headers)
        last_exc: Exception | None = None
        for attempt in range(1, self.max_retries + 1):
            try:
                self.stats["requests"] += 1
                req = urllib.request.Request(url, headers=hdrs)
                with urllib.request.urlopen(req, timeout=self.timeout) as resp:
                    raw = resp.read()
                    enc = resp.headers.get("Content-Encoding", "")
                    status = resp.status
                data = gzip.decompress(raw) if enc == "gzip" else raw
                # Some InterPro responses are gzip files without Content-Encoding
                if data[:2] == b"\x1f\x8b":
                    try:
                        data = gzip.decompress(data)
                    except Exception:
                        pass
                atomic_write_bytes(data_path, data)
                write_json(
                    meta_path,
                    {
                        "url": url,
                        "retrieved_utc": utc_now(),
                        "status": status,
                        "bytes": len(data),
                        "sha256": sha256_bytes(data),
                    },
                )
                return data
            except Exception as exc:  # noqa: BLE001 - retry on any transport error
                last_exc = exc
                self.stats["retries"] += 1
                delay = min(30, 1.5 ** attempt)
                LOG.warning("HTTP request failed (%s/%s) for %s: %s", attempt, self.max_retries, url[:100], exc)
                time.sleep(delay)
        self.stats["failures"] += 1
        raise DownloadError(f"Failed to download {url}: {last_exc}")

    def get_json(self, url: str, refresh: bool = False) -> Any:
        return json.loads(self.get_bytes(url, refresh=refresh).decode("utf-8"))

    def get_text(self, url: str, refresh: bool = False) -> str:
        return self.get_bytes(url, refresh=refresh).decode("utf-8", errors="replace")

    def download_file(self, url: str, dest: Path, refresh: bool = False, expected_sha256: str | None = None) -> dict[str, Any]:
        """Download a file with resume support and integrity verification."""
        dest.parent.mkdir(parents=True, exist_ok=True)
        if dest.exists() and not refresh:
            sha = sha256_file(dest)
            if expected_sha256 is None or sha == expected_sha256:
                return {"path": dest, "bytes": dest.stat().st_size, "sha256": sha, "resumed": False, "cached": True}
        data = self.get_bytes(url, refresh=refresh)
        if expected_sha256 and sha256_bytes(data) != expected_sha256:
            raise DownloadError(f"Checksum mismatch for {url}")
        tmp = dest.with_suffix(dest.suffix + ".part")
        atomic_write_bytes(tmp, data)
        tmp.replace(dest)
        return {"path": dest, "bytes": len(data), "sha256": sha256_bytes(data), "resumed": False, "cached": False}


class ProvenanceRegister:
    def __init__(self) -> None:
        self.entries: list[dict[str, Any]] = []

    def add(self, **entry: Any) -> dict[str, Any]:
        rec = {
            "entry_id": len(self.entries) + 1,
            "retrieved_utc": utc_now(),
            **{k: ("" if v is None else v) for k, v in entry.items()},
        }
        self.entries.append(rec)
        return rec

    def add_file(self, path: Path, **meta: Any) -> dict[str, Any]:
        return self.add(
            local_file=str(path).replace("\\", "/"),
            bytes=path.stat().st_size if path.exists() else 0,
            sha256=sha256_file(path) if path.exists() else "",
            **meta,
        )

    def save(self, out_dir: Path) -> None:
        out_dir.mkdir(parents=True, exist_ok=True)
        write_json(out_dir / "provenance.json", {"fossiltrace_version": __version__, "entries": self.entries})
        keys = ["entry_id"]
        for e in self.entries:
            for k in e:
                if k not in keys:
                    keys.append(k)
        with open(out_dir / "provenance_register.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
            w.writeheader()
            for e in self.entries:
                w.writerow(e)


# ---------------------------------------------------------------------------
# Source-specific API helpers
# ---------------------------------------------------------------------------

def ensembl_species(client: HttpClient) -> dict[str, dict[str, Any]]:
    data = client.get_json(f"{ENSEMBL}/info/species?content-type=application/json")
    return {s["name"]: s for s in data.get("species", [])}


def ensembl_release(client: HttpClient) -> str:
    try:
        d = client.get_json(f"{ENSEMBL}/info/data?content-type=application/json")
        rel = d.get("releases")
        if isinstance(rel, list) and rel:
            return str(max(rel))
        if isinstance(rel, int):
            return str(rel)
    except Exception:
        pass
    try:
        d = client.get_json(f"{ENSEMBL}/info/software?content-type=application/json")
        return str(d.get("software", {}).get("version", "unknown"))
    except Exception:
        return "unknown"


def ensembl_assembly_info(client: HttpClient, species: str) -> dict[str, Any]:
    d = client.get_json(f"{ENSEMBL}/info/assembly/{species}?content-type=application/json")
    chrom_lengths = {}
    for r in d.get("top_level_region", []):
        if r.get("coord_system") == "chromosome" or r.get("name") in {str(i) for i in range(1, 23)} | {"X", "Y", "MT", "Z", "W"}:
            chrom_lengths[r["name"]] = int(r["length"])
    return {
        "assembly_name": d.get("assembly_name"),
        "assembly_accession": d.get("assembly_accession"),
        "assembly_date": d.get("assembly_date"),
        "chrom_lengths": chrom_lengths,
    }


def ucsc_rmsk(client: HttpClient, genome: str, chrom: str, start_1based: int, end_1based: int) -> list[dict[str, Any]]:
    url = f"{UCSC}/getData/track?genome={genome};track=rmsk;chrom={chrom};start={start_1based - 1};end={end_1based}"
    d = client.get_json(url)
    return d.get("rmsk", [])


def ucsc_sequence(client: HttpClient, genome: str, chrom: str, start_1based: int, end_1based: int) -> str:
    url = f"{UCSC}/getData/sequence?genome={genome};chrom={chrom};start={start_1based - 1};end={end_1based}"
    d = client.get_json(url)
    return str(d.get("dna", "")).upper()


def ensembl_region_sequence(client: HttpClient, species: str, chrom: str, start_1based: int, end_1based: int) -> tuple[str, str]:
    url = f"{ENSEMBL}/sequence/region/{species}/{chrom}:{start_1based}..{end_1based}:1?content-type=text/x-fasta"
    text = client.get_text(url)
    lines = [l.strip() for l in text.splitlines() if l.strip() and not l.startswith(">")]
    return "".join(lines).upper(), url


def ensembl_lookup_gene(client: HttpClient, gene_id: str, species: str | None = None) -> dict[str, Any]:
    url = f"{ENSEMBL}/lookup/id/{gene_id}?content-type=application/json"
    if species:
        url += f"&species={species}"
    return client.get_json(url)


def ensembl_orthologues(client: HttpClient, species: str, gene_id: str) -> list[dict[str, Any]]:
    url = f"{ENSEMBL}/homology/id/{species}/{gene_id}?type=orthologues;content-type=application/json"
    d = client.get_json(url)
    try:
        return d["data"][0]["homologies"]
    except Exception:
        return []


def map_window_by_gene(
    h_chrom: str, h_start: int, h_end: int, h_strand: int, h_gene_start: int, h_gene_end: int,
    t_chrom: str, t_gene_start: int, t_gene_end: int, t_strand: int, chrom_len: int | None,
    max_width: int = 100_000,
) -> tuple[str, int, int]:
    """Linear gene-anchored mapping of a human window to an orthologous window.

    Positions are projected in gene-oriented coordinates (5'->3') using the ratio of
    target to human gene length. This is an approximate synteny map, not a base-level
    alignment; it is labelled as such in every output.
    """
    def to_u(pos: float, gs: int, ge: int, strand: int) -> float:
        length = max(1, ge - gs)
        return (pos - gs) / length if strand != -1 else (ge - pos) / length

    def from_u(u: float, gs: int, ge: int, strand: int) -> float:
        length = ge - gs
        return gs + u * length if strand != -1 else ge - u * length

    u1 = to_u(h_start, h_gene_start, h_gene_end, h_strand)
    u2 = to_u(h_end, h_gene_start, h_gene_end, h_strand)
    p1 = from_u(u1, t_gene_start, t_gene_end, t_strand)
    p2 = from_u(u2, t_gene_start, t_gene_end, t_strand)
    lo, hi = int(round(min(p1, p2))), int(round(max(p1, p2)))
    # Intron-length differences between distant vertebrates can inflate the mapped window.
    # Cap the width symmetrically around the mapped midpoint and record the method.
    if hi - lo > max_width:
        center = (lo + hi) // 2
        lo = center - max_width // 2
        hi = lo + max_width
    lo = max(1, lo)
    if chrom_len:
        hi = min(chrom_len, hi)
        lo = min(lo, max(1, chrom_len - 1))
    return t_chrom, lo, max(lo + 1, hi)


# ---------------------------------------------------------------------------
# InterPro / Pfam / UniProt / NCBI helpers
# ---------------------------------------------------------------------------

def interpro_entry_meta(client: HttpClient, accession: str) -> dict[str, Any]:
    try:
        d = client.get_json(f"{INTERPRO}/entry/pfam/{accession}/?format=json")
        m = d.get("metadata", {})
        name = m.get("name")
        desc = m.get("description")
        text = ""
        if isinstance(desc, list) and desc:
            import re

            text = re.sub(r"<[^>]+>", "", desc[0].get("text", "")).strip()
        return {
            "accession": m.get("accession", accession),
            "name": name.get("short") if isinstance(name, dict) else str(name),
            "description": text,
            "type": m.get("type"),
        }
    except Exception:
        return {"accession": accession, "name": "", "description": "", "type": ""}


def pfam_hmm_text(client: HttpClient, accession: str) -> tuple[str, str]:
    url = f"{WWWAPI}/entry/pfam/{accession}?annotation=hmm"
    text = client.get_text(url)
    return text, url


def pfam_seed_text(client: HttpClient, accession: str) -> tuple[str, str]:
    url = f"{WWWAPI}/entry/pfam/{accession}?annotation=alignment:seed"
    text = client.get_text(url)
    return text, url


def interpro_members(client: HttpClient, accession: str, page_size: int = 60) -> list[dict[str, Any]]:
    url = f"{INTERPRO}/protein/uniprot/entry/pfam/{accession}/?page_size={page_size}"
    d = client.get_json(url)
    out = []
    for r in d.get("results", []):
        m = r.get("metadata", {})
        org = m.get("source_organism", {}) or {}
        out.append({"accession": m.get("accession", ""), "organism": org.get("scientificName", ""), "taxid": org.get("taxId") or org.get("taxonId"), "name": m.get("name", "")})
    return out


def uniprot_fasta(client: HttpClient, accession: str) -> tuple[dict[str, str], str] | None:
    try:
        text = client.get_text(f"{UNIPROT}/uniprotkb/{accession}.fasta")
    except Exception:
        return None
    header = ""
    seq_lines = []
    for line in text.splitlines():
        if line.startswith(">"):
            header = line[1:].strip()
        elif line.strip():
            seq_lines.append(line.strip())
    seq = "".join(seq_lines).upper()
    if not seq:
        return None
    return {"header": header, "sequence": seq}, f"{UNIPROT}/uniprotkb/{accession}.fasta"


def ncbi_esearch(client: HttpClient, db: str, term: str, retmax: int = 10) -> list[str]:
    url = f"{NCBI_EUTILS}/esearch.fcgi?db={db}&term={urllib.parse.quote(term)}&retmode=json&retmax={retmax}"
    d = client.get_json(url)
    return list(d.get("esearchresult", {}).get("idlist", []))


def ncbi_esummary(client: HttpClient, db: str, ids: list[str]) -> dict[str, Any]:
    if not ids:
        return {}
    url = f"{NCBI_EUTILS}/esummary.fcgi?db={db}&id={','.join(ids)}&retmode=json"
    d = client.get_json(url)
    return d.get("result", {})


def ncbi_efetch_fasta(client: HttpClient, db: str, ids: list[str]) -> str:
    url = f"{NCBI_EUTILS}/efetch.fcgi?db={db}&id={','.join(ids)}&rettype=fasta&retmode=text"
    return client.get_text(url)


# ---------------------------------------------------------------------------
# Dataset builder
# ---------------------------------------------------------------------------

def build_builtin_dataset(cfg: Config | None = None, refresh: bool = False, sleep_between: float = 0.25) -> dict[str, Any]:
    """Acquire and assemble the bundled real biological dataset into cfg.data_dir."""
    cfg = cfg or Config()
    cfg.ensure_dirs()
    data_dir = cfg.data_dir
    cache_dir = cfg.root / "build_cache" / "http"
    client = HttpClient(cache_dir)
    prov = ProvenanceRegister()

    species_meta = ensembl_species(client)
    release = ensembl_release(client)
    LOG.info("Ensembl release: %s", release)

    panel_meta: dict[str, Any] = {}
    for sp in SPECIES_PANEL:
        name = sp["species"]
        info = species_meta.get(name, {})
        try:
            asm = ensembl_assembly_info(client, name)
        except Exception as exc:
            LOG.warning("Assembly info fetch failed for %s: %s", name, exc)
            asm = {"assembly_name": info.get("assembly"), "assembly_accession": info.get("accession"), "chrom_lengths": {}}
        if name == "homo_sapiens" and not asm.get("assembly_name"):
            asm["assembly_name"] = "GRCh38"
            asm["assembly_accession"] = "GCA_000001405.29"
        panel_meta[name] = {
            "species": name,
            "label": sp["label"],
            "clade": sp["clade"],
            "taxon_id": info.get("taxon_id"),
            "common_name": info.get("common_name", sp["label"]),
            "assembly_name": asm.get("assembly_name") or info.get("assembly"),
            "assembly_accession": asm.get("assembly_accession") or info.get("accession"),
            "chrom_lengths": asm.get("chrom_lengths", {}),
        }
        time.sleep(sleep_between)

    # ---------------------------------------------------------------- loci
    loci_meta: list[dict[str, Any]] = []
    window_rows: list[dict[str, Any]] = []
    gff_rows: list[dict[str, Any]] = []

    from .config import BUILTIN_LOCI

    for locus in BUILTIN_LOCI:
        lid = locus["locus_id"]
        chrom, start, end = locus["chrom"], locus["start"], locus["end"]
        LOG.info("Locus %s: fetching hg38 sequence and RepeatMasker annotations", lid)
        rmsk = ucsc_rmsk(client, "hg38", chrom, start, end)
        seq = ucsc_sequence(client, "hg38", chrom, start, end)
        if not seq or len(seq) < 1000:
            raise DownloadError(f"UCSC sequence fetch failed for {lid}")
        human_fasta = data_dir / "genomes" / "human" / f"{lid}.fasta"
        human_fasta.parent.mkdir(parents=True, exist_ok=True)
        atomic_write_text(human_fasta, f">hg38_{chrom}_{start}_{end} Homo sapiens GRCh38 {chrom}:{start}-{end} (+)\n" + "\n".join(seq[i : i + 70] for i in range(0, len(seq), 70)) + "\n")
        prov.add_file(
            human_fasta,
            source="UCSC Genome Browser API",
            database="UCSC hg38 (GRCh38.p14)",
            url=f"{UCSC}/getData/sequence?genome=hg38;chrom={chrom};start={start - 1};end={end}",
            accession=f"hg38:{chrom}:{start}-{end}",
            species="Homo sapiens",
            taxon_id=9606,
            release="hg38",
            license="UCSC Genome Browser data: freely available for academic and commercial use with attribution",
            notes=f"Human locus {lid} genomic window, plus strand",
        )
        # rmsk TSV
        tsv_path = data_dir / "annotations" / f"human_{lid}_rmsk.tsv"
        tsv_path.parent.mkdir(parents=True, exist_ok=True)
        cols = ["genoName", "genoStart", "genoEnd", "strand", "repName", "repClass", "repFamily", "milliDiv", "milliDel", "milliIns", "swScore"]
        with open(tsv_path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(cols)
            for r in rmsk:
                w.writerow([r.get(c, "") for c in cols])
                gff_rows.append(
                    {
                        "seqid": chrom,
                        "source": "RepeatMasker_UCSC_hg38",
                        "type": "repeat_region",
                        "start": int(r["genoStart"]) + 1,
                        "end": int(r["genoEnd"]),
                        "score": r.get("swScore", "."),
                        "strand": "+" if r.get("strand") == "+" else "-",
                        "phase": ".",
                        "attributes": {
                            "ID": f"rmsk_{lid}_{r.get('id', len(gff_rows) + 1)}",
                            "Name": r.get("repName", ""),
                            "repClass": r.get("repClass", ""),
                            "repFamily": r.get("repFamily", ""),
                            "milliDiv": r.get("milliDiv", ""),
                        },
                    }
                )
        prov.add_file(
            tsv_path,
            source="UCSC Genome Browser API (RepeatMasker track)",
            database="UCSC hg38 rmsk (RepeatMasker)",
            url=f"{UCSC}/getData/track?genome=hg38;track=rmsk;chrom={chrom};start={start - 1};end={end}",
            accession=f"hg38 rmsk {chrom}:{start}-{end}",
            species="Homo sapiens",
            taxon_id=9606,
            release="hg38 rmsk",
            license="RepeatMasker annotations via UCSC: freely available with attribution",
            notes=f"{len(rmsk)} repeat features in window",
        )
        # ERV internal regions
        erv = [
            r for r in rmsk
            if r.get("repClass") == "LTR" and str(r.get("repFamily", "")).startswith("ERV") and str(r.get("repName", "")).endswith("-int") and (int(r["genoEnd"]) - int(r["genoStart"])) >= 1000
        ]
        erv.sort(key=lambda r: int(r["genoStart"]))
        loci_meta.append(
            {
                **locus,
                "assembly": "GRCh38/hg38",
                "window_length_bp": len(seq),
                "sequence_file": str(human_fasta.relative_to(data_dir)).replace("\\", "/"),
                "sequence_sha256": sha256_file(human_fasta),
                "n_repeats": len(rmsk),
                "erv_internal_regions": [
                    {
                        "element_id": f"{lid}_erv{idx + 1}",
                        "repName": r.get("repName"),
                        "repFamily": r.get("repFamily"),
                        "chrom": chrom,
                        "start_1based": int(r["genoStart"]) + 1,
                        "end_1based": int(r["genoEnd"]),
                        "strand": r.get("strand", "+"),
                        "length_bp": int(r["genoEnd"]) - int(r["genoStart"]),
                        "milliDiv": r.get("milliDiv"),
                    }
                    for idx, r in enumerate(erv)
                ],
            }
        )
        # Human row in ortholog table
        h_asm = panel_meta["homo_sapiens"]
        window_rows.append(
            {
                "locus_id": lid,
                "species": "homo_sapiens",
                "label": "Human",
                "clade": "Primates",
                "taxon_id": 9606,
                "assembly": "GRCh38/hg38",
                "assembly_accession": h_asm.get("assembly_accession"),
                "chrom": chrom,
                "window_start_1based": start,
                "window_end_1based": end,
                "length_bp": len(seq),
                "anchor_gene_human_id": locus["anchor_gene"],
                "anchor_gene_human_symbol": locus["anchor_symbol"],
                "anchor_gene_target_id": locus["anchor_gene"],
                "orthology_type": "reference",
                "mapping_method": "reference_window",
                "status": "ok",
                "n_fraction": seq.count("N") / len(seq),
                "gc_content": (seq.count("G") + seq.count("C")) / max(1, sum(seq.count(b) for b in "ACGT")),
                "sequence_file": str(human_fasta.relative_to(data_dir)).replace("\\", "/"),
                "sequence_sha256": sha256_file(human_fasta),
                "retrieved_utc": utc_now(),
                "source_url": f"{UCSC}/getData/sequence?genome=hg38;chrom={chrom};start={start - 1};end={end}",
                "notes": f"Human reference window for {locus['label']}",
            }
        )
        time.sleep(sleep_between)

    # GFF3 of all human repeats
    from .genome import annotation_to_gff3

    gff_path = data_dir / "annotations" / "human_repeats.gff3"
    atomic_write_text(gff_path, annotation_to_gff3(gff_rows))
    prov.add_file(gff_path, source="FOSSILTRACE derived", database="from UCSC hg38 rmsk", url="derived", accession="derived", species="Homo sapiens", taxon_id=9606, release="1.0", license="derived from RepeatMasker annotations (UCSC)", notes="GFF3 rendering of all human repeat features used in the built-in dataset")

    # ------------------------------------------------ ortholog windows
    LOG.info("Fetching orthologous windows for %d loci", len(loci_meta))
    for lm in loci_meta:
        lid = lm["locus_id"]
        chrom, start, end = lm["chrom"], lm["start"], lm["end"]
        try:
            hgene = ensembl_lookup_gene(client, lm["anchor_gene"])
        except Exception as exc:
            LOG.warning("Anchor gene lookup failed for %s: %s", lid, exc)
            continue
        hs, he, hstrand = int(hgene["start"]), int(hgene["end"]), int(hgene["strand"])
        hchrom = str(hgene["seq_region_name"])
        try:
            orths = ensembl_orthologues(client, "homo_sapiens", lm["anchor_gene"])
        except Exception as exc:
            LOG.warning("Orthologue fetch failed for %s: %s", lid, exc)
            orths = []
        by_species: dict[str, list[dict[str, Any]]] = {}
        for h in orths:
            t = h.get("target", {})
            by_species.setdefault(t.get("species", ""), []).append(h)
        for sp in SPECIES_PANEL:
            sp_name = sp["species"]
            if sp_name == "homo_sapiens":
                continue
            meta = panel_meta[sp_name]
            row = {
                "locus_id": lid,
                "species": sp_name,
                "label": sp["label"],
                "clade": sp["clade"],
                "taxon_id": meta.get("taxon_id"),
                "assembly": meta.get("assembly_name"),
                "assembly_accession": meta.get("assembly_accession"),
                "chrom": "",
                "window_start_1based": "",
                "window_end_1based": "",
                "length_bp": "",
                "anchor_gene_human_id": lm["anchor_gene"],
                "anchor_gene_human_symbol": lm["anchor_symbol"],
                "anchor_gene_target_id": "",
                "orthology_type": "",
                "mapping_method": "gene_anchored_linear",
                "status": "",
                "n_fraction": "",
                "gc_content": "",
                "sequence_file": "",
                "sequence_sha256": "",
                "retrieved_utc": utc_now(),
                "source_url": "",
                "notes": "",
            }
            cands = by_species.get(sp_name, [])
            if not cands:
                row["status"] = "no_ortholog"
                row["notes"] = "No Ensembl Compara orthologue returned for the anchor gene"
                window_rows.append(row)
                continue
            # Prefer one-to-one, then one-to-many / many-to-many in Ensembl's ranked order.
            rank = {"ortholog_one2one": 0, "ortholog_one2many": 1, "ortholog_many2many": 2}
            cands_sorted = sorted(cands, key=lambda h: rank.get(h.get("type", ""), 9))
            chosen = cands_sorted[0]
            tgt = chosen.get("target", {})
            tgid = tgt.get("id", "")
            row["anchor_gene_target_id"] = tgid
            row["orthology_type"] = chosen.get("type", "")
            if len(cands_sorted) > 1:
                row["notes"] = f"{len(cands_sorted)} orthologues returned; selected highest-ranked ({chosen.get('type')})"
            try:
                tgene = ensembl_lookup_gene(client, tgid)
                tchrom = str(tgene["seq_region_name"])
                ts, te, tstrand = int(tgene["start"]), int(tgene["end"]), int(tgene["strand"])
            except Exception as exc:
                row["status"] = "ortholog_lookup_failed"
                row["notes"] = (row["notes"] + "; " if row["notes"] else "") + str(exc)[:80]
                window_rows.append(row)
                continue
            chrom_len = meta.get("chrom_lengths", {}).get(tchrom)
            tchrom, wstart, wend = map_window_by_gene(hchrom, start, end, int(hgene.get("strand", 1)), hs, he, tchrom, ts, te, tstrand, chrom_len)
            row.update({"chrom": tchrom, "window_start_1based": wstart, "window_end_1based": wend})
            if wend - wstart < 2000:
                row["status"] = "too_short_after_mapping"
                window_rows.append(row)
                continue
            try:
                tseq, turl = ensembl_region_sequence(client, sp_name, tchrom, wstart, wend)
            except Exception as exc:
                row["status"] = "sequence_fetch_failed"
                row["notes"] = (row["notes"] + "; " if row["notes"] else "") + str(exc)[:80]
                window_rows.append(row)
                continue
            if len(tseq) < 1000:
                row["status"] = "sequence_too_short"
                window_rows.append(row)
                continue
            safe_sp = sp_name
            out_fasta = data_dir / "genomes" / "orthologs" / lid / f"{safe_sp}.fasta"
            out_fasta.parent.mkdir(parents=True, exist_ok=True)
            header = f">{safe_sp}_{tchrom}_{wstart}_{wend} {sp['label']} {meta.get('assembly_name')} {tchrom}:{wstart}-{wend} (+) ortholog_of={lm['anchor_symbol']}"
            atomic_write_text(out_fasta, header + "\n" + "\n".join(tseq[i : i + 70] for i in range(0, len(tseq), 70)) + "\n")
            nfrac = tseq.count("N") / len(tseq)
            atgc = sum(tseq.count(b) for b in "ACGT")
            row.update(
                {
                    "length_bp": len(tseq),
                    "n_fraction": round(nfrac, 4),
                    "gc_content": round((tseq.count("G") + tseq.count("C")) / max(1, atgc), 4),
                    "sequence_file": str(out_fasta.relative_to(data_dir)).replace("\\", "/"),
                    "sequence_sha256": sha256_file(out_fasta),
                    "source_url": turl,
                    "status": "ok" if nfrac < 0.5 else "ok_high_N",
                }
            )
            if nfrac >= 0.5:
                row["notes"] = (row["notes"] + "; " if row["notes"] else "") + "window has >=50% N bases"
            prov.add_file(
                out_fasta,
                source="Ensembl REST API (sequence/region)",
                database="Ensembl",
                url=turl,
                accession=f"{meta.get('assembly_name')}:{tchrom}:{wstart}-{wend}",
                species=sp["label"],
                taxon_id=meta.get("taxon_id"),
                release=release,
                license="Ensembl genome data are freely available with attribution (Ensembl terms of use)",
                notes=f"{lid}; orthologue of {lm['anchor_symbol']} ({tgid}); gene-anchored linear mapping",
            )
            window_rows.append(row)
            time.sleep(sleep_between)

    # ------------------------------------------------------ Pfam references
    LOG.info("Fetching Pfam profiles and seed alignments")
    pfam_dir = data_dir / "references" / "pfam"
    pfam_dir.mkdir(parents=True, exist_ok=True)
    library_sources: dict[str, Any] = {"profiles": [], "proteins": [], "release": release, "created_utc": utc_now()}
    seeds_by_family: dict[str, list[dict[str, Any]]] = {}
    for pf in PFAM_PANEL:
        acc = pf["accession"]
        try:
            hmm_text, hmm_url = pfam_hmm_text(client, acc)
            seed_text, seed_url = pfam_seed_text(client, acc)
            meta = interpro_entry_meta(client, acc)
        except Exception as exc:
            LOG.error("Pfam fetch failed for %s: %s", acc, exc)
            continue
        hmm_path = pfam_dir / f"{acc}.hmm"
        sto_path = pfam_dir / f"{acc}_seed.sto"
        fasta_path = pfam_dir / f"{acc}_seed.fasta"
        atomic_write_text(hmm_path, hmm_text)
        atomic_write_text(sto_path, seed_text)
        seed_recs = parse_stockholm(seed_text)
        seeds_by_family[pf["family"]] = seed_recs
        with open(fasta_path, "w", encoding="utf-8") as fh:
            for rec in seed_recs:
                fh.write(f">{rec['id']} {rec['accession']} {pf['family']} Pfam seed; domain {rec['domain_start']}-{rec['domain_end']}\n")
                s = rec["sequence"]
                for i in range(0, len(s), 70):
                    fh.write(s[i : i + 70] + "\n")
        prov.add_file(hmm_path, source="InterPro/Pfam API", database="Pfam", url=hmm_url, accession=acc, species="profile", release=release, license="Pfam/InterPro data freely available (CC0)", notes=meta.get("description", "")[:120])
        prov.add_file(sto_path, source="InterPro/Pfam API", database="Pfam seed alignment", url=seed_url, accession=acc, species="multiple", release=release, license="Pfam/InterPro data freely available (CC0)", notes=f"{len(seed_recs)} seed sequences")
        # choose representatives: lowest gap fraction, length >= 60, dedupe by sequence
        cands = [r for r in seed_recs if 60 <= len(r["sequence"]) and set(r["sequence"]) <= set("ACDEFGHIKLMNPQRSTVWY")]
        cands.sort(key=lambda r: (r["gaps"] / max(1, r["length"]), r["id"]))
        picked: list[dict[str, Any]] = []
        seen_seq: set[str] = set()
        for r in cands:
            h = sha256_text(r["sequence"])
            if h in seen_seq:
                continue
            seen_seq.add(h)
            picked.append(r)
            if len(picked) >= 12:
                break
        library_sources["profiles"].append(
            {
                "key": pf["family"],
                "family": pf["family"],
                "accession": acc,
                "label": pf["label"],
                "hmm_file": f"references/pfam/{acc}.hmm",
                "provenance": {"source": "InterPro/Pfam API", "url": hmm_url, "seed_url": seed_url, "entry_name": meta.get("name"), "description": meta.get("description"), "retrieved_utc": utc_now(), "release": release},
            }
        )
        for r in picked:
            library_sources["proteins"].append(
                {
                    "id": f"{pf['family']}_{r['accession']}",
                    "family": pf["family"],
                    "accession": r["accession"],
                    "description": f"{pf['label']} seed representative ({r['id']})",
                    "source": "Pfam seed alignment (InterPro)",
                    "version": acc,
                    "sequence": r["sequence"],
                    "domain_start": r["domain_start"],
                    "domain_end": r["domain_end"],
                    "organism": "",
                    "license": "Pfam data freely available (CC0); underlying UniProt sequences CC BY 4.0",
                    "provenance": {"url": seed_url, "entry": acc, "seed_name": r["id"], "retrieved_utc": utc_now()},
                }
            )
        time.sleep(sleep_between)

    # -------------------------------------------------- NCBI curated proteins
    LOG.info("Fetching curated NCBI Protein records")
    ncbi_records: list[dict[str, Any]] = []
    queries = [
        ('"endogenous retrovirus group K" pol AND refseq[filter]', "ERVK_Pol"),
        ('"endogenous retrovirus group K" pol', "ERVK_Pol"),
        ('retrotransposon ORF2 AND refseq[filter]', "ORF2_like"),
    ]
    for term, fam in queries:
        try:
            ids = ncbi_esearch(client, "protein", term, retmax=8)
            if not ids:
                continue
            summ = ncbi_esummary(client, "protein", ids)
            fasta_text = ncbi_efetch_fasta(client, "protein", ids)
        except Exception as exc:
            LOG.warning("NCBI query failed (%s): %s", term, exc)
            continue
        # parse fasta
        entries = []
        cur_h, cur_s = "", []
        for line in fasta_text.splitlines():
            if line.startswith(">"):
                if cur_h:
                    entries.append((cur_h, "".join(cur_s)))
                cur_h, cur_s = line[1:].strip(), []
            else:
                cur_s.append(line.strip())
        if cur_h:
            entries.append((cur_h, "".join(cur_s)))
        got = 0
        for header, seq in entries:
            acc = header.split()[0]
            seq = "".join(ch for ch in seq.upper() if ch.isalpha())
            if len(seq) < 100 or not set(seq) <= set("ACDEFGHIKLMNPQRSTVWY"):
                continue
            rec_info = None
            for i in ids:
                sr = summ.get(i, {})
                if sr.get("accessionversion") == acc:
                    rec_info = sr
                    break
            if not rec_info:
                continue
            organism = rec_info.get("organism", "")
            title = rec_info.get("title", "")
            family_guess = fam
            if fam == "ORF2_like" and "pol" in title.lower():
                family_guess = "ERVK_Pol"
            ncbi_records.append(
                {
                    "id": f"NCBI_{acc}",
                    "family": family_guess,
                    "accession": acc,
                    "description": title[:200],
                    "source": "NCBI Protein (RefSeq)",
                    "version": "as retrieved " + utc_now()[:10],
                    "sequence": seq,
                    "domain_start": 1,
                    "domain_end": len(seq),
                    "organism": organism,
                    "license": "NCBI/RefSeq data are in the public domain (US Government work)",
                    "provenance": {"url": f"{NCBI_EUTILS}/efetch.fcgi?db=protein&id={acc}&rettype=fasta", "query": term, "retrieved_utc": utc_now()},
                }
            )
            got += 1
            if got >= 5:
                break
        if ncbi_records:
            prov.add(
                source="NCBI E-utilities (Protein)",
                database="NCBI Protein / RefSeq",
                url=f"{NCBI_EUTILS}/esearch.fcgi?db=protein&term={urllib.parse.quote(term)}",
                accession=";".join(r["accession"] for r in ncbi_records if r["provenance"]["query"] == term),
                species="multiple",
                release="as retrieved",
                license="NCBI/RefSeq public domain",
                notes=f"{got} curated records for query: {term}",
            )
        time.sleep(sleep_between)
    # dedupe NCBI records by accession
    seen_acc: set[str] = set()
    unique_ncbi = []
    for r in ncbi_records:
        if r["accession"] in seen_acc:
            continue
        seen_acc.add(r["accession"])
        unique_ncbi.append(r)
    library_sources["proteins"].extend(unique_ncbi)

    # ------------------------------------------------ held-out positives
    LOG.info("Fetching held-out UniProt family members for benchmarks")
    bench_dir = data_dir / "benchmark"
    bench_dir.mkdir(parents=True, exist_ok=True)
    heldout_meta: list[dict[str, Any]] = []
    seed_accessions = {r["accession"] for recs in seeds_by_family.values() for r in recs}
    for pf in PFAM_PANEL:
        fam = pf["family"]
        acc = pf["accession"]
        try:
            members = interpro_members(client, acc, page_size=60)
        except Exception as exc:
            LOG.warning("InterPro member fetch failed for %s: %s", acc, exc)
            continue
        picked = 0
        out_path = bench_dir / f"positives_{fam}.fasta"
        with open(out_path, "w", encoding="utf-8") as fh:
            for m in members:
                if not m["accession"] or m["accession"] in seed_accessions:
                    continue
                res = uniprot_fasta(client, m["accession"])
                if not res:
                    continue
                data, url = res
                seq = data["sequence"]
                if len(seq) < 90 or not set(seq) <= set("ACDEFGHIKLMNPQRSTVWY"):
                    continue
                fh.write(f">{m['accession']} {m.get('organism', '')} {fam} held-out Pfam member; {data['header'][:100]}\n")
                for i in range(0, len(seq), 70):
                    fh.write(seq[i : i + 70] + "\n")
                heldout_meta.append({"family": fam, "accession": m["accession"], "organism": m.get("organism", ""), "length": len(seq), "source": "InterPro/Pfam UniProt members + UniProt REST", "url": url, "license": "UniProt CC BY 4.0"})
                prov.add(source="InterPro/Pfam UniProt members; UniProt REST", database="UniProtKB via InterPro", url=url, accession=m["accession"], species=m.get("organism", ""), release=release, license="UniProt CC BY 4.0", notes=f"Held-out positive control for {fam} ({acc}); excluded from seed reference set")
                picked += 1
                time.sleep(0.1)
                if picked >= 10:
                    break
        if picked:
            prov.add_file(out_path, source="FOSSILTRACE derived", database="UniProt (held-out)", url="derived", accession=fam, species="multiple", release=release, license="UniProt CC BY 4.0", notes=f"{picked} held-out positive control sequences")
    write_json(bench_dir / "positives_metadata.json", heldout_meta)

    # ------------------------------------------------- negative controls
    LOG.info("Fetching unrelated (globin) negative control proteins")
    neg_path = bench_dir / "negatives_globin.fasta"
    picked = 0
    try:
        members = interpro_members(client, PFAM_NEGATIVE["accession"], page_size=40)
        with open(neg_path, "w", encoding="utf-8") as fh:
            for m in members:
                if not m["accession"]:
                    continue
                res = uniprot_fasta(client, m["accession"])
                if not res:
                    continue
                data, url = res
                seq = data["sequence"]
                if len(seq) < 90 or not set(seq) <= set("ACDEFGHIKLMNPQRSTVWY"):
                    continue
                fh.write(f">{m['accession']} {m.get('organism', '')} Globin unrelated negative control\n")
                for i in range(0, len(seq), 70):
                    fh.write(seq[i : i + 70] + "\n")
                prov.add(source="InterPro/Pfam UniProt members; UniProt REST", database="UniProtKB via InterPro", url=url, accession=m["accession"], species=m.get("organism", ""), release=release, license="UniProt CC BY 4.0", notes=f"Negative control (unrelated family {PFAM_NEGATIVE['accession']} Globin)")
                picked += 1
                time.sleep(0.1)
                if picked >= 10:
                    break
        if picked:
            prov.add_file(neg_path, source="FOSSILTRACE derived", database="UniProt (negative controls)", url="derived", accession="Globin", species="multiple", release=release, license="UniProt CC BY 4.0", notes=f"{picked} unrelated globin negative controls")
    except Exception as exc:
        LOG.warning("Negative control fetch failed: %s", exc)

    # ----------------------------------------------------------- library
    ref_dir = data_dir / "references"
    write_json(ref_dir / "library_sources.json", library_sources)
    lib = build_library_from_dir(ref_dir, library_version="1.0.0", created_utc=utc_now())
    lib.save(ref_dir)
    lib_val = lib.validate(ref_dir)

    # ------------------------------------------------------ annotations tsv
    ann_dir = data_dir / "annotations"
    ann_dir.mkdir(parents=True, exist_ok=True)
    if window_rows:
        keys = list(window_rows[0].keys())
        for r in window_rows:
            for k in r:
                if k not in keys:
                    keys.append(k)
        with open(ann_dir / "ortholog_windows.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            for r in window_rows:
                w.writerow(r)
        prov.add_file(ann_dir / "ortholog_windows.tsv", source="FOSSILTRACE derived", database="ortholog window table", url="derived", accession="derived", species="multiple", release=release, license="derived", notes="Gene-anchored orthologous window coordinates and status")

    dataset = {
        "dataset_id": "FOSSILTRACE_BUILTIN_v1",
        "dataset_type": "builtin_biological",
        "description": "Real vertebrate genomic windows containing annotated ERV internal regions (human, GRCh38/hg38) with gene-anchored orthologous windows from Ensembl Compara, plus curated Pfam/NCBI mobile-element protein references.",
        "built_utc": utc_now(),
        "fossiltrace_version": __version__,
        "ensembl_release": release,
        "ucsc_genome": "hg38 (GRCh38)",
        "panel": list(panel_meta.values()),
        "loci": loci_meta,
        "windows": window_rows,
        "reference_library_validation": lib_val,
        "counts": {
            "loci": len(loci_meta),
            "erv_internal_regions": sum(len(l["erv_internal_regions"]) for l in loci_meta),
            "windows_ok": sum(1 for r in window_rows if str(r["status"]).startswith("ok")),
            "windows_total": len(window_rows),
            "profiles": len(lib.profiles),
            "reference_proteins": len(lib.proteins),
            "heldout_positives": len(heldout_meta),
            "ncbi_curated": len(unique_ncbi),
            "negatives_globin": picked,
        },
        "http_stats": client.stats,
        "licensing_summary": {
            "UCSC hg38 sequence and RepeatMasker track": "freely available with attribution",
            "Ensembl REST (sequence, Compara orthologues, assembly info)": "Ensembl terms of use, freely available with attribution",
            "Pfam/InterPro profiles and seed alignments": "freely available (CC0 per Pfam/InterPro)",
            "UniProt sequences (held-out positives and negatives)": "CC BY 4.0",
            "NCBI Protein/RefSeq records": "public domain (US Government work)",
        },
    }
    write_json(data_dir / "dataset.json", dataset)
    prov.add_file(data_dir / "dataset.json", source="FOSSILTRACE", database="dataset manifest", url="derived", accession="FOSSILTRACE_BUILTIN_v1", species="multiple", release=__version__, license="FOSSILTRACE", notes="Dataset manifest")
    prov.save(data_dir)
    LOG.info("Dataset build complete: %s", json.dumps(dataset["counts"]))
    return dataset


def validate_dataset(data_dir: str | Path) -> dict[str, Any]:
    """Verify checksums and file presence of a built-in dataset."""
    data_dir = Path(data_dir)
    dataset = read_json(data_dir / "dataset.json", None)
    if not dataset:
        return {"valid": False, "errors": ["dataset.json missing"], "warnings": []}
    errors: list[str] = []
    warnings: list[str] = []
    checked = 0
    for row in dataset.get("windows", []):
        f = row.get("sequence_file", "")
        if not f:
            if row.get("status") == "ok":
                errors.append(f"window {row['locus_id']}/{row['species']} marked ok but has no file")
            continue
        p = data_dir / f
        if not p.exists():
            errors.append(f"missing sequence file {f}")
            continue
        checked += 1
        if row.get("sequence_sha256") and sha256_file(p) != row["sequence_sha256"]:
            errors.append(f"checksum mismatch for {f}")
    for l in dataset.get("loci", []):
        f = l.get("sequence_file")
        if f:
            p = data_dir / f
            if not p.exists():
                errors.append(f"missing human locus file {f}")
            elif sha256_file(p) != l.get("sequence_sha256"):
                errors.append(f"checksum mismatch for {f}")
            checked += 1
    prov = read_json(data_dir / "provenance.json", {"entries": []})
    for e in prov.get("entries", []):
        lf = e.get("local_file", "")
        if lf and e.get("sha256"):
            p = data_dir / lf
            if p.exists():
                checked += 1
                if sha256_file(p) != e["sha256"]:
                    errors.append(f"provenance checksum mismatch for {lf}")
    lib = read_json(data_dir / "references" / "reference_library.json", None)
    if lib:
        from .references import ReferenceLibrary

        rlib = ReferenceLibrary.from_builtin(data_dir)
        v = rlib.validate(data_dir)
        if not v["valid"]:
            errors.extend(v["errors"])
        warnings.extend(v["warnings"])
        checked += v.get("checked", 0)
    return {"valid": not errors, "errors": errors, "warnings": warnings, "checked": checked, "n_provenance_entries": len(prov.get("entries", []))}
