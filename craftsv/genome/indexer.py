"""
Genome index builder.

Scans the reference genome once and writes TSV files of candidate sites
for each mechanism type. The placement coordinator reads these TSVs at
simulation time; individual mechanism steps receive the pre-selected
candidate from the coordinator and are pass-throughs only.

Index directory layout
----------------------
    index_dir/
        manifest.json       — genome path, build, timestamp, checksums
        en_sites.tsv        — EN endonuclease candidate sites
        element_pairs.tsv   — homologous element pairs for NAHR  [stub]
        repeat_loci.tsv     — repeat loci for tandem expansion   [stub]

Coordinates
-----------
All positions are 0-based (BED convention), matching FastaGenome.fetch().
For a 6-mer motif at position p: fetch(chrom, p, p+6).
"""

from __future__ import annotations

import csv
import hashlib
import json
import datetime
from pathlib import Path
from typing import Iterator

from craftsv.genome.loader import FastaGenome
from craftsv.models.genomic import MotifSite, Strand


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

_EN_MOTIF         = "TTTTAA"
_EN_MOTIF_RC      = "TTAAAA"   # reverse complement; found on + strand ⟹ − strand hit
_EN_MOTIF_LEN     = 6
_EN_MAX_DEGENERACY_DEFAULT = 2

_EN_SITES_FILE      = "en_sites.tsv"
_ELEMENT_PAIRS_FILE = "element_pairs.tsv"
_REPEAT_LOCI_FILE   = "repeat_loci.tsv"
_MANIFEST_FILE      = "manifest.json"

_EN_SITES_HEADER      = ["chrom", "position", "strand", "motif_match", "degeneracy", "score"]
_ELEMENT_PAIRS_HEADER = ["chrom_a", "start_a", "end_a", "chrom_b", "start_b", "end_b",
                          "element_type", "homology_score"]
_REPEAT_LOCI_HEADER   = ["chrom", "start", "end", "repeat_class", "motif", "copy_count"]


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def build_index(
    genome:             FastaGenome,
    index_dir:          str | Path,
    *,
    en_max_degeneracy:  int  = _EN_MAX_DEGENERACY_DEFAULT,
    force:              bool = False,
) -> Path:
    """Scan the genome and write index TSVs to *index_dir*.

    Parameters
    ----------
    genome:
        Loaded reference genome (FastaGenome).
    index_dir:
        Directory to write TSV files and manifest into. Created if absent.
    en_max_degeneracy:
        Maximum number of mismatches from TTTTAA accepted as a valid EN site.
        0 = exact only; default 2.
    force:
        If True, rebuild even when a fresh index already exists.

    Returns
    -------
    Path
        The resolved index directory path.
    """
    index_dir = Path(index_dir)
    index_dir.mkdir(parents=True, exist_ok=True)

    if not force and index_is_fresh(genome, index_dir):
        return index_dir

    file_meta: dict[str, dict] = {}

    # EN sites
    en_path = index_dir / _EN_SITES_FILE
    n_en = _write_tsv(
        en_path,
        _EN_SITES_HEADER,
        _iter_en_sites(genome, en_max_degeneracy),
    )
    file_meta[_EN_SITES_FILE] = {
        "checksum": _sha256(en_path),
        "records":  n_en,
    }

    # Element pairs — stub (empty TSV with header)
    ep_path = index_dir / _ELEMENT_PAIRS_FILE
    _write_tsv(ep_path, _ELEMENT_PAIRS_HEADER, iter([]))
    file_meta[_ELEMENT_PAIRS_FILE] = {
        "checksum": _sha256(ep_path),
        "records":  0,
    }

    # Repeat loci — stub (empty TSV with header)
    rl_path = index_dir / _REPEAT_LOCI_FILE
    _write_tsv(rl_path, _REPEAT_LOCI_HEADER, iter([]))
    file_meta[_REPEAT_LOCI_FILE] = {
        "checksum": _sha256(rl_path),
        "records":  0,
    }

    # Manifest
    manifest = {
        "genome_path":        str(genome.path.resolve()),
        "genome_build":       genome.build.value,
        "created_at":         datetime.datetime.utcnow().isoformat(timespec="seconds") + "Z",
        "en_max_degeneracy":  en_max_degeneracy,
        "files":              file_meta,
    }
    (index_dir / _MANIFEST_FILE).write_text(
        json.dumps(manifest, indent=2) + "\n",
        encoding="utf-8",
    )

    return index_dir


def index_is_fresh(genome: FastaGenome, index_dir: str | Path) -> bool:
    """Return True if *index_dir* contains a valid, up-to-date index for *genome*.

    Checks that the manifest exists, the genome path matches, and all TSV
    file checksums match what the manifest recorded.
    """
    index_dir = Path(index_dir)
    manifest_path = index_dir / _MANIFEST_FILE
    if not manifest_path.exists():
        return False

    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError):
        return False

    if manifest.get("genome_path") != str(genome.path.resolve()):
        return False

    for filename, meta in manifest.get("files", {}).items():
        fpath = index_dir / filename
        if not fpath.exists():
            return False
        if _sha256(fpath) != meta.get("checksum"):
            return False

    return True


def load_en_sites(index_dir: str | Path) -> list[MotifSite]:
    """Load EN candidate sites from a pre-built index directory.

    Returns a list of MotifSite objects ordered as they appear in the TSV
    (chromosome file order, then position ascending within each chromosome).
    """
    index_dir = Path(index_dir)
    path = index_dir / _EN_SITES_FILE
    if not path.exists():
        raise FileNotFoundError(f"EN sites index not found: {path}")

    sites: list[MotifSite] = []
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            sites.append(MotifSite(
                chrom       = row["chrom"],
                position    = int(row["position"]),
                strand      = Strand(row["strand"]),
                motif_match = row["motif_match"],
                degeneracy  = int(row["degeneracy"]),
                score       = float(row["score"]),
            ))
    return sites


# ---------------------------------------------------------------------------
# EN site scanning
# ---------------------------------------------------------------------------

def _iter_en_sites(
    genome:          FastaGenome,
    max_degeneracy:  int,
) -> Iterator[dict]:
    """Yield one dict per EN candidate site across all chromosomes."""
    motif_len = _EN_MOTIF_LEN
    for chrom in genome.chromosomes:
        chrom_len = genome.chromosome_length(chrom)
        if chrom_len < motif_len:
            continue
        seq = genome.fetch(chrom, 0, chrom_len)

        for pos in range(chrom_len - motif_len + 1):
            window = seq[pos : pos + motif_len]

            # + strand: compare window directly to TTTTAA
            deg_plus = _mismatch_count(window, _EN_MOTIF)
            if deg_plus <= max_degeneracy:
                yield {
                    "chrom":       chrom,
                    "position":    pos,
                    "strand":      "+",
                    "motif_match": window,
                    "degeneracy":  deg_plus,
                    "score":       round(1.0 - deg_plus / motif_len, 4),
                }

            # − strand: TTAAAA on + strand corresponds to TTTTAA on − strand
            deg_minus = _mismatch_count(window, _EN_MOTIF_RC)
            if deg_minus <= max_degeneracy:
                yield {
                    "chrom":       chrom,
                    "position":    pos,
                    "strand":      "-",
                    "motif_match": window,
                    "degeneracy":  deg_minus,
                    "score":       round(1.0 - deg_minus / motif_len, 4),
                }


def _mismatch_count(seq: str, ref: str) -> int:
    """Count positions where seq and ref differ (same length assumed)."""
    return sum(a != b for a, b in zip(seq, ref))


# ---------------------------------------------------------------------------
# IO helpers
# ---------------------------------------------------------------------------

def _write_tsv(
    path:    Path,
    header:  list[str],
    rows:    Iterator[dict],
) -> int:
    """Write *rows* as a tab-separated file with *header*. Returns row count."""
    count = 0
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=header, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
            count += 1
    return count


def _sha256(path: Path) -> str:
    """Return hex SHA-256 digest of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
