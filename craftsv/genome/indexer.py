"""
Genome index builder.

Scans the reference genome once and writes candidate-site files for each
mechanism type.  The placement coordinator reads these at simulation time;
individual mechanism steps receive the pre-selected candidate from the
coordinator and never call scanning functions directly.

Index directory layout
----------------------
    index_dir/
        manifest.json       — genome path, build, timestamp, TSV checksums
        en_sites.tsv        — EN endonuclease candidate sites  (human-readable)
        en_sites.npz        — compressed numpy archive  (fast-load path)
        element_pairs.tsv   — homologous element pairs for NAHR  [stub]
        repeat_loci.tsv     — repeat loci for tandem expansion   [stub]

Fast-load path
--------------
en_sites.npz stores six named arrays (positions, chrom_idx, strand,
degeneracy, score, motif_match) plus a chroms string array.  It is written
by build_index() alongside the TSV.  load_en_sites() returns an EnSiteArray
backed by the npz; if the npz is absent or older than the TSV it is
regenerated automatically (one-time, logged at WARNING level).

EnSiteArray materialises MotifSite objects on demand via __getitem__.
RandomSelector (coordinator.py) uses lazy Fisher-Yates to draw indices
without shuffling all 34M upfront — only ~10 MotifSite objects are ever
created per run.

Coordinates
-----------
All positions are 0-based (BED convention), matching FastaGenome.fetch().
"""

from __future__ import annotations

import array as _array
import csv
import hashlib
import json
import logging
import datetime
from pathlib import Path
from typing import Iterator

import numpy as np

from craftsv.genome.loader import FastaGenome
from craftsv.models.genomic import MotifSite, RepeatLocus, Strand

_log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

_EN_MOTIF         = "TTTTAA"
_EN_MOTIF_RC      = "TTAAAA"
_EN_MOTIF_LEN     = 6
_EN_MAX_DEGENERACY_DEFAULT = 2

_EN_SITES_FILE      = "en_sites.tsv"
_EN_SITES_NPZ       = "en_sites.npz"
_ELEMENT_PAIRS_FILE = "element_pairs.tsv"
_REPEAT_LOCI_FILE   = "repeat_loci.tsv"
_MANIFEST_FILE      = "manifest.json"

_EN_SITES_HEADER      = ["chrom", "position", "strand", "motif_match", "degeneracy", "score"]
_ELEMENT_PAIRS_HEADER = ["chrom_a", "start_a", "end_a", "chrom_b", "start_b", "end_b",
                          "element_type", "homology_score"]
_REPEAT_LOCI_HEADER   = ["chrom", "start", "end", "repeat_class", "motif", "copy_count"]


# ---------------------------------------------------------------------------
# EnSiteArray — numpy-backed EN site container
# ---------------------------------------------------------------------------

class EnSiteArray:
    """Numpy-backed EN site array.

    Loaded from a compressed npz archive.  MotifSite objects are materialised
    on demand via __getitem__ — avoiding upfront creation of tens of millions
    of Python objects.

    Supports len(), integer indexing, and iteration (creates a MotifSite per
    element — fine for small test fixtures; for large arrays use
    RandomSelector's lazy-index path instead).
    """

    def __init__(self, index_dir: Path) -> None:
        data = np.load(index_dir / _EN_SITES_NPZ)
        self._positions   = data["positions"]    # uint32
        self._chrom_idx   = data["chrom_idx"]    # uint16
        self._strand      = data["strand"]       # uint8: 0='+', 1='-'
        self._degeneracy  = data["degeneracy"]   # uint8
        self._score       = data["score"]        # float32
        self._motif_match = data["motif_match"]  # S6 fixed bytes
        self._chroms      = [c.decode("ascii") for c in data["chroms"].tolist()]
        self._n           = len(self._positions)

    def __len__(self) -> int:
        return self._n

    def __getitem__(self, idx: int) -> MotifSite:
        if idx < 0 or idx >= self._n:
            raise IndexError(f"EnSiteArray index {idx} out of range [0, {self._n})")
        return MotifSite(
            chrom       = self._chroms[int(self._chrom_idx[idx])],
            position    = int(self._positions[idx]),
            strand      = Strand("+" if self._strand[idx] == 0 else "-"),
            motif_match = self._motif_match[idx].decode("ascii"),
            degeneracy  = int(self._degeneracy[idx]),
            score       = float(self._score[idx]),
        )

    def __iter__(self):
        for i in range(self._n):
            yield self[i]


class FilteredEnSiteArray:
    """A filtered view of an EnSiteArray.

    Accepts a pre-computed array of valid positions (indices into the base
    EnSiteArray) so that any combination of filters (chromosome whitelist,
    minimum quality score, etc.) can be composed in ``load_en_sites`` using
    numpy boolean masks before a single ``np.where`` call.

    No MotifSite objects are materialised during filtering.  The resulting
    view behaves identically to EnSiteArray for len(), integer indexing,
    and iteration.
    """

    def __init__(self, base: EnSiteArray, valid: np.ndarray) -> None:
        self._base  = base
        self._valid = valid          # dtype intp, indices into base
        self._n     = len(valid)

    def __len__(self) -> int:
        return self._n

    def __getitem__(self, idx: int) -> MotifSite:
        if idx < 0 or idx >= self._n:
            raise IndexError(
                f"FilteredEnSiteArray index {idx} out of range [0, {self._n})"
            )
        return self._base[int(self._valid[idx])]

    def __iter__(self):
        for i in range(self._n):
            yield self[i]


# ---------------------------------------------------------------------------
# RepeatLocusArray — numpy-backed TR catalog container
# ---------------------------------------------------------------------------

class RepeatLocusArray:
    """Numpy-backed tandem-repeat locus array.

    Loaded from a slim TR catalog TSV (output of prepare_tr_catalog.py).
    RepeatLocus objects are materialised on demand via __getitem__ — the
    numeric fields are stored as compact numpy arrays and motifs as a Python
    list (variable length; cannot go into numpy).

    Pre-computed index arrays (expansion_indices, contraction_indices) allow
    the placement coordinator to draw from the correct directional pool without
    any per-draw filtering:

      expansion pool  — loci where pop_max > ref_copies
                        (headroom to add copies; new_copies sampled from
                         Uniform[ref_copies, pop_max])
      contraction pool — loci where pop_min < ref_copies
                        (headroom to remove copies; new_copies sampled from
                         Uniform[pop_min, ref_copies])

    A locus can appear in both pools; the placement coordinator's interval
    reservation (min_sv_distance window) prevents the same genomic locus from
    being selected for both an expansion and a contraction in the same run.
    """

    def __init__(
        self,
        chrom_idx:   np.ndarray,    # uint16
        start:       np.ndarray,    # int32
        end:         np.ndarray,    # int32
        ref_copies:  np.ndarray,    # float32
        pop_min:     np.ndarray,    # float32
        pop_max:     np.ndarray,    # float32
        motifs:      list[str],
        chrom_names: list[str],
    ) -> None:
        self._chrom_idx   = chrom_idx
        self._start       = start
        self._end         = end
        self._ref_copies  = ref_copies
        self._pop_min     = pop_min
        self._pop_max     = pop_max
        self._motifs      = motifs
        self._chroms      = chrom_names
        self._n           = len(start)

        # Motif lengths as a numpy array — needed for pool filtering.
        motif_lens = np.array([len(m) for m in motifs], dtype=np.int32)

        # Pre-compute directional pool indices.  These are computed once here
        # and reused every time the coordinator builds its RandomSelectors.
        #
        # Pool membership requires that the maximum possible delta produces at
        # least 1 bp of sequence change.  Without this guard, loci where
        # (pop_max - ref_copies) * motif_length < 1 can never produce a real
        # insertion (floor rounds to 0), and similarly for contractions.
        exp_delta    = (pop_max - ref_copies).astype(np.float64) * motif_lens
        con_delta    = (ref_copies - pop_min).astype(np.float64) * motif_lens
        self._expansion_idx   = np.where(
            (pop_max > ref_copies) & (exp_delta >= 1.0)
        )[0]
        self._contraction_idx = np.where(
            (pop_min < ref_copies) & (con_delta >= 1.0)
        )[0]

    # --- size / accessors ---------------------------------------------------

    def __len__(self) -> int:
        return self._n

    def __getitem__(self, idx: int) -> RepeatLocus:
        if idx < 0 or idx >= self._n:
            raise IndexError(f"RepeatLocusArray index {idx} out of range [0, {self._n})")
        return RepeatLocus(
            chrom      = self._chroms[int(self._chrom_idx[idx])],
            start      = int(self._start[idx]),
            end        = int(self._end[idx]),
            motif      = self._motifs[idx],
            ref_copies = float(self._ref_copies[idx]),
            pop_min    = float(self._pop_min[idx]),
            pop_max    = float(self._pop_max[idx]),
        )

    def __iter__(self):
        for i in range(self._n):
            yield self[i]

    @property
    def expansion_indices(self) -> np.ndarray:
        """Indices of loci eligible for copy-number expansion (pop_max > ref_copies)."""
        return self._expansion_idx

    @property
    def contraction_indices(self) -> np.ndarray:
        """Indices of loci eligible for copy-number contraction (pop_min < ref_copies)."""
        return self._contraction_idx


class FilteredRepeatLocusArray:
    """A chromosome-filtered view of a RepeatLocusArray.

    Accepts a pre-computed array of valid positions (indices into the base
    RepeatLocusArray) so that the chromosome whitelist filter is applied once
    at load time rather than on every candidate draw.

    The expansion_indices and contraction_indices properties return indices
    into *this* filtered view (not the base array).
    """

    def __init__(self, base: RepeatLocusArray, valid: np.ndarray) -> None:
        self._base  = base
        self._valid = valid   # dtype intp, indices into base
        self._n     = len(valid)

        # Build boolean masks over the full base array, then index into them.
        # This is O(len(base)) with numpy ops — avoids materialising Python
        # sets or lists for the expansion/contraction index arrays.
        exp_in_base = np.zeros(len(base), dtype=bool)
        exp_in_base[base._expansion_idx] = True
        self._expansion_idx = np.where(exp_in_base[valid])[0].astype(np.intp)

        con_in_base = np.zeros(len(base), dtype=bool)
        con_in_base[base._contraction_idx] = True
        self._contraction_idx = np.where(con_in_base[valid])[0].astype(np.intp)

    def __len__(self) -> int:
        return self._n

    def __getitem__(self, idx: int) -> RepeatLocus:
        if idx < 0 or idx >= self._n:
            raise IndexError(
                f"FilteredRepeatLocusArray index {idx} out of range [0, {self._n})"
            )
        return self._base[int(self._valid[idx])]

    def __iter__(self):
        for i in range(self._n):
            yield self[i]

    @property
    def expansion_indices(self) -> np.ndarray:
        return self._expansion_idx

    @property
    def contraction_indices(self) -> np.ndarray:
        return self._contraction_idx


def parse_tr_catalog(
    path: str | Path,
    *,
    allowed_chroms: list[str] | None = None,
) -> "RepeatLocusArray | FilteredRepeatLocusArray":
    """Parse a slim TR catalog TSV (output of prepare_tr_catalog.py) into a
    RepeatLocusArray.

    The slim TSV has 7 tab-separated columns (with header):
      chrom, start, end, motif, ref_copies, pop_min_copies, pop_max_copies

    Numeric fields are stored as compact numpy arrays; motifs are kept in a
    Python list (variable length strings cannot go into numpy).  The full
    catalog (~6M rows / 206 MB) parses in ~5 seconds.

    Parameters
    ----------
    path:
        Path to the slim TR catalog TSV (plain text; gzip not supported since
        this file is pre-processed from the raw BED by prepare_tr_catalog.py).
    allowed_chroms:
        If provided, only loci on these chromosomes are included in the
        returned array.  Applied as a post-load filter using a boolean mask —
        no RepeatLocus objects are materialised during filtering.

    Returns
    -------
    RepeatLocusArray or FilteredRepeatLocusArray
        The loaded array, optionally filtered by chromosome.
    """
    import array as _arr

    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"TR catalog not found: {path}")

    chrom_map: dict[str, int] = {}
    chrom_idx_buf  = _arr.array("H")   # uint16 (2 bytes)
    start_buf      = _arr.array("i")   # int32  (4 bytes; "l" is 8 bytes on Linux 64-bit)
    end_buf        = _arr.array("i")   # int32
    ref_copies_buf = _arr.array("f")   # float32 (4 bytes)
    pop_min_buf    = _arr.array("f")
    pop_max_buf    = _arr.array("f")
    motifs: list[str] = []

    with open(path) as fh:
        next(fh)   # skip header
        for line in fh:
            parts = line.split("\t")
            chrom   = parts[0]
            start   = int(parts[1])
            end     = int(parts[2])
            motif   = parts[3]
            ref_c   = float(parts[4])
            pop_min = float(parts[5])
            pop_max = float(parts[6])

            if chrom not in chrom_map:
                chrom_map[chrom] = len(chrom_map)

            chrom_idx_buf.append(chrom_map[chrom])
            start_buf.append(start)
            end_buf.append(end)
            ref_copies_buf.append(ref_c)
            pop_min_buf.append(pop_min)
            pop_max_buf.append(pop_max)
            motifs.append(motif)

    chrom_names = [None] * len(chrom_map)
    for name, idx in chrom_map.items():
        chrom_names[idx] = name

    array = RepeatLocusArray(
        chrom_idx   = np.frombuffer(chrom_idx_buf,  dtype=np.uint16).copy(),
        start       = np.frombuffer(start_buf,      dtype=np.int32).copy(),
        end         = np.frombuffer(end_buf,        dtype=np.int32).copy(),
        ref_copies  = np.frombuffer(ref_copies_buf, dtype=np.float32).copy(),
        pop_min     = np.frombuffer(pop_min_buf,    dtype=np.float32).copy(),
        pop_max     = np.frombuffer(pop_max_buf,    dtype=np.float32).copy(),
        motifs      = motifs,
        chrom_names = chrom_names,
    )

    if allowed_chroms is None:
        return array

    # Apply chromosome filter: build a boolean mask over the base array,
    # then materialise a FilteredRepeatLocusArray.  No RepeatLocus objects
    # are created during this step.
    allowed_set = frozenset(allowed_chroms)
    allowed_idx = np.array(
        [i for i, c in enumerate(array._chroms) if c in allowed_set],
        dtype=np.uint16,
    )
    if len(allowed_idx) == 0:
        mask = np.zeros(len(array._chrom_idx), dtype=bool)
    else:
        mask = np.isin(array._chrom_idx, allowed_idx)

    return FilteredRepeatLocusArray(array, np.where(mask)[0])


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
    """Scan the genome and write index files to *index_dir*.

    Writes en_sites.tsv (human-readable) and en_sites.npz (fast-load) in a
    single streaming pass over the genome.

    Parameters
    ----------
    genome:
        Loaded reference genome (FastaGenome).
    index_dir:
        Directory to write files into. Created if absent.
    en_max_degeneracy:
        Maximum mismatches from TTTTAA accepted as a valid EN site (default 2).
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

    # EN sites — TSV + npz in one pass
    en_path = index_dir / _EN_SITES_FILE
    n_en = _write_en_sites(en_path, index_dir / _EN_SITES_NPZ,
                           _iter_en_sites(genome, en_max_degeneracy))
    file_meta[_EN_SITES_FILE] = {"checksum": _sha256(en_path), "records": n_en}

    # Element pairs — stub
    ep_path = index_dir / _ELEMENT_PAIRS_FILE
    _write_tsv(ep_path, _ELEMENT_PAIRS_HEADER, iter([]))
    file_meta[_ELEMENT_PAIRS_FILE] = {"checksum": _sha256(ep_path), "records": 0}

    # Repeat loci — stub
    rl_path = index_dir / _REPEAT_LOCI_FILE
    _write_tsv(rl_path, _REPEAT_LOCI_HEADER, iter([]))
    file_meta[_REPEAT_LOCI_FILE] = {"checksum": _sha256(rl_path), "records": 0}

    # Manifest (covers TSV files only; npz is derived)
    manifest = {
        "genome_path":        str(genome.path.resolve()),
        "genome_build":       genome.build.value,
        "created_at":         datetime.datetime.utcnow().isoformat(timespec="seconds") + "Z",
        "en_max_degeneracy":  en_max_degeneracy,
        "files":              file_meta,
    }
    (index_dir / _MANIFEST_FILE).write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )

    return index_dir


def index_is_fresh(genome: FastaGenome, index_dir: str | Path) -> bool:
    """Return True if *index_dir* has a valid, up-to-date index for *genome*."""
    index_dir     = Path(index_dir)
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


def index_has_data(index_dir: str | Path) -> bool:
    """Return True if *index_dir* contains an index (regardless of freshness).

    Used to decide whether to warn-and-proceed vs. build from scratch when
    the genome path recorded in the manifest does not match the current config.
    """
    index_dir = Path(index_dir)
    return (
        (index_dir / _MANIFEST_FILE).exists()
        and (index_dir / _EN_SITES_FILE).exists()
    )


def index_stored_genome_path(index_dir: str | Path) -> str | None:
    """Return the genome path stored in the index manifest, or None."""
    try:
        manifest = json.loads(
            (Path(index_dir) / _MANIFEST_FILE).read_text(encoding="utf-8")
        )
        return manifest.get("genome_path")
    except (json.JSONDecodeError, OSError):
        return None


def parse_bed_regions(bed_path: str | Path) -> list[tuple[str, int, int]]:
    """Parse a BED file and return a list of (chrom, start, end) tuples.

    Coordinates are 0-based half-open (standard BED convention).  Header
    lines starting with ``track``, ``browser``, or ``#`` are skipped.
    Lines with fewer than 3 fields are skipped silently.
    """
    regions: list[tuple[str, int, int]] = []
    with open(bed_path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith(("#", "track", "browser")):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                continue
            chrom = fields[0]
            try:
                start = int(fields[1])
                end   = int(fields[2])
            except ValueError:
                continue
            if end > start:
                regions.append((chrom, start, end))
    return regions


def load_en_sites(
    index_dir: str | Path,
    *,
    allowed_chroms:  list[str] | None = None,
    min_quality:     float | None = None,
    allowed_regions: list[tuple[str, int, int]] | None = None,
) -> "EnSiteArray | FilteredEnSiteArray":
    """Load EN candidate sites from a pre-built index directory.

    Returns an EnSiteArray (or FilteredEnSiteArray when any filter is active)
    backed by en_sites.npz.  If the npz is absent or older than the TSV it is
    regenerated automatically (one-time operation, logged at WARNING).

    All active filters are combined with AND logic into a single boolean mask
    before a single ``np.where`` call — no MotifSite objects are materialised
    during filtering.

    Parameters
    ----------
    index_dir:
        Path to a built genome index directory.
    allowed_chroms:
        If provided, only sites on these chromosomes are included.  Names
        must match the FASTA sequence headers exactly (e.g. ``"chr1"``).
        ``None`` includes all chromosomes.
    min_quality:
        Minimum EN site quality score [0.0, 1.0].  Score is computed as
        ``1 - degeneracy / motif_length`` (perfect TTTTAA = 1.0, one
        mismatch ≈ 0.833, two mismatches ≈ 0.667).  ``None`` includes all
        sites regardless of score.
    allowed_regions:
        List of ``(chrom, start, end)`` tuples (0-based half-open, BED
        convention).  Only EN sites whose position falls within at least one
        interval are included.  Parse from a BED file with
        :func:`parse_bed_regions`.  ``None`` applies no region filter.
    """
    index_dir = Path(index_dir)
    tsv_path  = index_dir / _EN_SITES_FILE
    npz_path  = index_dir / _EN_SITES_NPZ

    if not tsv_path.exists():
        raise FileNotFoundError(f"EN sites index not found: {tsv_path}")

    # Regenerate npz if missing or stale.
    needs_build = not npz_path.exists()
    if not needs_build:
        try:
            needs_build = tsv_path.stat().st_mtime > npz_path.stat().st_mtime
        except OSError:
            needs_build = True

    if needs_build:
        _log.warning(
            "en_sites.npz missing or stale — rebuilding from TSV "
            "(one-time; subsequent loads will be fast)."
        )
        _tsv_to_npz(tsv_path, npz_path)

    array = EnSiteArray(index_dir)

    if allowed_chroms is None and min_quality is None and allowed_regions is None:
        return array

    # Build a combined boolean mask then materialise valid indices once.
    mask = np.ones(len(array._positions), dtype=bool)

    if allowed_chroms is not None:
        allowed_set = frozenset(allowed_chroms)
        allowed_idx = np.array(
            [i for i, c in enumerate(array._chroms) if c in allowed_set],
            dtype=np.uint16,
        )
        if len(allowed_idx) == 0:
            mask[:] = False
        else:
            mask &= np.isin(array._chrom_idx, allowed_idx)

    if min_quality is not None:
        mask &= array._score >= min_quality

    if allowed_regions is not None:
        # Group intervals by chrom_idx to avoid repeated name→index lookups.
        chrom_to_idx: dict[str, int] = {
            c: i for i, c in enumerate(array._chroms)
        }
        # Build union mask across all intervals.
        region_mask = np.zeros(len(array._positions), dtype=bool)
        for chrom, start, end in allowed_regions:
            ci = chrom_to_idx.get(chrom)
            if ci is None:
                continue
            region_mask |= (
                (array._chrom_idx == np.uint16(ci))
                & (array._positions >= np.uint32(start))
                & (array._positions <  np.uint32(end))
            )
        mask &= region_mask

    return FilteredEnSiteArray(array, np.where(mask)[0])


# ---------------------------------------------------------------------------
# EN site scanning
# ---------------------------------------------------------------------------

def _iter_en_sites(genome: FastaGenome, max_degeneracy: int) -> Iterator[dict]:
    """Yield one dict per EN candidate site across all chromosomes."""
    motif_len = _EN_MOTIF_LEN
    for chrom in genome.chromosomes:
        chrom_len = genome.chromosome_length(chrom)
        if chrom_len < motif_len:
            continue
        seq = genome.fetch(chrom, 0, chrom_len)
        for pos in range(chrom_len - motif_len + 1):
            window = seq[pos : pos + motif_len]
            deg_plus = _mismatch_count(window, _EN_MOTIF)
            if deg_plus <= max_degeneracy:
                yield {"chrom": chrom, "position": pos, "strand": "+",
                       "motif_match": window, "degeneracy": deg_plus,
                       "score": round(1.0 - deg_plus / motif_len, 4)}
            deg_minus = _mismatch_count(window, _EN_MOTIF_RC)
            if deg_minus <= max_degeneracy:
                yield {"chrom": chrom, "position": pos, "strand": "-",
                       "motif_match": window, "degeneracy": deg_minus,
                       "score": round(1.0 - deg_minus / motif_len, 4)}


def _mismatch_count(seq: str, ref: str) -> int:
    return sum(a != b for a, b in zip(seq, ref))


# ---------------------------------------------------------------------------
# EN sites writer — TSV + npz in one streaming pass
# ---------------------------------------------------------------------------

def _write_en_sites(tsv_path: Path, npz_path: Path, rows: Iterator[dict]) -> int:
    """Stream *rows* once: write TSV and collect arrays for the npz.

    Uses array.array for memory-efficient collection (~600 MB for 34M sites),
    then converts to numpy and saves compressed.  Returns the record count.
    """
    positions    = _array.array("I")   # uint32
    chrom_idxs   = _array.array("H")   # uint16
    strands      = _array.array("B")   # uint8
    degeneracies = _array.array("B")   # uint8
    scores       = _array.array("f")   # float32
    motif_buf    = bytearray()         # 6 bytes per site
    chrom_list:   list[str]      = []
    chrom_to_idx: dict[str, int] = {}

    with open(tsv_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=_EN_SITES_HEADER,
                                delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
            c = row["chrom"]
            if c not in chrom_to_idx:
                chrom_to_idx[c] = len(chrom_list)
                chrom_list.append(c)
            positions.append(row["position"])
            chrom_idxs.append(chrom_to_idx[c])
            strands.append(0 if row["strand"] == "+" else 1)
            degeneracies.append(row["degeneracy"])
            scores.append(float(row["score"]))
            motif_buf += row["motif_match"].encode("ascii")

    _save_npz(npz_path, chrom_list, positions, chrom_idxs,
              strands, degeneracies, scores, motif_buf)
    return len(positions)


def _tsv_to_npz(tsv_path: Path, npz_path: Path) -> None:
    """Convert an existing TSV to npz (auto-upgrade for old indexes)."""
    positions    = _array.array("I")
    chrom_idxs   = _array.array("H")
    strands      = _array.array("B")
    degeneracies = _array.array("B")
    scores       = _array.array("f")
    motif_buf    = bytearray()
    chrom_list:   list[str]      = []
    chrom_to_idx: dict[str, int] = {}

    with open(tsv_path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            c = row["chrom"]
            if c not in chrom_to_idx:
                chrom_to_idx[c] = len(chrom_list)
                chrom_list.append(c)
            positions.append(int(row["position"]))
            chrom_idxs.append(chrom_to_idx[c])
            strands.append(0 if row["strand"] == "+" else 1)
            degeneracies.append(int(row["degeneracy"]))
            scores.append(float(row["score"]))
            motif_buf += row["motif_match"].encode("ascii")

    _save_npz(npz_path, chrom_list, positions, chrom_idxs,
              strands, degeneracies, scores, motif_buf)


def _save_npz(
    npz_path:     Path,
    chrom_list:   list[str],
    positions:    _array.array,
    chrom_idxs:   _array.array,
    strands:      _array.array,
    degeneracies: _array.array,
    scores:       _array.array,
    motif_buf:    bytearray,
) -> None:
    """Convert collected arrays to numpy and save as a compressed npz."""
    n = len(positions)
    np.savez_compressed(
        npz_path,
        positions   = np.frombuffer(positions,    dtype=np.uint32),
        chrom_idx   = np.frombuffer(chrom_idxs,   dtype=np.uint16),
        strand      = np.frombuffer(strands,      dtype=np.uint8),
        degeneracy  = np.frombuffer(degeneracies, dtype=np.uint8),
        score       = np.frombuffer(scores,       dtype=np.float32),
        motif_match = np.frombuffer(motif_buf,    dtype="S6").reshape(n) if n else np.array([], dtype="S6"),
        chroms      = np.array([c.encode("ascii") for c in chrom_list], dtype="S25"),
    )


# ---------------------------------------------------------------------------
# IO helpers
# ---------------------------------------------------------------------------

def _write_tsv(path: Path, header: list[str], rows: Iterator[dict]) -> int:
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
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
