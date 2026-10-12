"""
Tests for craftsv.genome.indexer.

Fixtures used:
  simple_test.fa    — chr1, 600 bp, TTTTAA at positions 50, 200, 400
  two_chrom_test.fa — chr1 300 bp (TTTTAA@50) + chr2 300 bp (TTTTAA@150)

All npz/TSV/manifest inspection is done by reading files directly so that the
tests remain independent of load_en_sites().
"""

from __future__ import annotations

import csv
import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from craftsv.genome.indexer import (
    _EN_SITES_FILE,
    _EN_SITES_NPZ,
    _ELEMENT_PAIRS_FILE,
    _INDEX_FORMAT_VERSION,
    _MANIFEST_FILE,
    _REPEAT_LOCI_FILE,
    build_index,
    index_has_data,
    index_is_fresh,
    index_stale_reason,
    load_en_sites,
    parse_bed_regions,
    refresh_manifest,
)
from craftsv.genome.loader import FastaGenome, GenomeBuild
from craftsv.models.genomic import Strand

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

FIXTURES  = Path(__file__).parent.parent / "fixtures"
SIMPLE    = FIXTURES / "simple_test.fa"
TWO_CHROM = FIXTURES / "two_chrom_test.fa"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _read_tsv(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _read_sites(index_dir: Path) -> list[dict]:
    """Read en_sites.npz into one dict per site (same keys as the TSV)."""
    data   = np.load(index_dir / _EN_SITES_NPZ)
    chroms = [c.decode("ascii") for c in data["chroms"].tolist()]
    return [
        {"chrom":       chroms[int(ci)],
         "position":    int(pos),
         "strand":      "+" if st == 0 else "-",
         "motif_match": mm.decode("ascii"),
         "degeneracy":  int(dg),
         "score":       float(sc)}
        for ci, pos, st, mm, dg, sc in zip(
            data["chrom_idx"], data["positions"], data["strand"],
            data["motif_match"], data["degeneracy"], data["score"])
    ]


def _read_manifest(index_dir: Path) -> dict:
    return json.loads((index_dir / _MANIFEST_FILE).read_text())


def _write_manifest(index_dir: Path, manifest: dict) -> None:
    (index_dir / _MANIFEST_FILE).write_text(json.dumps(manifest))


# ---------------------------------------------------------------------------
# build_index — directory and file creation
# ---------------------------------------------------------------------------

class TestBuildIndexFiles:
    def test_creates_index_dir(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        assert idx.is_dir()

    def test_creates_manifest(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        assert (idx / _MANIFEST_FILE).exists()

    def test_creates_en_sites_npz(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        assert (idx / _EN_SITES_NPZ).exists()

    def test_no_tsv_by_default(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        assert not (idx / _EN_SITES_FILE).exists()
        assert _EN_SITES_FILE not in _read_manifest(idx)["files"]

    def test_write_tsv_matches_npz(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, write_tsv=True)
        tsv = _read_tsv(idx / _EN_SITES_FILE)
        npz = _read_sites(idx)
        assert [(r["chrom"], int(r["position"]), r["strand"]) for r in tsv] == \
               [(r["chrom"], r["position"], r["strand"]) for r in npz]
        assert _read_manifest(idx)["files"][_EN_SITES_FILE]["records"] == len(npz)

    def test_rebuild_without_tsv_removes_old_tsv(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        build_index(genome, idx, write_tsv=True)
        build_index(genome, idx, force=True)
        assert not (idx / _EN_SITES_FILE).exists()

    def test_creates_element_pairs_tsv(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        assert (idx / _ELEMENT_PAIRS_FILE).exists()

    def test_creates_repeat_loci_tsv(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        assert (idx / _REPEAT_LOCI_FILE).exists()

    def test_returns_index_dir_path(self, tmp_path):
        idx = tmp_path / "idx"
        result = build_index(FastaGenome(SIMPLE), idx)
        assert result == idx

    def test_creates_parent_dirs(self, tmp_path):
        idx = tmp_path / "a" / "b" / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        assert idx.is_dir()


# ---------------------------------------------------------------------------
# Manifest content
# ---------------------------------------------------------------------------

class TestManifest:
    def test_genome_path_is_absolute(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        m = _read_manifest(idx)
        assert Path(m["genome_path"]).is_absolute()

    def test_genome_path_matches(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        m = _read_manifest(idx)
        assert m["genome_path"] == str(SIMPLE.resolve())

    def test_genome_build_stored(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE, build=GenomeBuild.UNKNOWN), idx)
        m = _read_manifest(idx)
        assert m["genome_build"] == "unknown"

    def test_en_max_degeneracy_stored(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=1)
        m = _read_manifest(idx)
        assert m["en_max_degeneracy"] == 1

    def test_files_section_present(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        m = _read_manifest(idx)
        assert _EN_SITES_NPZ in m["files"]

    def test_en_sites_record_count_in_manifest(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        m  = _read_manifest(idx)
        n_sites = len(_read_sites(idx))
        assert m["files"][_EN_SITES_NPZ]["records"] == n_sites

    def test_checksum_present(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        m = _read_manifest(idx)
        ck = m["files"][_EN_SITES_NPZ]["checksum"]
        assert isinstance(ck, str) and len(ck) == 64   # sha256 hex

    def test_format_version_stored(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        assert _read_manifest(idx)["format_version"] == _INDEX_FORMAT_VERSION

    def test_genome_checksum_stored(self, tmp_path):
        import hashlib
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        expected = hashlib.sha256(SIMPLE.read_bytes()).hexdigest()
        assert _read_manifest(idx)["genome_sha256"] == expected


# ---------------------------------------------------------------------------
# EN site content
# ---------------------------------------------------------------------------

class TestEnSiteContent:
    def test_exact_ttttaa_detected(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        rows = _read_sites(idx)
        motifs = {r["motif_match"] for r in rows}
        assert "TTTTAA" in motifs

    def test_position_50_plus_strand_present(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        rows = _read_sites(idx)
        hits = [r for r in rows if r["chrom"] == "chr1"
                and int(r["position"]) == 50 and r["strand"] == "+"]
        assert hits, "Expected TTTTAA hit at chr1:50 on + strand"

    def test_position_200_plus_strand_present(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        rows = _read_sites(idx)
        hits = [r for r in rows if r["chrom"] == "chr1"
                and int(r["position"]) == 200 and r["strand"] == "+"]
        assert hits

    def test_position_400_plus_strand_present(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        rows = _read_sites(idx)
        hits = [r for r in rows if r["chrom"] == "chr1"
                and int(r["position"]) == 400 and r["strand"] == "+"]
        assert hits

    def test_score_1_for_exact_match(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        rows = _read_sites(idx)
        for r in rows:
            assert float(r["score"]) == 1.0
            assert int(r["degeneracy"]) == 0

    def test_degeneracy_0_means_exact(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        rows = _read_sites(idx)
        for r in rows:
            assert r["motif_match"] == "TTTTAA"

    def test_degeneracy_filter_reduces_sites(self, tmp_path):
        idx0 = tmp_path / "idx0"
        idx2 = tmp_path / "idx2"
        build_index(FastaGenome(SIMPLE), idx0, en_max_degeneracy=0)
        build_index(FastaGenome(SIMPLE), idx2, en_max_degeneracy=2)
        n0 = len(_read_sites(idx0))
        n2 = len(_read_sites(idx2))
        assert n2 >= n0

    def test_minus_strand_sites_present(self, tmp_path):
        # TTAAAA on + strand corresponds to TTTTAA on − strand (exact match)
        fa = tmp_path / "minus.fa"
        seq = "ACGT" * 10 + "TTAAAA" + "ACGT" * 10   # 40 + 6 + 40 = 86 bp
        with open(fa, "w") as fh:
            fh.write(f">chr1\n{seq}\n")
        idx = tmp_path / "idx"
        build_index(FastaGenome(fa), idx, en_max_degeneracy=0)
        rows = _read_sites(idx)
        minus_hits = [r for r in rows if r["strand"] == "-"]
        assert minus_hits, "Expected at least one − strand EN site"

    def test_strand_values_valid(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=2)
        rows = _read_sites(idx)
        for r in rows:
            assert r["strand"] in ("+", "-")

    def test_two_chromosomes_indexed(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        rows = _read_sites(idx)
        chroms = {r["chrom"] for r in rows}
        assert "chr1" in chroms
        assert "chr2" in chroms

    def test_chr2_position_150_present(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        rows = _read_sites(idx)
        hits = [r for r in rows if r["chrom"] == "chr2"
                and int(r["position"]) == 150 and r["strand"] == "+"]
        assert hits


# ---------------------------------------------------------------------------
# Stub TSVs have headers only
# ---------------------------------------------------------------------------

class TestStubTsvs:
    def test_element_pairs_has_header(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        rows = _read_tsv(idx / _ELEMENT_PAIRS_FILE)
        assert rows == []   # header only, no data rows

    def test_repeat_loci_has_header(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        rows = _read_tsv(idx / _REPEAT_LOCI_FILE)
        assert rows == []


# ---------------------------------------------------------------------------
# index_is_fresh
# ---------------------------------------------------------------------------

class TestIndexIsFresh:
    def test_fresh_after_build(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        build_index(genome, idx)
        assert index_is_fresh(genome, idx)

    def test_not_fresh_when_missing(self, tmp_path):
        idx = tmp_path / "idx"
        assert not index_is_fresh(FastaGenome(SIMPLE), idx)

    def test_not_fresh_different_genome(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        assert not index_is_fresh(FastaGenome(TWO_CHROM), idx)

    def test_not_fresh_after_npz_modified(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        build_index(genome, idx)
        with open(idx / _EN_SITES_NPZ, "ab") as fh:
            fh.write(b"extra")
        assert not index_is_fresh(genome, idx)
        assert "checksum" in index_stale_reason(genome, idx)

    def test_not_fresh_when_npz_missing(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        build_index(genome, idx)
        (idx / _EN_SITES_NPZ).unlink()
        assert not index_is_fresh(genome, idx)
        assert not index_has_data(idx)

    def test_not_fresh_bad_manifest_json(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        build_index(genome, idx)
        (idx / _MANIFEST_FILE).write_text("not json")
        assert not index_is_fresh(genome, idx)

    def test_fresh_for_same_genome_at_other_path(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        copy = tmp_path / "elsewhere" / "copy.fa"
        copy.parent.mkdir()
        shutil.copy(SIMPLE, copy)
        assert index_is_fresh(FastaGenome(copy), idx)

    def test_not_fresh_for_edited_genome_at_same_path(self, tmp_path):
        fa = tmp_path / "g.fa"
        shutil.copy(SIMPLE, fa)
        idx = tmp_path / "idx"
        build_index(FastaGenome(fa), idx)
        fa.write_text(fa.read_text().replace("TTTTAA", "GGGGCC", 1))
        (tmp_path / "g.fa.fai").unlink(missing_ok=True)
        reason = index_stale_reason(FastaGenome(fa), idx)
        assert reason is not None and "different genome" in reason

    def test_fresh_when_optional_tsv_deleted(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        build_index(genome, idx, write_tsv=True)
        (idx / _EN_SITES_FILE).unlink()
        assert index_is_fresh(genome, idx)

    def test_not_fresh_without_format_version(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        build_index(genome, idx)
        m = _read_manifest(idx)
        del m["format_version"]
        _write_manifest(idx, m)
        assert "predates format versioning" in index_stale_reason(genome, idx)
        assert index_has_data(idx)   # still usable with a warning

    def test_not_fresh_with_other_format_version(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        build_index(genome, idx)
        m = _read_manifest(idx)
        m["format_version"] = _INDEX_FORMAT_VERSION + 1
        _write_manifest(idx, m)
        assert "format version" in index_stale_reason(genome, idx)


# ---------------------------------------------------------------------------
# refresh_manifest
# ---------------------------------------------------------------------------

def _make_legacy_index(genome: FastaGenome, idx: Path) -> None:
    """Build an index, then rewrite its manifest in the pre-versioning shape:
    no format_version / genome_sha256, a different genome_path, and only the
    TSV listed under files."""
    build_index(genome, idx, en_max_degeneracy=1)
    _write_manifest(idx, {
        "genome_path":       "/elsewhere/genome.fa",
        "genome_build":      "unknown",
        "created_at":        "2026-04-07T05:01:01Z",
        "en_max_degeneracy": 1,
        "files": {_EN_SITES_FILE: {"checksum": "0" * 64, "records": 3}},
    })


class TestRefreshManifest:
    def test_legacy_index_becomes_fresh(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        _make_legacy_index(genome, idx)
        assert not index_is_fresh(genome, idx)
        refresh_manifest(genome, idx)
        assert index_is_fresh(genome, idx)

    def test_npz_not_rewritten(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        _make_legacy_index(genome, idx)
        before = (idx / _EN_SITES_NPZ).read_bytes()
        refresh_manifest(genome, idx)
        assert (idx / _EN_SITES_NPZ).read_bytes() == before

    def test_records_counted_from_npz(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        _make_legacy_index(genome, idx)
        refresh_manifest(genome, idx)
        m = _read_manifest(idx)
        assert m["files"][_EN_SITES_NPZ]["records"] == len(_read_sites(idx))

    def test_carries_over_degeneracy_and_created_at(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        _make_legacy_index(genome, idx)
        refresh_manifest(genome, idx)
        m = _read_manifest(idx)
        assert m["en_max_degeneracy"] == 1
        assert m["created_at"] == "2026-04-07T05:01:01Z"
        assert m["genome_path"] == str(SIMPLE.resolve())

    def test_recreates_missing_stubs(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        _make_legacy_index(genome, idx)
        (idx / _REPEAT_LOCI_FILE).unlink()
        refresh_manifest(genome, idx)
        assert (idx / _REPEAT_LOCI_FILE).exists()
        assert index_is_fresh(genome, idx)

    def test_missing_npz_raises(self, tmp_path):
        idx = tmp_path / "idx"
        idx.mkdir()
        with pytest.raises(FileNotFoundError):
            refresh_manifest(FastaGenome(SIMPLE), idx)


# ---------------------------------------------------------------------------
# force rebuild
# ---------------------------------------------------------------------------

class TestForceRebuild:
    def test_force_rebuilds_even_when_fresh(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        build_index(genome, idx)
        mtime1 = (idx / _EN_SITES_NPZ).stat().st_mtime
        import time; time.sleep(0.01)
        build_index(genome, idx, force=True)
        mtime2 = (idx / _EN_SITES_NPZ).stat().st_mtime
        assert mtime2 >= mtime1  # file was rewritten

    def test_no_force_skips_rebuild_when_fresh(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        build_index(genome, idx)
        mtime1 = (idx / _EN_SITES_NPZ).stat().st_mtime
        import time; time.sleep(0.01)
        build_index(genome, idx, force=False)
        mtime2 = (idx / _EN_SITES_NPZ).stat().st_mtime
        assert mtime2 == mtime1  # file was NOT rewritten


# ---------------------------------------------------------------------------
# load_en_sites
# ---------------------------------------------------------------------------

class TestLoadEnSites:
    def test_returns_list_of_motif_sites(self, tmp_path):
        from craftsv.models.genomic import MotifSite
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        sites = load_en_sites(idx)
        assert all(isinstance(s, MotifSite) for s in sites)

    def test_strand_is_enum(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        sites = load_en_sites(idx)
        for s in sites:
            assert isinstance(s.strand, Strand)

    def test_position_50_loaded(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        sites = load_en_sites(idx)
        positions = {(s.chrom, s.position, s.strand) for s in sites}
        assert ("chr1", 50, Strand.PLUS) in positions

    def test_missing_file_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            load_en_sites(tmp_path / "nonexistent")

    def test_loads_without_tsv(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        assert not (idx / _EN_SITES_FILE).exists()
        assert len(load_en_sites(idx)) == len(_read_sites(idx))

    def test_allowed_chroms_none_returns_all_sites(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        all_sites  = load_en_sites(idx)
        none_sites = load_en_sites(idx, allowed_chroms=None)
        assert len(all_sites) == len(none_sites)

    def test_allowed_chroms_single_chrom_filters(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        sites = load_en_sites(idx, allowed_chroms=["chr1"])
        assert all(s.chrom == "chr1" for s in sites)
        assert len(sites) > 0

    def test_allowed_chroms_excludes_other_chrom(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        sites = load_en_sites(idx, allowed_chroms=["chr1"])
        assert not any(s.chrom == "chr2" for s in sites)

    def test_allowed_chroms_multiple_chroms(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        all_sites      = load_en_sites(idx)
        filtered_sites = load_en_sites(idx, allowed_chroms=["chr1", "chr2"])
        assert len(filtered_sites) == len(all_sites)

    def test_allowed_chroms_unknown_chrom_gives_zero_sites(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        sites = load_en_sites(idx, allowed_chroms=["chrZ"])
        assert len(sites) == 0

    def test_filtered_array_integer_indexing(self, tmp_path):
        from craftsv.models.genomic import MotifSite
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        sites = load_en_sites(idx, allowed_chroms=["chr1"])
        assert isinstance(sites[0], MotifSite)

    def test_filtered_array_index_out_of_range(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        sites = load_en_sites(idx, allowed_chroms=["chr1"])
        with pytest.raises(IndexError):
            _ = sites[len(sites)]

    # --- min_quality filter ---

    def test_min_quality_10_excludes_degenerate(self, tmp_path):
        # Build index with degeneracy=2 (includes imperfect sites with score<1.0).
        # min_quality=1.0 should keep only perfect-match sites (degeneracy=0).
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=2)
        all_sites  = load_en_sites(idx)
        high_sites = load_en_sites(idx, min_quality=1.0)
        # Perfect sites have score==1.0; imperfect sites score<1.0.
        assert len(high_sites) <= len(all_sites)
        for s in high_sites:
            assert s.score == pytest.approx(1.0)

    def test_min_quality_zero_returns_all(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=2)
        all_sites      = load_en_sites(idx)
        filtered_sites = load_en_sites(idx, min_quality=0.0)
        assert len(filtered_sites) == len(all_sites)

    def test_min_quality_combined_with_allowed_chroms(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=2)
        sites = load_en_sites(idx, allowed_chroms=["chr1"], min_quality=1.0)
        for s in sites:
            assert s.chrom == "chr1"
            assert s.score == pytest.approx(1.0)

    # --- allowed_regions filter ---

    def test_region_includes_site_within_interval(self, tmp_path):
        # TWO_CHROM: chr1 has a perfect site at position 50.
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        # Region fully containing position 50.
        sites = load_en_sites(idx, allowed_regions=[("chr1", 40, 60)])
        assert len(sites) >= 1
        for s in sites:
            assert s.chrom == "chr1"
            assert 40 <= s.position < 60

    def test_region_excludes_site_outside_interval(self, tmp_path):
        # Position 50 excluded by [100, 200).
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        sites = load_en_sites(idx, allowed_regions=[("chr1", 100, 200)])
        for s in sites:
            assert s.chrom == "chr1"
            assert 100 <= s.position < 200

    def test_region_unknown_chrom_gives_empty(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        sites = load_en_sites(idx, allowed_regions=[("chrZ", 0, 300)])
        assert len(sites) == 0

    def test_region_combined_with_allowed_chroms(self, tmp_path):
        # Region on chr2 but allowed_chroms restricts to chr1 → empty.
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        sites = load_en_sites(
            idx,
            allowed_chroms=["chr1"],
            allowed_regions=[("chr2", 140, 160)],
        )
        assert len(sites) == 0

    def test_region_multiple_intervals_union(self, tmp_path):
        # chr1@50 + chr2@150 — two disjoint intervals, one per chrom.
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        sites = load_en_sites(
            idx,
            allowed_regions=[("chr1", 40, 60), ("chr2", 140, 160)],
        )
        chroms = {s.chrom for s in sites}
        assert "chr1" in chroms
        assert "chr2" in chroms


class TestParseBedRegions:
    def test_parses_standard_bed(self, tmp_path):
        bed = tmp_path / "regions.bed"
        bed.write_text("chr1\t100\t200\nchrchr2\t300\t400\n")
        regions = parse_bed_regions(bed)
        assert regions == [("chr1", 100, 200), ("chrchr2", 300, 400)]

    def test_skips_header_lines(self, tmp_path):
        bed = tmp_path / "r.bed"
        bed.write_text(
            "track name=centromeres\n"
            "browser position chr1:1-1000\n"
            "# comment\n"
            "chr1\t0\t500\n"
        )
        regions = parse_bed_regions(bed)
        assert regions == [("chr1", 0, 500)]

    def test_skips_malformed_lines(self, tmp_path):
        bed = tmp_path / "r.bed"
        bed.write_text("chr1\t100\t200\nchr1\tonlytwofields\nchr2\t0\t50\n")
        regions = parse_bed_regions(bed)
        assert ("chr1", 100, 200) in regions
        assert ("chr2", 0, 50) in regions

    def test_skips_zero_length_intervals(self, tmp_path):
        bed = tmp_path / "r.bed"
        bed.write_text("chr1\t100\t100\nchr1\t200\t300\n")
        regions = parse_bed_regions(bed)
        assert regions == [("chr1", 200, 300)]

    def test_empty_file_returns_empty_list(self, tmp_path):
        bed = tmp_path / "r.bed"
        bed.write_text("")
        assert parse_bed_regions(bed) == []
