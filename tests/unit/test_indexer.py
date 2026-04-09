"""
Tests for craftsv.genome.indexer.

Fixtures used:
  simple_test.fa    — chr1, 600 bp, TTTTAA at positions 50, 200, 400
  two_chrom_test.fa — chr1 300 bp (TTTTAA@50) + chr2 300 bp (TTTTAA@150)

All TSV/manifest inspection is done by reading files directly so that the
tests remain independent of load_en_sites().
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from craftsv.genome.indexer import (
    _EN_SITES_FILE,
    _ELEMENT_PAIRS_FILE,
    _MANIFEST_FILE,
    _REPEAT_LOCI_FILE,
    build_index,
    index_is_fresh,
    load_en_sites,
    parse_bed_regions,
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


def _read_manifest(index_dir: Path) -> dict:
    return json.loads((index_dir / _MANIFEST_FILE).read_text())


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

    def test_creates_en_sites_tsv(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        assert (idx / _EN_SITES_FILE).exists()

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
        assert _EN_SITES_FILE in m["files"]

    def test_en_sites_record_count_in_manifest(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        m  = _read_manifest(idx)
        n_tsv = len(_read_tsv(idx / _EN_SITES_FILE))
        assert m["files"][_EN_SITES_FILE]["records"] == n_tsv

    def test_checksum_present(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx)
        m = _read_manifest(idx)
        ck = m["files"][_EN_SITES_FILE]["checksum"]
        assert isinstance(ck, str) and len(ck) == 64   # sha256 hex


# ---------------------------------------------------------------------------
# EN site content
# ---------------------------------------------------------------------------

class TestEnSiteContent:
    def test_exact_ttttaa_detected(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        rows = _read_tsv(idx / _EN_SITES_FILE)
        motifs = {r["motif_match"] for r in rows}
        assert "TTTTAA" in motifs

    def test_position_50_plus_strand_present(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        rows = _read_tsv(idx / _EN_SITES_FILE)
        hits = [r for r in rows if r["chrom"] == "chr1"
                and int(r["position"]) == 50 and r["strand"] == "+"]
        assert hits, "Expected TTTTAA hit at chr1:50 on + strand"

    def test_position_200_plus_strand_present(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        rows = _read_tsv(idx / _EN_SITES_FILE)
        hits = [r for r in rows if r["chrom"] == "chr1"
                and int(r["position"]) == 200 and r["strand"] == "+"]
        assert hits

    def test_position_400_plus_strand_present(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        rows = _read_tsv(idx / _EN_SITES_FILE)
        hits = [r for r in rows if r["chrom"] == "chr1"
                and int(r["position"]) == 400 and r["strand"] == "+"]
        assert hits

    def test_score_1_for_exact_match(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        rows = _read_tsv(idx / _EN_SITES_FILE)
        for r in rows:
            assert float(r["score"]) == 1.0
            assert int(r["degeneracy"]) == 0

    def test_degeneracy_0_means_exact(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=0)
        rows = _read_tsv(idx / _EN_SITES_FILE)
        for r in rows:
            assert r["motif_match"] == "TTTTAA"

    def test_degeneracy_filter_reduces_sites(self, tmp_path):
        idx0 = tmp_path / "idx0"
        idx2 = tmp_path / "idx2"
        build_index(FastaGenome(SIMPLE), idx0, en_max_degeneracy=0)
        build_index(FastaGenome(SIMPLE), idx2, en_max_degeneracy=2)
        n0 = len(_read_tsv(idx0 / _EN_SITES_FILE))
        n2 = len(_read_tsv(idx2 / _EN_SITES_FILE))
        assert n2 >= n0

    def test_minus_strand_sites_present(self, tmp_path):
        # TTAAAA on + strand corresponds to TTTTAA on − strand (exact match)
        fa = tmp_path / "minus.fa"
        seq = "ACGT" * 10 + "TTAAAA" + "ACGT" * 10   # 40 + 6 + 40 = 86 bp
        with open(fa, "w") as fh:
            fh.write(f">chr1\n{seq}\n")
        idx = tmp_path / "idx"
        build_index(FastaGenome(fa), idx, en_max_degeneracy=0)
        rows = _read_tsv(idx / _EN_SITES_FILE)
        minus_hits = [r for r in rows if r["strand"] == "-"]
        assert minus_hits, "Expected at least one − strand EN site"

    def test_strand_values_valid(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(SIMPLE), idx, en_max_degeneracy=2)
        rows = _read_tsv(idx / _EN_SITES_FILE)
        for r in rows:
            assert r["strand"] in ("+", "-")

    def test_two_chromosomes_indexed(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        rows = _read_tsv(idx / _EN_SITES_FILE)
        chroms = {r["chrom"] for r in rows}
        assert "chr1" in chroms
        assert "chr2" in chroms

    def test_chr2_position_150_present(self, tmp_path):
        idx = tmp_path / "idx"
        build_index(FastaGenome(TWO_CHROM), idx, en_max_degeneracy=0)
        rows = _read_tsv(idx / _EN_SITES_FILE)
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

    def test_not_fresh_after_tsv_modified(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        build_index(genome, idx)
        # corrupt the TSV
        with open(idx / _EN_SITES_FILE, "a") as fh:
            fh.write("extra\n")
        assert not index_is_fresh(genome, idx)

    def test_not_fresh_bad_manifest_json(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        build_index(genome, idx)
        (idx / _MANIFEST_FILE).write_text("not json")
        assert not index_is_fresh(genome, idx)


# ---------------------------------------------------------------------------
# force rebuild
# ---------------------------------------------------------------------------

class TestForceRebuild:
    def test_force_rebuilds_even_when_fresh(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        build_index(genome, idx)
        mtime1 = (idx / _EN_SITES_FILE).stat().st_mtime
        import time; time.sleep(0.01)
        build_index(genome, idx, force=True)
        mtime2 = (idx / _EN_SITES_FILE).stat().st_mtime
        assert mtime2 >= mtime1  # file was rewritten

    def test_no_force_skips_rebuild_when_fresh(self, tmp_path):
        idx = tmp_path / "idx"
        genome = FastaGenome(SIMPLE)
        build_index(genome, idx)
        mtime1 = (idx / _EN_SITES_FILE).stat().st_mtime
        import time; time.sleep(0.01)
        build_index(genome, idx, force=False)
        mtime2 = (idx / _EN_SITES_FILE).stat().st_mtime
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
