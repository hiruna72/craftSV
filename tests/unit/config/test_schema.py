"""
Tests for craftsv.config.schema.

GenomeConfig.path_must_exist requires a real path, so tests that touch
GenomeConfig use tmp_path to create a placeholder FASTA file.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from pydantic import ValidationError

from craftsv.config.schema import (
    CraftSVConfig,
    ExplicitEntry,
    GenomeConfig,
    HaplotypeSpec,
    MechanismType,
    OnCapacityExceeded,
    SimpleEntry,
)
from craftsv.genome.loader import GenomeBuild

FIXTURES = Path(__file__).parent.parent.parent / "fixtures"
SIMPLE   = FIXTURES / "simple_test.fa"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _genome_cfg(tmp_path: Path) -> dict:
    fa = tmp_path / "g.fa"
    fa.touch()
    return {"path": str(fa), "build": "unknown", "index_dir": str(tmp_path / "idx")}


_ELEMENT_DB = Path(__file__).parent.parent.parent.parent / "craftsv" / "data" / "element_db"


def _minimal_cfg(tmp_path: Path, svs: list) -> dict:
    return {
        "genome": _genome_cfg(tmp_path),
        "output_dir": str(tmp_path / "out"),
        "element_db": str(_ELEMENT_DB),
        "svs": svs,
    }


# ---------------------------------------------------------------------------
# GenomeConfig
# ---------------------------------------------------------------------------

class TestGenomeConfig:
    def test_valid_construction(self, tmp_path):
        fa = tmp_path / "g.fa"
        fa.touch()
        g = GenomeConfig(path=fa, build=GenomeBuild.UNKNOWN, index_dir=tmp_path / "idx")
        assert g.path == fa

    def test_path_not_found_raises(self, tmp_path):
        with pytest.raises(ValidationError, match="does not exist"):
            GenomeConfig(path=tmp_path / "missing.fa",
                         build=GenomeBuild.UNKNOWN,
                         index_dir=tmp_path / "idx")

    def test_default_build_is_unknown(self, tmp_path):
        fa = tmp_path / "g.fa"; fa.touch()
        g = GenomeConfig(path=fa, index_dir=tmp_path / "idx")
        assert g.build == GenomeBuild.UNKNOWN

    def test_grch38_build_accepted(self, tmp_path):
        fa = tmp_path / "g.fa"; fa.touch()
        g = GenomeConfig(path=fa, build=GenomeBuild.GRCH38, index_dir=tmp_path / "idx")
        assert g.build == GenomeBuild.GRCH38


# ---------------------------------------------------------------------------
# SimpleEntry
# ---------------------------------------------------------------------------

class TestSimpleEntry:
    def test_valid_simple_entry(self):
        e = SimpleEntry(type="retrotransposition_alu", count=10,
                        haplotype="random", subfamily="AluYa5")
        assert e.type == MechanismType.RETROTRANSPOSITION_ALU
        assert e.count == 10
        assert e.haplotype == HaplotypeSpec.RANDOM

    def test_flat_params_collected(self):
        e = SimpleEntry(type="retrotransposition_alu", count=1, subfamily="AluYb8")
        assert e.params["subfamily"] == "AluYb8"

    def test_explicit_params_dict_accepted(self):
        e = SimpleEntry(type="retrotransposition_alu", count=1,
                        params={"subfamily": "AluY"})
        assert e.params["subfamily"] == "AluY"

    def test_flat_and_params_merged(self):
        # flat key + params dict — flat key wins (updates over params)
        e = SimpleEntry(type="retrotransposition_alu", count=1,
                        params={"subfamily": "AluY"}, subfamily="AluYa5")
        assert e.params["subfamily"] == "AluYa5"

    def test_count_must_be_positive(self):
        with pytest.raises(ValidationError):
            SimpleEntry(type="retrotransposition_alu", count=0)

    def test_unknown_mechanism_raises(self):
        with pytest.raises(ValidationError):
            SimpleEntry(type="unknown_mechanism", count=1)

    def test_default_haplotype_is_random(self):
        e = SimpleEntry(type="retrotransposition_alu", count=1)
        assert e.haplotype == HaplotypeSpec.RANDOM

    def test_haplotype_1_accepted(self):
        e = SimpleEntry(type="retrotransposition_alu", count=1, haplotype="1")
        assert e.haplotype == HaplotypeSpec.ONE

    def test_haplotype_2_accepted(self):
        e = SimpleEntry(type="retrotransposition_alu", count=1, haplotype="2")
        assert e.haplotype == HaplotypeSpec.TWO


# ---------------------------------------------------------------------------
# ExplicitEntry
# ---------------------------------------------------------------------------

class TestExplicitEntry:
    def test_valid_explicit_entry(self):
        e = ExplicitEntry(id="craftSV.TPRT.INS.001", type="retrotransposition_alu",
                          haplotype=1, subfamily="AluYa5")
        assert e.id == "craftSV.TPRT.INS.001"
        assert e.haplotype == 1

    def test_flat_params_collected(self):
        e = ExplicitEntry(id="craftSV.TPRT.INS.001", type="retrotransposition_alu",
                          haplotype=1, subfamily="AluYb8")
        assert e.params["subfamily"] == "AluYb8"

    def test_haplotype_3_raises(self):
        with pytest.raises(ValidationError, match="haplotype must be 1 or 2"):
            ExplicitEntry(id="craftSV.TPRT.INS.001", type="retrotransposition_alu",
                          haplotype=3)

    def test_haplotype_0_raises(self):
        with pytest.raises(ValidationError):
            ExplicitEntry(id="craftSV.TPRT.INS.001", type="retrotransposition_alu",
                          haplotype=0)

    def test_bad_id_format_raises(self):
        with pytest.raises(ValidationError, match="craftSV"):
            ExplicitEntry(id="SV001", type="retrotransposition_alu", haplotype=1)

    def test_id_must_have_four_parts(self):
        with pytest.raises(ValidationError):
            ExplicitEntry(id="craftSV.TPRT.INS", type="retrotransposition_alu",
                          haplotype=1)


# ---------------------------------------------------------------------------
# CraftSVConfig
# ---------------------------------------------------------------------------

class TestCraftSVConfig:
    def test_valid_simple_mode(self, tmp_path):
        cfg = CraftSVConfig(**_minimal_cfg(tmp_path, [
            {"type": "retrotransposition_alu", "count": 5, "subfamily": "AluYa5"}
        ]))
        assert len(cfg.svs) == 1
        assert isinstance(cfg.svs[0], SimpleEntry)

    def test_valid_explicit_mode(self, tmp_path):
        cfg = CraftSVConfig(**_minimal_cfg(tmp_path, [
            {"id": "craftSV.TPRT.INS.001", "type": "retrotransposition_alu",
             "haplotype": 1, "subfamily": "AluYa5"}
        ]))
        assert isinstance(cfg.svs[0], ExplicitEntry)

    def test_mixed_mode(self, tmp_path):
        cfg = CraftSVConfig(**_minimal_cfg(tmp_path, [
            {"type": "retrotransposition_alu", "count": 2, "subfamily": "AluYa5"},
            {"id": "craftSV.TPRT.INS.001", "type": "retrotransposition_alu",
             "haplotype": 1, "subfamily": "AluYb8"},
        ]))
        assert isinstance(cfg.svs[0], SimpleEntry)
        assert isinstance(cfg.svs[1], ExplicitEntry)

    def test_duplicate_explicit_ids_raises(self, tmp_path):
        with pytest.raises(ValidationError, match="Duplicate SV id"):
            CraftSVConfig(**_minimal_cfg(tmp_path, [
                {"id": "craftSV.TPRT.INS.001", "type": "retrotransposition_alu",
                 "haplotype": 1},
                {"id": "craftSV.TPRT.INS.001", "type": "retrotransposition_alu",
                 "haplotype": 2},
            ]))

    def test_empty_svs_raises(self, tmp_path):
        with pytest.raises(ValidationError, match="at least one entry"):
            CraftSVConfig(**_minimal_cfg(tmp_path, []))

    def test_default_seed_is_42(self, tmp_path):
        cfg = CraftSVConfig(**_minimal_cfg(tmp_path, [
            {"type": "retrotransposition_alu", "count": 1}
        ]))
        assert cfg.seed == 42

    def test_custom_seed(self, tmp_path):
        d = _minimal_cfg(tmp_path, [{"type": "retrotransposition_alu", "count": 1}])
        d["seed"] = 99
        cfg = CraftSVConfig(**d)
        assert cfg.seed == 99

    def test_default_on_capacity_exceeded(self, tmp_path):
        cfg = CraftSVConfig(**_minimal_cfg(tmp_path, [
            {"type": "retrotransposition_alu", "count": 1}
        ]))
        assert cfg.on_capacity_exceeded == OnCapacityExceeded.REDUCE

    def test_on_capacity_exceeded_fail(self, tmp_path):
        d = _minimal_cfg(tmp_path, [{"type": "retrotransposition_alu", "count": 1}])
        d["on_capacity_exceeded"] = "fail"
        cfg = CraftSVConfig(**d)
        assert cfg.on_capacity_exceeded == OnCapacityExceeded.FAIL

    def test_invalid_on_capacity_exceeded_raises(self, tmp_path):
        d = _minimal_cfg(tmp_path, [{"type": "retrotransposition_alu", "count": 1}])
        d["on_capacity_exceeded"] = "explode"
        with pytest.raises(ValidationError):
            CraftSVConfig(**d)

    def test_tprt_without_element_db_raises(self, tmp_path):
        d = _minimal_cfg(tmp_path, [{"type": "retrotransposition_alu", "count": 1}])
        d.pop("element_db")
        with pytest.raises(ValidationError, match="element_db is required"):
            CraftSVConfig(**d)

    def test_non_tprt_without_element_db_is_ok(self, tmp_path):
        d = _minimal_cfg(tmp_path, [{"type": "nahr_deletion", "count": 1}])
        d.pop("element_db")
        cfg = CraftSVConfig(**d)
        assert cfg.element_db is None

    def test_element_db_nonexistent_path_raises(self, tmp_path):
        d = _minimal_cfg(tmp_path, [{"type": "retrotransposition_alu", "count": 1}])
        d["element_db"] = str(tmp_path / "no_such_dir")
        with pytest.raises(ValidationError, match="element_db path does not exist"):
            CraftSVConfig(**d)

    def test_allowed_chromosomes_defaults_to_none(self, tmp_path):
        cfg = CraftSVConfig(**_minimal_cfg(tmp_path, [
            {"type": "nahr_deletion", "count": 1}
        ]))
        assert cfg.allowed_chromosomes is None

    def test_allowed_chromosomes_accepts_list(self, tmp_path):
        d = _minimal_cfg(tmp_path, [{"type": "nahr_deletion", "count": 1}])
        d["allowed_chromosomes"] = ["chr1", "chrX"]
        cfg = CraftSVConfig(**d)
        assert cfg.allowed_chromosomes == ["chr1", "chrX"]

    def test_allowed_chromosomes_accepts_single_entry(self, tmp_path):
        d = _minimal_cfg(tmp_path, [{"type": "nahr_deletion", "count": 1}])
        d["allowed_chromosomes"] = ["chr1"]
        cfg = CraftSVConfig(**d)
        assert cfg.allowed_chromosomes == ["chr1"]

    def test_min_en_site_quality_defaults_to_none(self, tmp_path):
        cfg = CraftSVConfig(**_minimal_cfg(tmp_path, [
            {"type": "nahr_deletion", "count": 1}
        ]))
        assert cfg.min_en_site_quality is None

    def test_min_en_site_quality_accepts_valid_value(self, tmp_path):
        d = _minimal_cfg(tmp_path, [{"type": "nahr_deletion", "count": 1}])
        d["min_en_site_quality"] = 0.85
        cfg = CraftSVConfig(**d)
        assert cfg.min_en_site_quality == pytest.approx(0.85)

    def test_min_en_site_quality_rejects_above_one(self, tmp_path):
        d = _minimal_cfg(tmp_path, [{"type": "nahr_deletion", "count": 1}])
        d["min_en_site_quality"] = 1.5
        with pytest.raises(ValidationError):
            CraftSVConfig(**d)

    def test_min_en_site_quality_rejects_below_zero(self, tmp_path):
        d = _minimal_cfg(tmp_path, [{"type": "nahr_deletion", "count": 1}])
        d["min_en_site_quality"] = -0.1
        with pytest.raises(ValidationError):
            CraftSVConfig(**d)

    def test_allowed_regions_bed_defaults_to_none(self, tmp_path):
        cfg = CraftSVConfig(**_minimal_cfg(tmp_path, [
            {"type": "nahr_deletion", "count": 1}
        ]))
        assert cfg.allowed_regions_bed is None

    def test_allowed_regions_bed_accepts_existing_file(self, tmp_path):
        bed = tmp_path / "regions.bed"
        bed.write_text("chr1\t0\t1000\n")
        d = _minimal_cfg(tmp_path, [{"type": "nahr_deletion", "count": 1}])
        d["allowed_regions_bed"] = str(bed)
        cfg = CraftSVConfig(**d)
        assert cfg.allowed_regions_bed == bed

    def test_allowed_regions_bed_rejects_missing_file(self, tmp_path):
        d = _minimal_cfg(tmp_path, [{"type": "nahr_deletion", "count": 1}])
        d["allowed_regions_bed"] = str(tmp_path / "no_such.bed")
        with pytest.raises(ValidationError, match="does not exist"):
            CraftSVConfig(**d)
