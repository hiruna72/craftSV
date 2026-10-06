"""
Tests for craftsv.config.parser.
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from craftsv.config.parser import (
    ConfigParseError,
    expand_config,
    load_config,
)
from craftsv.config.schema import (
    CraftSVConfig,
    ExplicitEntry,
    MechanismType,
    SimpleEntry,
)

FIXTURES = Path(__file__).parent.parent.parent / "fixtures"
SIMPLE   = FIXTURES / "simple_test.fa"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _write_config(tmp_path: Path, content: str) -> Path:
    p = tmp_path / "config.yaml"
    p.write_text(content, encoding="utf-8")
    return p


_ELEMENT_DB = Path(__file__).parent.parent.parent.parent / "craftsv" / "data" / "element_db"


def _minimal_yaml(tmp_path: Path, svs_block: str = "") -> Path:
    fa  = tmp_path / "g.fa"; fa.touch()
    idx = tmp_path / "idx"
    svs = svs_block or (
        "  - type: retrotransposition_alu\n"
        "    count: 3\n"
        "    subfamily: AluYa5\n"
    )
    return _write_config(tmp_path, f"""\
genome:
  path: {fa}
  build: unknown
  index_dir: {idx}
element_db: {_ELEMENT_DB}
output_dir: {tmp_path}/out
seed: 7
on_capacity_exceeded: reduce
svs:
{svs}""")


# ---------------------------------------------------------------------------
# load_config
# ---------------------------------------------------------------------------

class TestLoadConfig:
    def test_file_not_found_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            load_config(tmp_path / "missing.yaml")

    def test_malformed_yaml_raises(self, tmp_path):
        p = _write_config(tmp_path, "genome: [\nbad yaml")
        with pytest.raises(ConfigParseError, match="YAML parse error"):
            load_config(p)

    def test_not_a_mapping_raises(self, tmp_path):
        p = _write_config(tmp_path, "- just\n- a\n- list\n")
        with pytest.raises(ConfigParseError):
            load_config(p)

    def test_returns_craftsv_config(self, tmp_path):
        p = _minimal_yaml(tmp_path)
        cfg = load_config(p)
        assert isinstance(cfg, CraftSVConfig)

    def test_seed_loaded(self, tmp_path):
        p = _minimal_yaml(tmp_path)
        assert load_config(p).seed == 7

    def test_simple_entry_loaded(self, tmp_path):
        p = _minimal_yaml(tmp_path)
        cfg = load_config(p)
        assert isinstance(cfg.svs[0], SimpleEntry)
        assert cfg.svs[0].count == 3

    def test_explicit_entry_loaded(self, tmp_path):
        svs = (
            "  - id: craftSV.TPRT.INS.001\n"
            "    type: retrotransposition_alu\n"
            "    haplotype: 1\n"
            "    subfamily: AluYa5\n"
        )
        cfg = load_config(_minimal_yaml(tmp_path, svs))
        assert isinstance(cfg.svs[0], ExplicitEntry)
        assert cfg.svs[0].id == "craftSV.TPRT.INS.001"

    def test_schema_error_raises_config_parse_error(self, tmp_path):
        fa = tmp_path / "g.fa"; fa.touch()
        p = _write_config(tmp_path, f"""\
genome:
  path: {fa}
  build: unknown
  index_dir: {tmp_path}/idx
output_dir: {tmp_path}/out
svs:
  - type: retrotransposition_alu
    count: -1
""")
        with pytest.raises(ConfigParseError, match="validation failed"):
            load_config(p)


# ---------------------------------------------------------------------------
# expand_config
# ---------------------------------------------------------------------------

class TestExpandConfig:
    def _cfg(self, tmp_path, svs_block=""):
        return load_config(_minimal_yaml(tmp_path, svs_block))

    def test_simple_entry_expanded_to_count(self, tmp_path):
        cfg = self._cfg(tmp_path)   # count=3
        entries = expand_config(cfg)
        assert len(entries) == 3

    def test_all_results_are_explicit(self, tmp_path):
        entries = expand_config(self._cfg(tmp_path))
        for e in entries:
            assert isinstance(e, ExplicitEntry)

    def test_ids_are_unique(self, tmp_path):
        entries = expand_config(self._cfg(tmp_path))
        ids = [e.id for e in entries]
        assert len(ids) == len(set(ids))

    def test_id_format_correct(self, tmp_path):
        entries = expand_config(self._cfg(tmp_path))
        for e in entries:
            parts = e.id.split(".")
            assert parts[0] == "craftSV"
            assert len(parts) == 4

    def test_alu_gets_tprt_ins_tag(self, tmp_path):
        entries = expand_config(self._cfg(tmp_path))
        for e in entries:
            assert "TPRT" in e.id
            assert "INS" in e.id

    def test_nahr_deletion_gets_nahr_del_tag(self, tmp_path):
        svs = "  - type: nahr_deletion\n    count: 1\n"
        entries = expand_config(self._cfg(tmp_path, svs))
        assert "NAHR" in entries[0].id
        assert "DEL" in entries[0].id

    def test_params_preserved(self, tmp_path):
        entries = expand_config(self._cfg(tmp_path))
        for e in entries:
            assert e.params["subfamily"] == "AluYa5"

    def test_type_preserved(self, tmp_path):
        entries = expand_config(self._cfg(tmp_path))
        for e in entries:
            assert e.type == MechanismType.RETROTRANSPOSITION_ALU

    def test_haplotype_random_resolved_to_1_or_2(self, tmp_path):
        # count=20 to get statistical coverage
        svs = "  - type: retrotransposition_alu\n    count: 20\n    subfamily: AluYa5\n"
        entries = expand_config(self._cfg(tmp_path, svs), rng=random.Random(0))
        for e in entries:
            assert e.haplotype in (1, 2)

    def test_haplotype_random_produces_both_values(self, tmp_path):
        svs = "  - type: retrotransposition_alu\n    count: 20\n    subfamily: AluYa5\n"
        entries = expand_config(self._cfg(tmp_path, svs), rng=random.Random(0))
        haplotypes = {e.haplotype for e in entries}
        assert haplotypes == {1, 2}

    def test_haplotype_1_not_randomised(self, tmp_path):
        svs = "  - type: retrotransposition_alu\n    count: 5\n    haplotype: '1'\n    subfamily: AluYa5\n"
        entries = expand_config(self._cfg(tmp_path, svs))
        for e in entries:
            assert e.haplotype == 1

    def test_haplotype_2_not_randomised(self, tmp_path):
        svs = "  - type: retrotransposition_alu\n    count: 5\n    haplotype: '2'\n    subfamily: AluYa5\n"
        entries = expand_config(self._cfg(tmp_path, svs))
        for e in entries:
            assert e.haplotype == 2

    def test_explicit_entry_passthrough(self, tmp_path):
        svs = (
            "  - id: craftSV.TPRT.INS.050\n"
            "    type: retrotransposition_alu\n"
            "    haplotype: 2\n"
            "    subfamily: AluYb8\n"
        )
        entries = expand_config(self._cfg(tmp_path, svs))
        assert len(entries) == 1
        assert entries[0].id == "craftSV.TPRT.INS.050"
        assert entries[0].haplotype == 2

    def test_counter_skips_reserved_ids(self, tmp_path):
        # explicit id=001 + simple count=1 → new ID must not be 001
        svs = (
            "  - id: craftSV.TPRT.INS.001\n"
            "    type: retrotransposition_alu\n"
            "    haplotype: 1\n"
            "    subfamily: AluYa5\n"
            "  - type: retrotransposition_alu\n"
            "    count: 1\n"
            "    subfamily: AluYb8\n"
        )
        entries = expand_config(self._cfg(tmp_path, svs))
        new_ids = [e.id for e in entries if e.id != "craftSV.TPRT.INS.001"]
        assert all("001" not in i for i in new_ids)

    def test_seeded_rng_is_deterministic(self, tmp_path):
        cfg = self._cfg(tmp_path)
        e1 = [e.haplotype for e in expand_config(cfg, rng=random.Random(42))]
        e2 = [e.haplotype for e in expand_config(cfg, rng=random.Random(42))]
        assert e1 == e2

    def test_multiple_simple_entries_combined(self, tmp_path):
        svs = (
            "  - type: retrotransposition_alu\n    count: 2\n    subfamily: AluYa5\n"
            "  - type: nahr_deletion\n    count: 3\n"
        )
        entries = expand_config(self._cfg(tmp_path, svs))
        assert len(entries) == 5

    def test_number_padding_three_digits(self, tmp_path):
        svs = "  - type: retrotransposition_alu\n    count: 1\n    subfamily: AluYa5\n"
        entries = expand_config(self._cfg(tmp_path, svs))
        number_part = entries[0].id.split(".")[-1]
        assert len(number_part) == 3

    # --- TR types need a repeat_loci_catalog file to pass schema validation ---

    def _tr_cfg(self, tmp_path: Path, svs_block: str) -> CraftSVConfig:
        fa      = tmp_path / "g.fa";   fa.touch()
        idx     = tmp_path / "idx"
        catalog = tmp_path / "tr.tsv"; catalog.touch()   # must exist; not parsed here
        p = _write_config(tmp_path, f"""\
genome:
  path: {fa}
  build: unknown
  index_dir: {idx}
element_db: {_ELEMENT_DB}
repeat_loci_catalog: {catalog}
output_dir: {tmp_path}/out
seed: 7
svs:
{svs_block}""")
        return load_config(p)

    def test_tr_expansion_gets_trexp_ins_tag(self, tmp_path):
        svs = "  - type: tandem_repeat_expansion\n    count: 1\n"
        entries = expand_config(self._tr_cfg(tmp_path, svs))
        assert entries[0].id.startswith("craftSV.TREXP.INS.")

    def test_tr_contraction_gets_trcon_del_tag(self, tmp_path):
        svs = "  - type: tandem_repeat_contraction\n    count: 1\n"
        entries = expand_config(self._tr_cfg(tmp_path, svs))
        assert entries[0].id.startswith("craftSV.TRCON.DEL.")


class TestRandomIds:
    def _cfg(self, tmp_path, svs_block):
        fa = tmp_path / "g.fa"; fa.touch()
        p = _write_config(tmp_path, f"""\
genome:
  path: {fa}
  build: unknown
  index_dir: {tmp_path}/idx
output_dir: {tmp_path}/out
seed: 7
svs:
{svs_block}""")
        return load_config(p)

    def test_insertion_tag(self, tmp_path):
        entries = expand_config(self._cfg(tmp_path, "  - type: random_insertion\n    count: 2\n"))
        assert [e.id for e in entries] == ["craftSV.RNDINS.INS.001", "craftSV.RNDINS.INS.002"]

    def test_deletion_tag(self, tmp_path):
        entries = expand_config(self._cfg(tmp_path, "  - type: random_deletion\n    count: 1\n"))
        assert entries[0].id == "craftSV.RNDDEL.DEL.001"

    def test_params_survive_expansion(self, tmp_path):
        svs = "  - type: random_insertion\n    count: 1\n    size: [100, 2000]\n    gc: 0.5\n"
        entry = expand_config(self._cfg(tmp_path, svs))[0]
        assert entry.params == {"size": [100, 2000], "gc": 0.5}

    def test_params_round_trip_through_expanded_yaml(self, tmp_path):
        import yaml
        from craftsv.cli import _entries_to_yaml
        svs = "  - type: random_deletion\n    count: 1\n    size: [100, 2000]\n"
        entries = expand_config(self._cfg(tmp_path, svs))
        back = yaml.safe_load(_entries_to_yaml(entries))["svs"][0]
        assert back["id"] == "craftSV.RNDDEL.DEL.001" and back["size"] == [100, 2000]
