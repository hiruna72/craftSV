"""
End-to-end integration test.

Runs the full pipeline from config YAML → place_svs → all export formats,
using simple_test.fa as the reference genome and a mock executor so no
DFAM database is required.

The mock executor returns a deterministic ResolvedSingleLocusSV whose
position mirrors the candidate MotifSite supplied by the coordinator.
This lets the test verify that the coordinator, interval tree, feasibility,
and all three exporters wire together correctly.
"""

from __future__ import annotations

import json
import random
from pathlib import Path
from unittest.mock import MagicMock

import pytest

from craftsv.config.parser import expand_config, load_config
from craftsv.config.validator import validate_config
from craftsv.export.bed_writer import write_bed
from craftsv.export.json_writer import load_json, write_json
from craftsv.export.vcf_writer import write_vcf
from craftsv.genome.indexer import build_index
from craftsv.genome.loader import FastaGenome
from craftsv.mechanisms.executor import MechanismExecutor
from craftsv.mechanisms.registry import OperationRegistry
from craftsv.models.genomic import MotifSite
from craftsv.models.resolved_sv import ResolvedSingleLocusSV, SVType
from craftsv.placement.coordinator import place_svs
from craftsv.placement.feasibility import assess_feasibility

FIXTURES  = Path(__file__).parent.parent / "fixtures"
SIMPLE    = FIXTURES / "simple_test.fa"
TWO_CHROM = FIXTURES / "two_chrom_test.fa"
ELEMENT_DB  = Path(__file__).parent.parent.parent / "craftsv" / "data" / "element_db"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _mock_executor() -> MechanismExecutor:
    """Return a MechanismExecutor whose execute() uses candidate position."""
    executor = MagicMock(spec=MechanismExecutor)
    def _execute(**kwargs):
        site      = kwargs.get("candidate")
        sv_id     = kwargs.get("sv_id", "craftSV.TPRT.INS.001")
        haplotype = kwargs.get("haplotype", 1)
        pos       = site.position if isinstance(site, MotifSite) else 0
        chrom     = site.chrom    if isinstance(site, MotifSite) else "chr1"
        seq       = "TTTTAA" + "GGCC" * 70 + "AAAAAAAAAAAAAAAAAAAAAAAAA" + "TTTTAA"
        return ResolvedSingleLocusSV(
            id=sv_id, haplotype=haplotype,
            sv_type=SVType.INSERTION,
            chrom=chrom, position=pos,
            ref_span=0, sequence=seq,
            metadata={
                "mechanism":       "retrotransposition",
                "element_family":  "SINE/Alu",
                "subfamily":       "AluYa5",
                "tsd_sequence":    "TTTTAA",
                "tsd_length":      6,
                "poly_a_length":   25,
                "truncation":      False,
                "en_site_quality": 1.0,
            },
        )
    executor.execute.side_effect = _execute
    return executor


def _write_config(tmp_path: Path, count: int = 2) -> Path:
    fa    = SIMPLE
    idx   = tmp_path / "idx"
    out   = tmp_path / "out"
    cfg   = tmp_path / "config.yaml"
    cfg.write_text(f"""\
genome:
  path: {fa}
  build: unknown
  index_dir: {idx}
element_db: {ELEMENT_DB}
output_dir: {out}
seed: 42
on_capacity_exceeded: reduce
svs:
  - type: retrotransposition_alu
    count: {count}
    haplotype: random
    subfamily: AluYa5
""", encoding="utf-8")
    return cfg


def _run_pipeline(tmp_path: Path, count: int = 2):
    cfg_path    = _write_config(tmp_path, count)
    config      = load_config(cfg_path)
    rng         = random.Random(config.seed)
    entries     = expand_config(config, rng=random.Random(config.seed))
    validate_config(entries)

    genome      = FastaGenome(SIMPLE)
    index_dir   = Path(config.genome.index_dir)
    build_index(genome, index_dir, en_max_degeneracy=0)

    feasibility = assess_feasibility(entries, index_dir)
    executor    = _mock_executor()
    mechs       = {}   # mock executor ignores mechanism dict content

    from craftsv.config.schema import MechanismType
    mechs[MechanismType.RETROTRANSPOSITION_ALU] = {"mechanism": "retrotransposition_alu"}

    result = place_svs(
        entries=entries, feasibility=feasibility,
        genome=genome, executor=executor, mechanisms=mechs,
        index_dir=index_dir, rng=rng, min_sv_distance=0,
    )

    out_dir  = Path(config.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "craftsv_output.json"
    write_json(result, json_path)

    vcf_path  = out_dir / "truth.vcf"
    write_vcf(json_path, vcf_path)

    bed_base  = out_dir / "truth"
    h1, h2    = write_bed(json_path, bed_base)

    return result, json_path, vcf_path, h1, h2


# ---------------------------------------------------------------------------
# Pipeline smoke test
# ---------------------------------------------------------------------------

class TestEndToEnd:
    def test_at_least_one_sv_placed(self, tmp_path):
        result, *_ = _run_pipeline(tmp_path)
        assert result.n_placed >= 1

    def test_total_equals_requested(self, tmp_path):
        result, *_ = _run_pipeline(tmp_path, count=2)
        assert result.n_placed + result.n_failed == 2

    def test_json_written(self, tmp_path):
        _, json_path, *_ = _run_pipeline(tmp_path)
        assert json_path.exists()

    def test_vcf_written(self, tmp_path):
        _, _, vcf_path, *_ = _run_pipeline(tmp_path)
        assert vcf_path.exists()

    def test_bed_h1_written(self, tmp_path):
        *_, h1, h2 = _run_pipeline(tmp_path)
        assert h1.exists()

    def test_bed_h2_written(self, tmp_path):
        *_, h1, h2 = _run_pipeline(tmp_path)
        assert h2.exists()


# ---------------------------------------------------------------------------
# JSON content
# ---------------------------------------------------------------------------

class TestJsonOutput:
    def test_json_has_svs_key(self, tmp_path):
        _, json_path, *_ = _run_pipeline(tmp_path)
        data = json.loads(json_path.read_text())
        assert "svs" in data

    def test_all_entries_present(self, tmp_path):
        result, json_path, *_ = _run_pipeline(tmp_path, count=2)
        records = load_json(json_path)
        assert len(records) == 2

    def test_placed_status(self, tmp_path):
        result, json_path, *_ = _run_pipeline(tmp_path, count=1)
        records = load_json(json_path)
        placed = [r for r in records if r["status"] == "placed"]
        assert len(placed) == result.n_placed

    def test_failed_status(self, tmp_path):
        # Force a failure by requesting more SVs than EN sites
        result, json_path, *_ = _run_pipeline(tmp_path, count=2)
        records = load_json(json_path)
        failed = [r for r in records if r["status"] == "failed"]
        assert len(failed) == result.n_failed

    def test_placed_record_fields(self, tmp_path):
        _, json_path, *_ = _run_pipeline(tmp_path, count=1)
        records = load_json(json_path)
        placed  = [r for r in records if r["status"] == "placed"]
        assert placed
        r = placed[0]
        assert r["chrom"] == "chr1"
        assert r["sv_type"] == "insertion"
        assert r["sequence"]
        assert r["metadata"]

    def test_failed_record_has_failure_field(self, tmp_path):
        # request more than 3 exact EN sites to guarantee some failures
        result, json_path, *_ = _run_pipeline(tmp_path, count=2)
        records = load_json(json_path)
        for r in records:
            if r["status"] == "failed":
                assert r["failure"] is not None
                assert "reason" in r["failure"]

    def test_ids_are_sorted(self, tmp_path):
        _, json_path, *_ = _run_pipeline(tmp_path, count=2)
        records = load_json(json_path)
        ids = [r["id"] for r in records]
        assert ids == sorted(ids)

    def test_metadata_tsd_sequence(self, tmp_path):
        _, json_path, *_ = _run_pipeline(tmp_path, count=1)
        records = load_json(json_path)
        placed  = [r for r in records if r["status"] == "placed"]
        if placed:
            assert "tsd_sequence" in placed[0]["metadata"]


# ---------------------------------------------------------------------------
# VCF content
# ---------------------------------------------------------------------------

class TestVcfOutput:
    def test_vcf_has_header(self, tmp_path):
        _, _, vcf_path, *_ = _run_pipeline(tmp_path)
        lines = vcf_path.read_text().splitlines()
        assert lines[0].startswith("##fileformat=VCFv")

    def test_vcf_has_column_header(self, tmp_path):
        _, _, vcf_path, *_ = _run_pipeline(tmp_path)
        lines = vcf_path.read_text().splitlines()
        col_line = next(l for l in lines if l.startswith("#CHROM"))
        assert "POS" in col_line
        assert "INFO" in col_line

    def test_vcf_has_data_lines_for_placed(self, tmp_path):
        result, _, vcf_path, *_ = _run_pipeline(tmp_path)
        data_lines = [l for l in vcf_path.read_text().splitlines()
                      if l and not l.startswith("#")]
        assert len(data_lines) == result.n_placed

    def test_vcf_svtype_in_info(self, tmp_path):
        _, _, vcf_path, *_ = _run_pipeline(tmp_path, count=1)
        data_lines = [l for l in vcf_path.read_text().splitlines()
                      if l and not l.startswith("#")]
        if data_lines:
            assert "SVTYPE=INS" in data_lines[0]

    def test_vcf_phased_genotype(self, tmp_path):
        _, _, vcf_path, *_ = _run_pipeline(tmp_path, count=1)
        data_lines = [l for l in vcf_path.read_text().splitlines()
                      if l and not l.startswith("#")]
        if data_lines:
            gt = data_lines[0].split("\t")[-1]
            assert gt in ("1|0", "0|1")

    def test_vcf_full_sequence_alt(self, tmp_path):
        # When a sequence is available (all placed SVs), ALT must be a real
        # sequence — not a symbolic allele such as <INS:ME:ALU>.
        cfg_path    = _write_config(tmp_path, count=1)
        config      = load_config(cfg_path)
        rng         = random.Random(config.seed)
        entries     = expand_config(config, rng=rng)
        genome      = FastaGenome(SIMPLE)
        index_dir   = Path(config.genome.index_dir)
        build_index(genome, index_dir, en_max_degeneracy=0)
        feasibility = assess_feasibility(entries, index_dir)
        from craftsv.config.schema import MechanismType
        mechs = {MechanismType.RETROTRANSPOSITION_ALU: {"mechanism": "retrotransposition_alu"}}
        result = place_svs(
            entries=entries, feasibility=feasibility,
            genome=genome, executor=_mock_executor(), mechanisms=mechs,
            index_dir=index_dir, rng=rng, min_sv_distance=0,
        )
        out_dir = Path(config.output_dir); out_dir.mkdir(parents=True, exist_ok=True)
        json_path = out_dir / "craftsv_output.json"
        write_json(result, json_path)
        vcf_path = out_dir / "truth.vcf"
        write_vcf(json_path, vcf_path)
        data_lines = [l for l in vcf_path.read_text().splitlines()
                      if l and not l.startswith("#")]
        if data_lines:
            alt = data_lines[0].split("\t")[4]
            assert not alt.startswith("<"), f"Expected sequence ALT, got symbolic: {alt}"
            assert all(c in "ACGTNacgtn" for c in alt), f"ALT is not a DNA sequence: {alt}"


# ---------------------------------------------------------------------------
# BED content
# ---------------------------------------------------------------------------

class TestBedOutput:
    def test_h1_has_lines_for_haplotype1(self, tmp_path):
        result, json_path, _, h1, h2 = _run_pipeline(tmp_path, count=2)
        records = load_json(json_path)
        n_h1 = sum(1 for r in records
                   if r["status"] == "placed" and r["haplotype"] == 1)
        h1_lines = [l for l in h1.read_text().splitlines() if l.strip()]
        assert len(h1_lines) == n_h1

    def test_h2_has_lines_for_haplotype2(self, tmp_path):
        result, json_path, _, h1, h2 = _run_pipeline(tmp_path, count=2)
        records = load_json(json_path)
        n_h2 = sum(1 for r in records
                   if r["status"] == "placed" and r["haplotype"] == 2)
        h2_lines = [l for l in h2.read_text().splitlines() if l.strip()]
        assert len(h2_lines) == n_h2

    def test_bed_line_has_six_columns(self, tmp_path):
        _, json_path, _, h1, _ = _run_pipeline(tmp_path, count=2)
        records = load_json(json_path)
        if any(r["status"] == "placed" and r["haplotype"] == 1 for r in records):
            first = [l for l in h1.read_text().splitlines() if l.strip()][0]
            assert len(first.split("\t")) == 6

    def test_bed_ins_type_column(self, tmp_path):
        _, json_path, _, h1, h2 = _run_pipeline(tmp_path, count=2)
        records = load_json(json_path)
        for path in (h1, h2):
            for line in path.read_text().splitlines():
                if line.strip():
                    assert line.split("\t")[3] == "insertion"

    def test_bed_nti_column_is_zero(self, tmp_path):
        _, json_path, _, h1, h2 = _run_pipeline(tmp_path, count=2)
        for path in (h1, h2):
            for line in path.read_text().splitlines():
                if line.strip():
                    assert line.split("\t")[5] == "0"


# ---------------------------------------------------------------------------
# CLI smoke test
# ---------------------------------------------------------------------------

class TestCli:
    def test_expand_subcommand(self, tmp_path):
        from craftsv.cli import main
        cfg = _write_config(tmp_path, count=2)
        out = tmp_path / "expanded.yaml"
        rc  = main(["expand", str(cfg), "-o", str(out)])
        assert rc == 0
        assert out.exists()
        content = out.read_text()
        assert "craftSV.TPRT.INS" in content

    def test_generate_vcf_subcommand(self, tmp_path):
        from craftsv.cli import main
        result, json_path, *_ = _run_pipeline(tmp_path, count=1)
        vcf_out = tmp_path / "cli_out.vcf"
        rc = main(["generate-vcf", "-i", str(json_path), "-o", str(vcf_out)])
        assert rc == 0
        assert vcf_out.exists()

    def test_generate_bed_subcommand(self, tmp_path):
        from craftsv.cli import main
        result, json_path, *_ = _run_pipeline(tmp_path, count=1)
        bed_base = tmp_path / "cli_truth"
        rc = main(["generate-bed", "-i", str(json_path), "-o", str(bed_base)])
        assert rc == 0
        assert (tmp_path / "cli_truth.h1.bed").exists()
        assert (tmp_path / "cli_truth.h2.bed").exists()

    def test_no_subcommand_returns_nonzero(self, tmp_path):
        from craftsv.cli import main
        rc = main([])
        assert rc == 1


# ---------------------------------------------------------------------------
# CLI — Cycle 7 subcommands: --version, index, validate, list-mechanisms
# ---------------------------------------------------------------------------

EXAMPLES = Path(__file__).parent.parent.parent / "examples"


class TestVersion:
    def test_version_flag_exits_zero(self):
        from craftsv.cli import main
        with pytest.raises(SystemExit) as exc_info:
            main(["--version"])
        assert exc_info.value.code == 0

    def test_version_short_flag_exits_zero(self):
        from craftsv.cli import main
        with pytest.raises(SystemExit) as exc_info:
            main(["-V"])
        assert exc_info.value.code == 0

    def test_version_output_contains_craftsv(self, capsys):
        from craftsv.cli import main
        with pytest.raises(SystemExit):
            main(["--version"])
        out = capsys.readouterr().out
        assert "craftsv" in out.lower()


class TestIndexSubcommand:
    def test_index_builds_files(self, tmp_path):
        from craftsv.cli import main
        idx = tmp_path / "idx"
        rc = main(["index", str(SIMPLE), "--index-dir", str(idx)])
        assert rc == 0
        assert (idx / "en_sites.npz").exists()
        assert (idx / "manifest.json").exists()
        assert not (idx / "en_sites.tsv").exists()

    def test_index_write_tsv(self, tmp_path):
        from craftsv.cli import main
        idx = tmp_path / "idx"
        rc = main(["index", str(SIMPLE), "--index-dir", str(idx), "--write-tsv"])
        assert rc == 0
        assert (idx / "en_sites.tsv").exists()

    def test_index_refresh_manifest(self, tmp_path):
        import json
        from craftsv.cli import main
        from craftsv.genome.indexer import index_is_fresh
        from craftsv.genome.loader import FastaGenome
        idx = tmp_path / "idx"
        main(["index", str(SIMPLE), "--index-dir", str(idx)])
        m = json.loads((idx / "manifest.json").read_text())
        del m["format_version"]
        (idx / "manifest.json").write_text(json.dumps(m))
        rc = main(["index", str(SIMPLE), "--index-dir", str(idx), "--refresh-manifest"])
        assert rc == 0
        assert index_is_fresh(FastaGenome(SIMPLE), idx)

    def test_index_refresh_manifest_without_npz_returns_nonzero(self, tmp_path):
        from craftsv.cli import main
        idx = tmp_path / "idx"
        idx.mkdir()
        rc = main(["index", str(SIMPLE), "--index-dir", str(idx), "--refresh-manifest"])
        assert rc != 0

    def test_index_refresh_manifest_with_force_returns_nonzero(self, tmp_path):
        from craftsv.cli import main
        idx = tmp_path / "idx"
        rc = main(["index", str(SIMPLE), "--index-dir", str(idx),
                   "--refresh-manifest", "--force"])
        assert rc != 0

    def test_index_already_fresh_returns_zero(self, tmp_path):
        from craftsv.cli import main
        idx = tmp_path / "idx"
        main(["index", str(SIMPLE), "--index-dir", str(idx)])
        rc = main(["index", str(SIMPLE), "--index-dir", str(idx)])
        assert rc == 0

    def test_index_force_rebuilds(self, tmp_path):
        from craftsv.cli import main
        idx = tmp_path / "idx"
        main(["index", str(SIMPLE), "--index-dir", str(idx)])
        rc = main(["index", str(SIMPLE), "--index-dir", str(idx), "--force"])
        assert rc == 0
        assert (idx / "en_sites.npz").exists()

    def test_index_custom_degeneracy(self, tmp_path):
        from craftsv.cli import main
        idx = tmp_path / "idx"
        rc = main(["index", str(SIMPLE), "--index-dir", str(idx), "--max-degeneracy", "0"])
        assert rc == 0

    def test_index_missing_fasta_returns_nonzero(self, tmp_path):
        from craftsv.cli import main
        idx = tmp_path / "idx"
        rc = main(["index", str(tmp_path / "nonexistent.fa"), "--index-dir", str(idx)])
        assert rc != 0


class TestValidateSubcommand:
    def test_validate_valid_config_returns_zero(self, tmp_path):
        from craftsv.cli import main
        cfg = _write_config(tmp_path)
        rc = main(["validate", str(cfg)])
        assert rc == 0

    def test_validate_missing_config_returns_nonzero(self, tmp_path):
        from craftsv.cli import main
        rc = main(["validate", str(tmp_path / "no_such_config.yaml")])
        assert rc != 0

    def test_validate_bad_yaml_returns_nonzero(self, tmp_path):
        from craftsv.cli import main
        cfg = tmp_path / "bad.yaml"
        cfg.write_text("genome: [unclosed", encoding="utf-8")
        rc = main(["validate", str(cfg)])
        assert rc != 0

    def test_validate_missing_required_param_returns_nonzero(self, tmp_path):
        from craftsv.cli import main
        idx = tmp_path / "idx"
        out = tmp_path / "out"
        cfg = tmp_path / "config.yaml"
        cfg.write_text(f"""\
genome:
  path: {SIMPLE}
  build: unknown
  index_dir: {idx}
element_db: {ELEMENT_DB}
output_dir: {out}
seed: 42
svs:
  - type: retrotransposition_alu
    count: 1
    haplotype: 1
""", encoding="utf-8")
        rc = main(["validate", str(cfg)])
        assert rc != 0

    def test_validate_prints_feasibility_report(self, tmp_path, capsys):
        from craftsv.cli import main
        cfg = _write_config(tmp_path)
        main(["validate", str(cfg)])
        err = capsys.readouterr().err
        assert "Feasibility report" in err

    def test_validate_prints_sv_count(self, tmp_path, capsys):
        from craftsv.cli import main
        cfg = _write_config(tmp_path, count=3)
        main(["validate", str(cfg)])
        err = capsys.readouterr().err
        assert "SVs requested: 3" in err

    def test_validate_no_svs_placed(self, tmp_path, capsys):
        from craftsv.cli import main
        cfg = _write_config(tmp_path)
        main(["validate", str(cfg)])
        err = capsys.readouterr().err
        assert "dry run" in err.lower()


class TestListMechanisms:
    def test_list_mechanisms_returns_zero(self):
        from craftsv.cli import main
        rc = main(["list-mechanisms"])
        assert rc == 0

    def test_list_mechanisms_shows_alu(self, capsys):
        from craftsv.cli import main
        main(["list-mechanisms"])
        out = capsys.readouterr().out
        assert "retrotransposition_alu" in out

    def test_list_mechanisms_shows_live_status(self, capsys):
        from craftsv.cli import main
        main(["list-mechanisms"])
        out = capsys.readouterr().out
        assert "live" in out

    def test_list_mechanisms_shows_stub_status(self, capsys):
        from craftsv.cli import main
        main(["list-mechanisms"])
        out = capsys.readouterr().out
        assert "stub" in out

    def test_list_mechanisms_shows_subfamily_param(self, capsys):
        from craftsv.cli import main
        main(["list-mechanisms"])
        out = capsys.readouterr().out
        assert "subfamily" in out

    def test_list_mechanisms_shows_all_eight_types(self, capsys):
        from craftsv.cli import main
        main(["list-mechanisms"])
        out = capsys.readouterr().out
        for name in [
            "retrotransposition_alu", "retrotransposition_l1",
            "retrotransposition_sva", "nahr_deletion", "nahr_inversion",
            "nahr_duplication", "nahr_translocation", "tandem_repeat_expansion",
        ]:
            assert name in out


# ---------------------------------------------------------------------------
# examples/ — parseable and complete
# ---------------------------------------------------------------------------

class TestExamples:
    def test_examples_directory_exists(self):
        assert EXAMPLES.is_dir()

    def test_minimal_alu_example_exists(self):
        assert (EXAMPLES / "minimal_alu.yaml").exists()

    def test_multi_type_example_exists(self):
        assert (EXAMPLES / "multi_type.yaml").exists()

    def test_minimal_alu_is_valid_yaml(self):
        import yaml
        data = yaml.safe_load((EXAMPLES / "minimal_alu.yaml").read_text(encoding="utf-8"))
        assert isinstance(data, dict)
        assert "genome" in data
        assert "svs" in data

    def test_multi_type_is_valid_yaml(self):
        import yaml
        data = yaml.safe_load((EXAMPLES / "multi_type.yaml").read_text(encoding="utf-8"))
        assert isinstance(data, dict)
        assert "genome" in data
        assert "svs" in data

    def test_minimal_alu_has_placeholder_path(self):
        content = (EXAMPLES / "minimal_alu.yaml").read_text(encoding="utf-8")
        assert "/path/to/" in content

    def test_multi_type_svs_cover_all_mechanisms(self):
        import yaml
        from craftsv.config.schema import MechanismType
        data = yaml.safe_load((EXAMPLES / "multi_type.yaml").read_text(encoding="utf-8"))
        types_in_example = {sv["type"] for sv in data["svs"]}
        all_types = {m.value for m in MechanismType}
        assert all_types == types_in_example


# ---------------------------------------------------------------------------
# allowed_chromosomes — config field parsed and respected end-to-end
# ---------------------------------------------------------------------------

class TestAllowedChromosomes:
    def _write_config_with_chroms(
        self, tmp_path: Path, allowed_chromosomes: list[str] | None
    ) -> Path:
        fa  = TWO_CHROM
        idx = tmp_path / "idx"
        out = tmp_path / "out"
        cfg = tmp_path / "config.yaml"
        chrom_field = (
            f"allowed_chromosomes: [{', '.join(allowed_chromosomes)}]\n"
            if allowed_chromosomes is not None else ""
        )
        cfg.write_text(f"""\
genome:
  path: {fa}
  build: unknown
  index_dir: {idx}
element_db: {ELEMENT_DB}
output_dir: {out}
seed: 42
on_capacity_exceeded: reduce
{chrom_field}svs:
  - type: retrotransposition_alu
    count: 1
    haplotype: "1"
    subfamily: AluYa5
""", encoding="utf-8")
        return cfg

    def test_allowed_chromosomes_parsed_from_yaml(self, tmp_path):
        cfg_path = self._write_config_with_chroms(tmp_path, ["chr1"])
        config   = load_config(cfg_path)
        assert config.allowed_chromosomes == ["chr1"]

    def test_no_allowed_chromosomes_is_none(self, tmp_path):
        cfg_path = self._write_config_with_chroms(tmp_path, None)
        config   = load_config(cfg_path)
        assert config.allowed_chromosomes is None

    def test_placed_sv_respects_allowed_chromosomes(self, tmp_path):
        """SVs placed with allowed_chromosomes=["chr1"] must land on chr1."""
        from craftsv.genome.indexer import load_en_sites
        from craftsv.config.schema import MechanismType

        cfg_path = self._write_config_with_chroms(tmp_path, ["chr1"])
        config   = load_config(cfg_path)
        entries  = expand_config(config, rng=random.Random(config.seed))
        genome   = FastaGenome(TWO_CHROM)
        idx      = Path(config.genome.index_dir)
        build_index(genome, idx, en_max_degeneracy=0)

        allowed  = config.allowed_chromosomes
        en_sites = load_en_sites(idx, allowed_chroms=allowed)
        feas     = assess_feasibility(entries, idx, en_sites=en_sites,
                                      allowed_chroms=allowed)
        executor = _mock_executor()
        mechs    = {MechanismType.RETROTRANSPOSITION_ALU:
                    {"mechanism": "retrotransposition_alu"}}
        result   = place_svs(
            entries=entries, feasibility=feas, genome=genome,
            executor=executor, mechanisms=mechs,
            index_dir=idx, rng=random.Random(config.seed),
            min_sv_distance=0, allowed_chroms=allowed,
        )
        assert result.n_placed == 1
        assert result.placed[0].resolved.chrom == "chr1"
