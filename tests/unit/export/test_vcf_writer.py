"""Unit tests for VCF deletion representation in vcf_writer.py.

Covers:
  - POS is the anchor base (one before the deletion), not the deletion start
  - END = anchor_pos + ref_span
  - SVLEN = -ref_span
  - REF / ALT are real sequences when genome is supplied
  - Fallback to N / <DEL> when no genome
  - Edge case: position==0 stays symbolic even with genome
  - Regression: insertion POS is unaffected (still position + 1)

Reference chromosome used in tests:
  _CHR1 = "AAAAAGTCGTCAAAA"
            0123456789012345   (0-based indices)

For a deletion at position=7 (0-based), ref_span=3:
  Deleted bases (0-based): 7, 8, 9  →  "CGT"
  Anchor (0-based): 6  →  "T"
  fetch [6, 10) = "TCGT"
  VCF: POS=7, REF="TCGT", ALT="T", END=10, SVLEN=-3
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from craftsv.export.vcf_writer import write_vcf


_CHR1 = "AAAAAGTCGTCAAAA"   # 15 bases


class _FakeGenome:
    def fetch(self, chrom: str, start: int, end: int) -> str:
        return _CHR1[start:end].upper()


def _write_json(tmp_path: Path, record: dict) -> Path:
    path = tmp_path / "craftsv_output.json"
    path.write_text(json.dumps({"svs": [record]}), encoding="utf-8")
    return path


def _deletion_record(position: int = 7, ref_span: int = 3, haplotype: int = 1) -> dict:
    return {
        "id": "craftSV.TRCON.DEL.001",
        "status": "placed",
        "type": "tandem_repeat_contraction",
        "sv_type": "deletion",
        "chrom": "chr1",
        "position": position,
        "ref_span": ref_span,
        "sequence": "",
        "haplotype": haplotype,
        "metadata": {"mechanism": "tandem_repeat_contraction"},
    }


def _vcf_data_lines(vcf_path: Path) -> list[str]:
    return [l for l in vcf_path.read_text().splitlines()
            if l and not l.startswith("#")]


def _info_field(line: str, key: str) -> str:
    info = line.split("\t")[7]
    return next(f.split("=", 1)[1] for f in info.split(";") if f.startswith(key + "="))


# ---------------------------------------------------------------------------
# POS
# ---------------------------------------------------------------------------

class TestDeletionPOS:
    def test_pos_is_anchor_not_deletion_start(self, tmp_path):
        # position=7 (0-based deletion start) → VCF POS = 7 (1-based anchor)
        json_path = _write_json(tmp_path, _deletion_record(position=7, ref_span=3))
        vcf_path  = tmp_path / "out.vcf"
        write_vcf(json_path, vcf_path)
        pos = int(_vcf_data_lines(vcf_path)[0].split("\t")[1])
        assert pos == 7

    def test_pos_is_not_position_plus_one(self, tmp_path):
        # Regression: the old wrong value was position + 1 = 8
        json_path = _write_json(tmp_path, _deletion_record(position=7, ref_span=3))
        vcf_path  = tmp_path / "out.vcf"
        write_vcf(json_path, vcf_path)
        pos = int(_vcf_data_lines(vcf_path)[0].split("\t")[1])
        assert pos != 8


# ---------------------------------------------------------------------------
# END and SVLEN
# ---------------------------------------------------------------------------

class TestDeletionCoordinates:
    def test_end_equals_anchor_plus_ref_span(self, tmp_path):
        # position=7, ref_span=3 → END = 7 + 3 = 10
        json_path = _write_json(tmp_path, _deletion_record(position=7, ref_span=3))
        vcf_path  = tmp_path / "out.vcf"
        write_vcf(json_path, vcf_path)
        end = int(_info_field(_vcf_data_lines(vcf_path)[0], "END"))
        assert end == 10

    def test_svlen_is_negative_ref_span(self, tmp_path):
        json_path = _write_json(tmp_path, _deletion_record(position=7, ref_span=3))
        vcf_path  = tmp_path / "out.vcf"
        write_vcf(json_path, vcf_path)
        svlen = int(_info_field(_vcf_data_lines(vcf_path)[0], "SVLEN"))
        assert svlen == -3


# ---------------------------------------------------------------------------
# No genome — symbolic fallback
# ---------------------------------------------------------------------------

class TestDeletionNoGenome:
    def test_ref_is_n(self, tmp_path):
        json_path = _write_json(tmp_path, _deletion_record())
        vcf_path  = tmp_path / "out.vcf"
        write_vcf(json_path, vcf_path)
        ref = _vcf_data_lines(vcf_path)[0].split("\t")[3]
        assert ref == "N"

    def test_alt_is_symbolic_del(self, tmp_path):
        json_path = _write_json(tmp_path, _deletion_record())
        vcf_path  = tmp_path / "out.vcf"
        write_vcf(json_path, vcf_path)
        alt = _vcf_data_lines(vcf_path)[0].split("\t")[4]
        assert alt == "<DEL>"


# ---------------------------------------------------------------------------
# With genome — real sequences
# ---------------------------------------------------------------------------

class TestDeletionWithGenome:
    # _CHR1[6:10] = "TCGT"  (anchor T at [6] + deleted CGT at [7,8,9])

    def test_ref_is_anchor_plus_deleted_bases(self, tmp_path):
        json_path = _write_json(tmp_path, _deletion_record(position=7, ref_span=3))
        vcf_path  = tmp_path / "out.vcf"
        write_vcf(json_path, vcf_path, genome=_FakeGenome())
        ref = _vcf_data_lines(vcf_path)[0].split("\t")[3]
        assert ref == "TCGT"

    def test_alt_is_single_anchor_base(self, tmp_path):
        json_path = _write_json(tmp_path, _deletion_record(position=7, ref_span=3))
        vcf_path  = tmp_path / "out.vcf"
        write_vcf(json_path, vcf_path, genome=_FakeGenome())
        alt = _vcf_data_lines(vcf_path)[0].split("\t")[4]
        assert alt == "T"
        assert len(alt) == 1

    def test_alt_is_not_symbolic(self, tmp_path):
        json_path = _write_json(tmp_path, _deletion_record(position=7, ref_span=3))
        vcf_path  = tmp_path / "out.vcf"
        write_vcf(json_path, vcf_path, genome=_FakeGenome())
        alt = _vcf_data_lines(vcf_path)[0].split("\t")[4]
        assert not alt.startswith("<")

    def test_ref_length_is_ref_span_plus_one(self, tmp_path):
        json_path = _write_json(tmp_path, _deletion_record(position=7, ref_span=3))
        vcf_path  = tmp_path / "out.vcf"
        write_vcf(json_path, vcf_path, genome=_FakeGenome())
        ref = _vcf_data_lines(vcf_path)[0].split("\t")[3]
        assert len(ref) == 4   # 1 anchor + 3 deleted


# ---------------------------------------------------------------------------
# Edge cases
# ---------------------------------------------------------------------------

class TestDeletionEdgeCases:
    def test_position_zero_stays_symbolic_even_with_genome(self, tmp_path):
        # No base before position 0 — must fall back to symbolic
        json_path = _write_json(tmp_path, _deletion_record(position=0, ref_span=2))
        vcf_path  = tmp_path / "out.vcf"
        write_vcf(json_path, vcf_path, genome=_FakeGenome())
        alt = _vcf_data_lines(vcf_path)[0].split("\t")[4]
        assert alt == "<DEL>"


# ---------------------------------------------------------------------------
# Regression: insertions unaffected
# ---------------------------------------------------------------------------

class TestInsertionPOSUnaffected:
    def test_insertion_pos_is_still_position_plus_one(self, tmp_path):
        record = {
            "id": "craftSV.TPRT.INS.001",
            "status": "placed",
            "type": "retrotransposition_alu",
            "sv_type": "insertion",
            "chrom": "chr1",
            "position": 50,
            "ref_span": 0,
            "sequence": "ACGT",
            "haplotype": 1,
            "metadata": {"mechanism": "retrotransposition_alu", "ref_base_at_nick": "A"},
        }
        json_path = _write_json(tmp_path, record)
        vcf_path  = tmp_path / "out.vcf"
        write_vcf(json_path, vcf_path)
        pos = int(_vcf_data_lines(vcf_path)[0].split("\t")[1])
        assert pos == 51   # position + 1, unchanged


# ---------------------------------------------------------------------------
# Insertion REF anchor: real reference base, not "N"
#
# _CHR1 = "AAAAAGTCGTCAAAA"
#          012345678901234   (0-based)
# An insertion at position=6 has VCF POS=7 and REF = base at 0-based 6 = "T".
# ---------------------------------------------------------------------------

class _StrictGenome:
    """Like FastaGenome.fetch: raises ValueError when the window leaves the contig."""
    def fetch(self, chrom: str, start: int, end: int) -> str:
        if chrom != "chr1":
            raise KeyError(chrom)
        if start < 0 or end > len(_CHR1) or start > end:
            raise ValueError(f"window {start}-{end} outside chr1")
        return _CHR1[start:end].upper()


def _insertion_record(position: int = 6, sequence: str = "GGGG", metadata=None,
                      mtype: str = "tandem_repeat_expansion") -> dict:
    return {
        "id": "craftSV.TREXP.INS.001",
        "status": "placed",
        "type": mtype,
        "sv_type": "insertion",
        "chrom": "chr1",
        "position": position,
        "ref_span": 0,
        "sequence": sequence,
        "haplotype": 1,
        "metadata": {"mechanism": mtype} if metadata is None else metadata,
    }


def _ins_fields(tmp_path, record, genome):
    json_path = _write_json(tmp_path, record)
    vcf_path  = tmp_path / "out.vcf"
    write_vcf(json_path, vcf_path, genome=genome)
    return _vcf_data_lines(vcf_path)[0].split("\t")


class TestInsertionRefAnchor:
    def test_ref_is_reference_base_at_pos(self, tmp_path):
        f = _ins_fields(tmp_path, _insertion_record(position=6), _StrictGenome())
        assert f[1] == "7" and f[3] == "T"          # POS 7 is 0-based base 6

    def test_alt_is_ref_plus_inserted_sequence(self, tmp_path):
        f = _ins_fields(tmp_path, _insertion_record(position=6, sequence="GGGG"), _StrictGenome())
        assert f[4] == "TGGGG"

    @pytest.mark.parametrize("pos", range(len(_CHR1)))
    def test_ref_matches_genome_at_every_position(self, tmp_path, pos):
        f = _ins_fields(tmp_path, _insertion_record(position=pos), _StrictGenome())
        assert f[3] == _CHR1[int(f[1]) - 1]

    def test_svlen_and_end_unchanged(self, tmp_path):
        f = _ins_fields(tmp_path, _insertion_record(position=6, sequence="GGGG"), _StrictGenome())
        assert "SVLEN=4" in f[7] and "END=7" in f[7]

    def test_no_genome_falls_back_to_n(self, tmp_path):
        f = _ins_fields(tmp_path, _insertion_record(position=6), None)
        assert f[3] == "N" and f[4] == "NGGGG"

    def test_insertion_at_contig_end_falls_back_to_n(self, tmp_path):
        # position == contig length: no base to anchor on; must not crash.
        f = _ins_fields(tmp_path, _insertion_record(position=len(_CHR1)), _StrictGenome())
        assert f[3] == "N"

    def test_unknown_contig_falls_back_to_n(self, tmp_path):
        rec = _insertion_record(position=6)
        rec["chrom"] = "chrUnknown"
        f = _ins_fields(tmp_path, rec, _StrictGenome())
        assert f[3] == "N"

    def test_ref_base_at_nick_still_takes_precedence(self, tmp_path):
        # TPRT records carry their own anchor; the genome must not override it.
        rec = _insertion_record(position=6, mtype="retrotransposition_alu",
                                metadata={"mechanism": "retrotransposition_alu",
                                          "ref_base_at_nick": "C"})
        f = _ins_fields(tmp_path, rec, _StrictGenome())
        assert f[3] == "C"

    def test_tsd_fallback_when_no_genome_and_no_nick_base(self, tmp_path):
        rec = _insertion_record(position=6, mtype="retrotransposition_alu",
                                metadata={"mechanism": "retrotransposition_alu",
                                          "tsd_sequence": "GATTACA"})
        assert _ins_fields(tmp_path, rec, None)[3] == "G"

    def test_genome_preferred_over_tsd_fallback(self, tmp_path):
        rec = _insertion_record(position=6, mtype="retrotransposition_alu",
                                metadata={"mechanism": "retrotransposition_alu",
                                          "tsd_sequence": "GATTACA"})
        assert _ins_fields(tmp_path, rec, _StrictGenome())[3] == "T"

    def test_random_insertion_record(self, tmp_path):
        rec = _insertion_record(position=9, mtype="random_insertion",
                                metadata={"mechanism": "random_insertion", "length": 4})
        f = _ins_fields(tmp_path, rec, _StrictGenome())
        assert f[3] == _CHR1[9] and f[4].startswith(_CHR1[9])
