"""End-to-end tests for random_insertion / random_deletion through the CLI.

Uses a small generated two-chromosome genome and the real executor, so the
whole path (config → pool → placement → JSON/VCF/BED) is exercised.
"""

from __future__ import annotations

import gzip
import json
import random
from pathlib import Path

import pytest

from craftsv.cli import main

CHROMS = (("chr1", 300_000), ("chr2", 200_000))


@pytest.fixture(scope="module")
def genome_fa(tmp_path_factory) -> Path:
    d = tmp_path_factory.mktemp("rndgenome")
    fa = d / "g.fa"
    rng = random.Random(1)
    with open(fa, "w") as fh:
        for name, n in CHROMS:
            seq = "".join(rng.choices("ACGT", k=n))
            fh.write(f">{name}\n")
            for i in range(0, n, 60):
                fh.write(seq[i:i + 60] + "\n")
    return fa


def _seq(fa: Path) -> dict[str, str]:
    out, name = {}, None
    for line in fa.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]; out[name] = ""
        else:
            out[name] += line
    return out


def _config(tmp_path, fa, *, extra="", svs=None, gap=2000) -> Path:
    svs = svs or (
        "  - {type: random_insertion, count: 10, haplotype: random, size: [100, 400]}\n"
        "  - {type: random_deletion,  count: 10, haplotype: random, size: [100, 400]}\n"
    )
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text(f"""\
genome: {{path: {fa}, build: unknown, index_dir: {tmp_path}/idx}}
output_dir: {tmp_path}/out
seed: 5
min_sv_distance: {gap}
{extra}
svs:
{svs}""")
    return cfg


def _svs(tmp_path):
    return json.loads((tmp_path / "out" / "craftsv_output.json").read_text())["svs"]


def _vcf_records(tmp_path):
    with gzip.open(tmp_path / "out" / "truth.vcf.gz", "rt") as fh:
        return [l.rstrip("\n").split("\t") for l in fh if not l.startswith("#")]


class TestRunWholeGenome:
    def test_run_succeeds_and_places_all(self, tmp_path, genome_fa, capsys):
        assert main(["run", str(_config(tmp_path, genome_fa))]) == 0
        placed = [s for s in _svs(tmp_path) if s["status"] == "placed"]
        assert len(placed) == 20

    def test_outputs_written(self, tmp_path, genome_fa):
        main(["run", str(_config(tmp_path, genome_fa))])
        for name in ("craftsv_output.json", "truth.vcf.gz", "truth.vcf.gz.tbi",
                     "truth.h1.bed", "truth.h2.bed", "expanded_config.yaml"):
            assert (tmp_path / "out" / name).exists(), name

    def test_ids_and_mechanisms(self, tmp_path, genome_fa):
        main(["run", str(_config(tmp_path, genome_fa))])
        ids = [s["id"] for s in _svs(tmp_path)]
        # The ID number is shared across entries, so check the tag, not the number.
        assert sum(i.startswith("craftSV.RNDINS.INS.") for i in ids) == 10
        assert sum(i.startswith("craftSV.RNDDEL.DEL.") for i in ids) == 10

    def test_feasibility_warning_printed_on_run(self, tmp_path, genome_fa, capsys):
        main(["run", str(_config(tmp_path, genome_fa))])
        assert "No feasibility check is made for 'random_insertion'" in capsys.readouterr().err

    def test_no_element_db_or_catalog_needed(self, tmp_path, genome_fa):
        assert main(["run", str(_config(tmp_path, genome_fa))]) == 0

    def test_reproducible(self, tmp_path, genome_fa):
        a, b = tmp_path / "a", tmp_path / "b"
        a.mkdir(); b.mkdir()
        main(["run", str(_config(a, genome_fa))])
        main(["run", str(_config(b, genome_fa))])
        strip = lambda svs: [(s["id"], s.get("chrom"), s.get("position")) for s in svs]
        assert strip(_svs(a)) == strip(_svs(b))


class TestVcfCoordinates:
    def test_deletion_ref_matches_genome(self, tmp_path, genome_fa):
        main(["run", str(_config(tmp_path, genome_fa))])
        seqs = _seq(genome_fa)
        dels = [r for r in _vcf_records(tmp_path) if "RNDDEL" in r[2]]
        assert dels
        for chrom, pos, _id, ref, alt, *_ in dels:
            p = int(pos)
            assert alt == ref[0]
            assert ref == seqs[chrom][p - 1:p - 1 + len(ref)]

    def test_insertion_ref_matches_genome(self, tmp_path, genome_fa):
        # Regression: insertion REF used to be "N" (VCF REF must be the
        # reference base at POS).
        main(["run", str(_config(tmp_path, genome_fa))])
        seqs = _seq(genome_fa)
        ins = [r for r in _vcf_records(tmp_path) if "RNDINS" in r[2]]
        assert ins
        for chrom, pos, _id, ref, alt, *_ in ins:
            assert ref != "N"
            assert ref == seqs[chrom][int(pos) - 1]
            assert alt[0] == ref

    def test_deletion_svlen_matches_ref_length(self, tmp_path, genome_fa):
        main(["run", str(_config(tmp_path, genome_fa))])
        for r in (r for r in _vcf_records(tmp_path) if "RNDDEL" in r[2]):
            svlen = int([f for f in r[7].split(";") if f.startswith("SVLEN=")][0][6:])
            assert svlen == -(len(r[3]) - 1)

    def test_insertions_are_within_size_range_and_acgt(self, tmp_path, genome_fa):
        main(["run", str(_config(tmp_path, genome_fa))])
        ins = [r for r in _vcf_records(tmp_path) if "RNDINS" in r[2]]
        assert ins
        for r in ins:
            inserted = r[4][1:]
            assert 100 <= len(inserted) <= 400 and set(inserted) <= set("ACGT")

    def test_mechanism_info_tag(self, tmp_path, genome_fa):
        main(["run", str(_config(tmp_path, genome_fa))])
        assert all(("MECHANISM=random_insertion" in r[7]) or ("MECHANISM=random_deletion" in r[7])
                   for r in _vcf_records(tmp_path))


class TestRandomRegionsBed:
    def _bed(self, tmp_path):
        bed = tmp_path / "r.bed"
        bed.write_text("chr1\t10000\t60000\nchr2\t0\t40000\n")
        return bed

    def test_all_svs_inside_bed(self, tmp_path, genome_fa):
        bed = self._bed(tmp_path)
        main(["run", str(_config(tmp_path, genome_fa, extra=f"random_regions_bed: {bed}"))])
        placed = [s for s in _svs(tmp_path) if s["status"] == "placed"]
        assert placed
        for s in placed:
            lo_hi = {"chr1": (10000, 60000), "chr2": (0, 40000)}[s["chrom"]]
            span = s.get("ref_span", 0)
            assert lo_hi[0] <= s["position"] and s["position"] + span <= lo_hi[1]

    def test_missing_bed_is_config_error(self, tmp_path, genome_fa):
        cfg = _config(tmp_path, genome_fa, extra=f"random_regions_bed: {tmp_path}/nope.bed")
        assert main(["run", str(cfg)]) != 0

    def test_saturated_bed_records_failures_with_reasons(self, tmp_path, genome_fa):
        bed = tmp_path / "tiny.bed"
        bed.write_text("chr1\t0\t3000\n")
        svs = "  - {type: random_insertion, count: 6, haplotype: '1'}\n"
        main(["run", str(_config(tmp_path, genome_fa, extra=f"random_regions_bed: {bed}", svs=svs))])
        failed = [s for s in _svs(tmp_path) if s["status"] != "placed"]
        assert failed
        assert all(f["failure"]["reason"].startswith("max_attempts_exceeded") for f in failed)

    def test_unknown_chrom_in_bed_warns(self, tmp_path, genome_fa, capsys):
        bed = tmp_path / "u.bed"
        bed.write_text("chrZ\t0\t100\nchr1\t0\t50000\n")
        main(["run", str(_config(tmp_path, genome_fa, extra=f"random_regions_bed: {bed}"))])
        assert "not in the genome were ignored" in capsys.readouterr().err

    def test_allowed_chromosomes_applies_to_random(self, tmp_path, genome_fa):
        main(["run", str(_config(tmp_path, genome_fa, extra="allowed_chromosomes: [chr2]"))])
        placed = [s for s in _svs(tmp_path) if s["status"] == "placed"]
        assert placed and {s["chrom"] for s in placed} == {"chr2"}


class TestValidateAndList:
    def test_validate_reports_not_checked(self, tmp_path, genome_fa, capsys):
        assert main(["validate", str(_config(tmp_path, genome_fa))]) == 0
        err = capsys.readouterr().err
        assert "not checked" in err and "available=   n/a" in err
        assert "Summary: 20 of 20 SVs can be placed." in err

    def test_list_mechanisms_shows_live(self, capsys):
        main(["list-mechanisms"])
        out = capsys.readouterr().out
        assert "✓ random_insertion" in out and "✓ random_deletion" in out

    def test_bad_size_fails_validation(self, tmp_path, genome_fa):
        svs = "  - {type: random_insertion, count: 2, size: [500, 100]}\n"
        assert main(["run", str(_config(tmp_path, genome_fa, svs=svs))]) != 0
