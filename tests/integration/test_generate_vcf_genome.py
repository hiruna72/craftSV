"""generate-vcf with and without a reference genome (-g/--genome).

Before this option existed, generate-vcf wrote REF='N' for insertions,
symbolic <DEL> for deletions, and ##contig lines without lengths — a different
(and invalid) VCF from the one `craftsv run` writes for the same JSON.
"""

from __future__ import annotations

import gzip
import random
from pathlib import Path

import pytest

from craftsv.cli import main

CHROMS = (("chr1", 300_000), ("chr2", 200_000))


def _write_fa(path: Path, chroms, seed=1) -> Path:
    rng = random.Random(seed)
    with open(path, "w") as fh:
        for name, n in chroms:
            seq = "".join(rng.choices("ACGT", k=n))
            fh.write(f">{name}\n")
            for i in range(0, n, 60):
                fh.write(seq[i:i + 60] + "\n")
    return path


def _seqs(fa: Path) -> dict[str, str]:
    out, name = {}, None
    for line in fa.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]; out[name] = ""
        else:
            out[name] += line
    return out


@pytest.fixture(scope="module")
def run_dir(tmp_path_factory):
    d = tmp_path_factory.mktemp("genvcf")
    fa = _write_fa(d / "g.fa", CHROMS)
    cfg = d / "cfg.yaml"
    cfg.write_text(f"""\
genome: {{path: {fa}, build: unknown, index_dir: {d}/idx}}
output_dir: {d}/out
seed: 5
min_sv_distance: 2000
svs:
  - {{type: random_insertion, count: 10, haplotype: random, size: [100, 400]}}
  - {{type: random_deletion,  count: 10, haplotype: random, size: [100, 400]}}
""")
    assert main(["run", str(cfg)]) == 0
    return d


def _data(path: Path) -> list[str]:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        return [l.rstrip("\n") for l in fh if l.strip() and not l.startswith("#")]


def _header(path: Path) -> list[str]:
    with open(path) as fh:
        return [l.rstrip("\n") for l in fh if l.startswith("##")]


class TestWithGenome:
    def test_matches_run_output_exactly(self, run_dir, tmp_path):
        out = tmp_path / "regen.vcf"
        rc = main(["generate-vcf", "-i", str(run_dir / "out" / "craftsv_output.json"),
                   "-o", str(out), "-g", str(run_dir / "g.fa")])
        assert rc == 0
        assert _data(out) == _data(run_dir / "out" / "truth.vcf")

    def test_header_has_contig_lengths(self, run_dir, tmp_path):
        out = tmp_path / "regen.vcf"
        main(["generate-vcf", "-i", str(run_dir / "out" / "craftsv_output.json"),
              "-o", str(out), "-g", str(run_dir / "g.fa")])
        contigs = [l for l in _header(out) if l.startswith("##contig")]
        assert "##contig=<ID=chr1,length=300000>" in contigs
        assert "##contig=<ID=chr2,length=200000>" in contigs

    def test_ref_bases_match_genome(self, run_dir, tmp_path):
        out = tmp_path / "regen.vcf"
        main(["generate-vcf", "-i", str(run_dir / "out" / "craftsv_output.json"),
              "-o", str(out), "-g", str(run_dir / "g.fa")])
        seqs = _seqs(run_dir / "g.fa")
        rows = [l.split("\t") for l in _data(out)]
        assert rows
        for chrom, pos, _id, ref, alt, *_ in rows:
            assert ref == seqs[chrom][int(pos) - 1:int(pos) - 1 + len(ref)]
            assert alt[0] == ref[0]

    def test_no_warning_when_genome_given(self, run_dir, tmp_path, capsys):
        main(["generate-vcf", "-i", str(run_dir / "out" / "craftsv_output.json"),
              "-o", str(tmp_path / "o.vcf"), "-g", str(run_dir / "g.fa")])
        assert "no --genome given" not in capsys.readouterr().err

    def test_writes_bgzip_and_index(self, run_dir, tmp_path):
        out = tmp_path / "regen.vcf"
        main(["generate-vcf", "-i", str(run_dir / "out" / "craftsv_output.json"),
              "-o", str(out), "-g", str(run_dir / "g.fa")])
        assert (tmp_path / "regen.vcf.gz").exists() and (tmp_path / "regen.vcf.gz.tbi").exists()

    def test_long_option_name(self, run_dir, tmp_path):
        rc = main(["generate-vcf", "-i", str(run_dir / "out" / "craftsv_output.json"),
                   "-o", str(tmp_path / "o.vcf"), "--genome", str(run_dir / "g.fa")])
        assert rc == 0


class TestWithoutGenome:
    def test_warns_about_placeholder_records(self, run_dir, tmp_path, capsys):
        rc = main(["generate-vcf", "-i", str(run_dir / "out" / "craftsv_output.json"),
                   "-o", str(tmp_path / "o.vcf")])
        assert rc == 0
        err = capsys.readouterr().err
        assert "no --genome given" in err and "check-ref" in err

    def test_still_writes_placeholder_vcf(self, run_dir, tmp_path):
        out = tmp_path / "o.vcf"
        main(["generate-vcf", "-i", str(run_dir / "out" / "craftsv_output.json"), "-o", str(out)])
        rows = [l.split("\t") for l in _data(out)]
        assert rows and all(r[3] == "N" for r in rows)
        assert any(r[4] == "<DEL>" for r in rows)


class TestWrongGenome:
    def _regen(self, run_dir, tmp_path, fa):
        return main(["generate-vcf", "-i", str(run_dir / "out" / "craftsv_output.json"),
                     "-o", str(tmp_path / "o.vcf"), "-g", str(fa)])

    def test_missing_fasta(self, run_dir, tmp_path, capsys):
        assert self._regen(run_dir, tmp_path, tmp_path / "nope.fa") == 1
        assert "Genome FASTA not found" in capsys.readouterr().err
        assert not (tmp_path / "o.vcf").exists()

    def test_missing_contig(self, run_dir, tmp_path, capsys):
        fa = _write_fa(tmp_path / "only1.fa", [("chr1", 300_000)])
        assert self._regen(run_dir, tmp_path, fa) == 1
        err = capsys.readouterr().err
        assert "does not contain contig(s)" in err and "chr2" in err
        assert not (tmp_path / "o.vcf").exists()

    def test_contigs_too_short(self, run_dir, tmp_path, capsys):
        # Right names, shorter sequences: insertions would otherwise silently get N.
        fa = _write_fa(tmp_path / "short.fa", [("chr1", 5_000), ("chr2", 5_000)])
        assert self._regen(run_dir, tmp_path, fa) == 1
        assert "beyond the end of their contig" in capsys.readouterr().err
        assert not (tmp_path / "o.vcf").exists()
