"""
Tests for the tandem repeat expansion and contraction mechanisms.

Both mechanisms share the same registry and YAML loading helpers.
No file I/O or genome objects are used — select_repeat_locus is
mocked to return a pre-built RepeatLocus, and all other operations
are the real pure primitives.

Mechanism flow (expansion):
  select_repeat_locus  → RepeatLocus (mocked)
  copy_step            → divide_float(1, motif_length) — min copy delta
  copies_bound         → add_float(ref_copies, copy_step) — sampling lower bound
  sample_uniform       → new_copies ∈ [copies_bound, pop_max]
  subtract_float       → delta_copies = new_copies - ref_copies (≥ copy_step)
  repeat_unit          → inserted_sequence = motif × delta_copies (float)
  output: insertion at locus_end (appended after the reference repeat)

Mechanism flow (contraction, inherits expansion):
  select_repeat_locus  → RepeatLocus (mocked, same step)
  copy_step            → inherited, unchanged
  copies_bound         → subtract_float(ref_copies, copy_step) — sampling upper bound
  sample_uniform       → new_copies ∈ [pop_min, copies_bound]  (overridden)
  subtract_float       → delta_copies = ref_copies - new_copies (≥ copy_step, overridden)
  deletion_length      → scale_int(motif_length, delta_copies)
  position             → subtract_int(locus_end, deletion_length) — trim 3′ end
  output: deletion of deletion_length bp ending at locus_end
"""

from __future__ import annotations

import math
import random
from pathlib import Path

import pytest

from craftsv.mechanisms.executor import MechanismExecutor
from craftsv.mechanisms.primitives.construction import add_float, divide_float, scale_int, subtract_float, subtract_int
from craftsv.mechanisms.primitives.sequence_ops import repeat_unit
from craftsv.mechanisms.primitives.stochastic import sample_uniform
from craftsv.mechanisms.registry import OperationRegistry
from craftsv.models.genomic import RepeatLocus
from craftsv.models.resolved_sv import ResolvedSingleLocusSV, SVType

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

DEFINITIONS_DIR = (
    Path(__file__).parent.parent.parent.parent
    / "craftsv" / "mechanisms" / "definitions"
)
EXPANSION_YAML   = str(DEFINITIONS_DIR / "tandem_repeat_expansion.yaml")
CONTRACTION_YAML = str(DEFINITIONS_DIR / "tandem_repeat_contraction.yaml")

# Expansion locus: 4-mer motif, 10 ref copies, population range [8, 18].
# pop_max > ref_copies → eligible for expansion pool.
# pop_min < ref_copies → also eligible for contraction pool.
MOCK_LOCUS_EXP = RepeatLocus(
    chrom="chr1",
    start=1_000_000,
    end=1_000_040,    # 40 bp = 10 × 4 bp motif
    motif="ACGT",
    ref_copies=10.0,
    pop_min=8.0,
    pop_max=18.0,
)

# Pure-contraction locus: 5-mer motif, 12 ref copies, population ceiling == ref.
# pop_min < ref_copies → eligible for contraction pool.
# pop_max == ref_copies → NOT in expansion pool (enforced by >= strict test).
MOCK_LOCUS_CON = RepeatLocus(
    chrom="chr2",
    start=2_000_000,
    end=2_000_060,    # 60 bp = 12 × 5 bp motif
    motif="ACGTA",
    ref_copies=12.0,
    pop_min=3.0,
    pop_max=12.0,
)


# ---------------------------------------------------------------------------
# Registry and executor helpers
# ---------------------------------------------------------------------------

def _make_registry(locus: RepeatLocus = MOCK_LOCUS_EXP) -> OperationRegistry:
    """Build a test registry with real pure primitives and a mocked locus selector."""
    registry = OperationRegistry()

    # Real pure primitives needed by both mechanisms
    registry.register("add_float",      add_float)
    registry.register("divide_float",   divide_float)
    registry.register("repeat_unit",    repeat_unit)
    registry.register("sample_uniform", sample_uniform)
    registry.register("subtract_float", subtract_float)
    registry.register("subtract_int",   subtract_int)
    registry.register("scale_int",      scale_int)

    # Mock scanning op — the executor pre-populates target_locus from this.
    def mock_select_repeat_locus(**kwargs) -> RepeatLocus:
        return locus

    registry.register("select_repeat_locus", mock_select_repeat_locus)

    return registry


def _run_expansion(
    seed:      int        = 42,
    sv_id:     str        = "craftSV.TR.INS.001",
    haplotype: int        = 1,
    locus:     RepeatLocus = MOCK_LOCUS_EXP,
    params:    dict       = None,
) -> ResolvedSingleLocusSV:
    executor  = MechanismExecutor(_make_registry(locus))
    mechanism = executor.load_mechanism(EXPANSION_YAML)
    result    = executor.execute(
        mechanism  = mechanism,
        params     = params or {},
        genome     = None,
        rng        = random.Random(seed),
        sv_id      = sv_id,
        haplotype  = haplotype,
    )
    assert isinstance(result, ResolvedSingleLocusSV)
    return result


def _run_contraction(
    seed:      int         = 42,
    sv_id:     str         = "craftSV.TR.DEL.001",
    haplotype: int         = 1,
    locus:     RepeatLocus = MOCK_LOCUS_CON,
    params:    dict        = None,
) -> ResolvedSingleLocusSV:
    executor  = MechanismExecutor(_make_registry(locus))
    mechanism = executor.load_mechanism(CONTRACTION_YAML)
    result    = executor.execute(
        mechanism  = mechanism,
        params     = params or {},
        genome     = None,
        rng        = random.Random(seed),
        sv_id      = sv_id,
        haplotype  = haplotype,
    )
    assert isinstance(result, ResolvedSingleLocusSV)
    return result


# ---------------------------------------------------------------------------
# Expansion: output type
# ---------------------------------------------------------------------------

class TestExpansionOutputType:
    def test_returns_single_locus_sv(self):
        assert isinstance(_run_expansion(), ResolvedSingleLocusSV)

    def test_sv_type_is_insertion(self):
        assert _run_expansion().sv_type == SVType.INSERTION

    def test_stable_id_preserved(self):
        assert _run_expansion(sv_id="craftSV.TR.INS.007").id == "craftSV.TR.INS.007"

    def test_haplotype_preserved(self):
        assert _run_expansion(haplotype=2).haplotype == 2


# ---------------------------------------------------------------------------
# Expansion: genomic position
# ---------------------------------------------------------------------------

class TestExpansionPosition:
    def test_chrom_matches_locus(self):
        assert _run_expansion().chrom == MOCK_LOCUS_EXP.chrom

    def test_position_is_locus_end(self):
        """Expansion inserts at locus_end — appended after the reference repeat."""
        assert _run_expansion().position == MOCK_LOCUS_EXP.end

    def test_different_locus_different_position(self):
        other = RepeatLocus(
            chrom="chrX",
            start=5_000_000,
            end=5_000_060,
            motif="ACGT",
            ref_copies=15.0,
            pop_min=12.0,
            pop_max=25.0,
        )
        r = _run_expansion(locus=other)
        assert r.chrom    == "chrX"
        assert r.position == 5_000_060   # other.end


# ---------------------------------------------------------------------------
# Expansion: copy number sampling
# ---------------------------------------------------------------------------

class TestExpansionCopyNumbers:
    def test_new_copies_above_ref(self):
        """new_copies must be >= ref_copies for expansion."""
        meta = _run_expansion().metadata
        assert meta["new_copies"] >= MOCK_LOCUS_EXP.ref_copies

    def test_new_copies_at_most_pop_max(self):
        meta = _run_expansion().metadata
        assert meta["new_copies"] <= MOCK_LOCUS_EXP.pop_max

    def test_delta_copies_positive(self):
        meta = _run_expansion().metadata
        assert meta["delta_copies"] > 0.0

    def test_delta_equals_new_minus_ref(self):
        meta = _run_expansion().metadata
        assert math.isclose(
            meta["delta_copies"],
            meta["new_copies"] - MOCK_LOCUS_EXP.ref_copies,
            abs_tol=1e-5,
        )

    def test_varies_across_seeds(self):
        """Different seeds produce different copy numbers."""
        copies = {_run_expansion(seed=s).metadata["new_copies"] for s in range(20)}
        assert len(copies) > 1

    def test_metadata_ref_copies_matches_locus(self):
        assert _run_expansion().metadata["ref_copies"] == MOCK_LOCUS_EXP.ref_copies

    def test_metadata_pop_max_matches_locus(self):
        assert _run_expansion().metadata["pop_max"] == MOCK_LOCUS_EXP.pop_max


# ---------------------------------------------------------------------------
# Expansion: inserted sequence
# ---------------------------------------------------------------------------

class TestExpansionSequence:
    def test_sequence_is_string(self):
        assert isinstance(_run_expansion().sequence, str)

    def test_sequence_is_nonempty(self):
        assert len(_run_expansion().sequence) > 0

    def test_sequence_is_repeat_of_motif(self):
        """Every base of inserted_sequence must come from cycling the motif."""
        sv    = _run_expansion()
        seq   = sv.sequence
        motif = MOCK_LOCUS_EXP.motif
        for i, base in enumerate(seq):
            assert base == motif[i % len(motif)], (
                f"Position {i}: expected {motif[i % len(motif)]!r} got {base!r}"
            )

    def test_ref_span_is_zero_for_insertion(self):
        # Expansions are point insertions — no reference bases consumed.
        assert _run_expansion().ref_span == 0

    def test_sequence_length_consistent_with_delta_and_motif(self):
        """Inserted length = floor(delta_copies) × motif_len + floor(frac × motif_len)."""
        sv    = _run_expansion()
        meta  = sv.metadata
        delta = meta["delta_copies"]
        mlen  = MOCK_LOCUS_EXP.motif_length
        whole   = int(delta)
        partial = int((delta - whole) * mlen)
        expected_len = whole * mlen + partial
        assert len(sv.sequence) == expected_len

    def test_sequence_varies_across_seeds(self):
        seqs = {_run_expansion(seed=s).sequence for s in range(20)}
        assert len(seqs) > 1


# ---------------------------------------------------------------------------
# Expansion: metadata completeness
# ---------------------------------------------------------------------------

class TestExpansionMetadata:
    REQUIRED_KEYS = {
        "mechanism", "motif", "motif_length", "ref_copies",
        "pop_min", "pop_max", "new_copies", "delta_copies",
        "locus_start", "locus_end",
    }

    def _meta(self, seed=42):
        return _run_expansion(seed=seed).metadata

    def test_all_required_keys_present(self):
        meta = self._meta()
        assert self.REQUIRED_KEYS.issubset(meta.keys())

    def test_mechanism_field(self):
        assert self._meta()["mechanism"] == "tandem_repeat_expansion"

    def test_motif_matches_locus(self):
        assert self._meta()["motif"] == MOCK_LOCUS_EXP.motif

    def test_motif_length_matches_locus(self):
        assert self._meta()["motif_length"] == MOCK_LOCUS_EXP.motif_length

    def test_locus_start_matches(self):
        assert self._meta()["locus_start"] == MOCK_LOCUS_EXP.start

    def test_locus_end_matches(self):
        assert self._meta()["locus_end"] == MOCK_LOCUS_EXP.end

    def test_pop_min_matches_locus(self):
        assert self._meta()["pop_min"] == MOCK_LOCUS_EXP.pop_min


# ---------------------------------------------------------------------------
# Contraction: output type
# ---------------------------------------------------------------------------

class TestContractionOutputType:
    def test_returns_single_locus_sv(self):
        assert isinstance(_run_contraction(), ResolvedSingleLocusSV)

    def test_sv_type_is_deletion(self):
        assert _run_contraction().sv_type == SVType.DELETION

    def test_stable_id_preserved(self):
        assert _run_contraction(sv_id="craftSV.TR.DEL.009").id == "craftSV.TR.DEL.009"

    def test_haplotype_preserved(self):
        assert _run_contraction(haplotype=2).haplotype == 2


# ---------------------------------------------------------------------------
# Contraction: genomic position
# ---------------------------------------------------------------------------

class TestContractionPosition:
    def test_chrom_matches_locus(self):
        assert _run_contraction().chrom == MOCK_LOCUS_CON.chrom

    def test_position_is_locus_end_minus_deletion_length(self):
        """Contraction trims the 3′ end: position = locus_end - deletion_length."""
        sv = _run_contraction()
        assert sv.position == MOCK_LOCUS_CON.end - sv.ref_span

    def test_sequence_is_empty_string(self):
        """Deletion output carries no inserted sequence."""
        assert _run_contraction().sequence == ""


# ---------------------------------------------------------------------------
# Contraction: copy number sampling
# ---------------------------------------------------------------------------

class TestContractionCopyNumbers:
    def test_new_copies_below_ref(self):
        """new_copies must be <= ref_copies for contraction."""
        meta = _run_contraction().metadata
        assert meta["new_copies"] <= MOCK_LOCUS_CON.ref_copies

    def test_new_copies_at_least_pop_min(self):
        meta = _run_contraction().metadata
        assert meta["new_copies"] >= MOCK_LOCUS_CON.pop_min

    def test_delta_copies_positive(self):
        meta = _run_contraction().metadata
        assert meta["delta_copies"] > 0.0

    def test_delta_equals_ref_minus_new(self):
        meta = _run_contraction().metadata
        assert math.isclose(
            meta["delta_copies"],
            MOCK_LOCUS_CON.ref_copies - meta["new_copies"],
            abs_tol=1e-5,
        )

    def test_varies_across_seeds(self):
        copies = {_run_contraction(seed=s).metadata["new_copies"] for s in range(20)}
        assert len(copies) > 1


# ---------------------------------------------------------------------------
# Contraction: deletion length
# ---------------------------------------------------------------------------

class TestContractionDeletion:
    def test_deletion_length_positive(self):
        assert _run_contraction().ref_span >= 1

    def test_deletion_length_consistent_with_delta_and_motif(self):
        """deletion_length = max(1, int(motif_length × delta_copies))."""
        sv   = _run_contraction()
        meta = sv.metadata
        expected = max(1, int(MOCK_LOCUS_CON.motif_length * meta["delta_copies"]))
        assert sv.ref_span == expected

    def test_deletion_length_in_metadata(self):
        sv   = _run_contraction()
        meta = sv.metadata
        assert "deletion_length" in meta
        assert meta["deletion_length"] == sv.ref_span

    def test_deletion_length_matches_sv_length(self):
        sv = _run_contraction()
        assert sv.metadata["deletion_length"] == sv.ref_span

    def test_deletion_length_varies_across_seeds(self):
        lengths = {_run_contraction(seed=s).ref_span for s in range(20)}
        assert len(lengths) > 1


# ---------------------------------------------------------------------------
# Contraction: metadata completeness
# ---------------------------------------------------------------------------

class TestContractionMetadata:
    REQUIRED_KEYS = {
        "mechanism", "motif", "motif_length", "ref_copies",
        "pop_min", "pop_max", "new_copies", "delta_copies",
        "deletion_length", "locus_start", "locus_end",
    }

    def _meta(self, seed=42):
        return _run_contraction(seed=seed).metadata

    def test_all_required_keys_present(self):
        meta = self._meta()
        assert self.REQUIRED_KEYS.issubset(meta.keys())

    def test_mechanism_field(self):
        assert self._meta()["mechanism"] == "tandem_repeat_contraction"

    def test_motif_matches_locus(self):
        assert self._meta()["motif"] == MOCK_LOCUS_CON.motif

    def test_motif_length_matches_locus(self):
        assert self._meta()["motif_length"] == MOCK_LOCUS_CON.motif_length

    def test_locus_start_matches(self):
        assert self._meta()["locus_start"] == MOCK_LOCUS_CON.start

    def test_locus_end_matches(self):
        assert self._meta()["locus_end"] == MOCK_LOCUS_CON.end

    def test_ref_copies_matches_locus(self):
        assert self._meta()["ref_copies"] == MOCK_LOCUS_CON.ref_copies


# ---------------------------------------------------------------------------
# Reproducibility
# ---------------------------------------------------------------------------

class TestReproducibility:
    def test_expansion_same_seed_same_result(self):
        a = _run_expansion(seed=7)
        b = _run_expansion(seed=7)
        assert a.ref_span == b.ref_span
        assert a.sequence == b.sequence
        assert a.metadata["new_copies"] == b.metadata["new_copies"]

    def test_contraction_same_seed_same_result(self):
        a = _run_contraction(seed=13)
        b = _run_contraction(seed=13)
        assert a.ref_span == b.ref_span
        assert a.metadata["new_copies"] == b.metadata["new_copies"]

    def test_different_seeds_different_results(self):
        a = _run_expansion(seed=0)
        b = _run_expansion(seed=1)
        # With very high probability these differ; if not, try a wider range
        if a.sequence == b.sequence:
            results = {_run_expansion(seed=s).sequence for s in range(20)}
            assert len(results) > 1


# ---------------------------------------------------------------------------
# Fractional repeat support
# ---------------------------------------------------------------------------

class TestFractionalRepeat:
    """repeat_unit must handle float counts with partial copies at the 3' end."""

    def test_expansion_sequence_length_non_multiple_of_motif(self):
        """With non-integer delta, the inserted sequence need not be a multiple
        of motif length (the partial copy may add fewer than motif_length bases)."""
        lengths = [len(_run_expansion(seed=s).sequence) for s in range(30)]
        motif_len = MOCK_LOCUS_EXP.motif_length
        # At least one seed should produce a non-multiple-of-motif length.
        assert any(ln % motif_len != 0 for ln in lengths), (
            "Expected at least one fractional (partial) repeat across 30 seeds"
        )

    def test_contraction_deletion_length_non_multiple_of_motif(self):
        lengths = [_run_contraction(seed=s).ref_span for s in range(30)]
        motif_len = MOCK_LOCUS_CON.motif_length
        assert any(ln % motif_len != 0 for ln in lengths), (
            "Expected at least one fractional deletion length across 30 seeds"
        )


# ---------------------------------------------------------------------------
# Inheritance (contraction inherits from expansion)
# ---------------------------------------------------------------------------

class TestInheritance:
    """Verify that contraction_yaml correctly inherits from expansion_yaml."""

    def test_contraction_uses_different_sampling_range(self):
        """Expansion samples new_copies > ref; contraction samples new_copies < ref."""
        meta_exp = _run_expansion(locus=MOCK_LOCUS_EXP).metadata
        meta_con = _run_contraction(locus=MOCK_LOCUS_EXP).metadata
        assert meta_exp["new_copies"] >= MOCK_LOCUS_EXP.ref_copies
        assert meta_con["new_copies"] <= MOCK_LOCUS_EXP.ref_copies

    def test_contraction_output_type_overrides_expansion(self):
        exp_type = _run_expansion().sv_type
        con_type = _run_contraction().sv_type
        assert exp_type == SVType.INSERTION
        assert con_type == SVType.DELETION

    def test_same_locus_different_direction(self):
        """Both mechanisms can run on the same locus without error."""
        sv_exp = _run_expansion(locus=MOCK_LOCUS_EXP, seed=5)
        sv_con = _run_contraction(locus=MOCK_LOCUS_EXP, seed=5)
        assert sv_exp.sv_type == SVType.INSERTION
        assert sv_con.sv_type == SVType.DELETION
        assert sv_exp.chrom   == sv_con.chrom
        # Expansion inserts at locus_end; contraction deletes ending at locus_end.
        assert sv_exp.position == MOCK_LOCUS_EXP.end
        assert sv_con.position == MOCK_LOCUS_EXP.end - sv_con.ref_span


# ---------------------------------------------------------------------------
# svlen guarantee — every placed TR SV must have svlen >= 1
# ---------------------------------------------------------------------------

# 1-bp motif: the tightest possible case (copy_step = 1/1 = 1.0 copy = 1 bp).
MOCK_LOCUS_MONO = RepeatLocus(
    chrom="chr1",
    start=3_000_000,
    end=3_000_020,
    motif="A",
    ref_copies=20.0,
    pop_min=10.0,
    pop_max=30.0,
)

class TestSVLenGuarantee:
    """svlen must be >= 1 for every placed SV regardless of seed or motif length."""

    def test_expansion_svlen_nonzero_across_seeds(self):
        for seed in range(50):
            sv = _run_expansion(seed=seed)
            assert sv.svlen >= 1, f"seed={seed}: svlen={sv.svlen}"

    def test_contraction_svlen_nonzero_across_seeds(self):
        for seed in range(50):
            sv = _run_contraction(seed=seed)
            assert sv.svlen >= 1, f"seed={seed}: svlen={sv.svlen}"

    def test_expansion_svlen_nonzero_monomeric_motif(self):
        """1-bp motif is the hardest case: copy_step = 1.0 copy = 1 bp exactly."""
        for seed in range(50):
            sv = _run_expansion(seed=seed, locus=MOCK_LOCUS_MONO)
            assert sv.svlen >= 1, f"seed={seed}: svlen={sv.svlen}"

    def test_contraction_svlen_nonzero_monomeric_motif(self):
        for seed in range(50):
            sv = _run_contraction(seed=seed, locus=MOCK_LOCUS_MONO)
            assert sv.svlen >= 1, f"seed={seed}: svlen={sv.svlen}"

    def test_expansion_svlen_equals_sequence_length(self):
        """For insertions, svlen is len(sequence)."""
        sv = _run_expansion()
        assert sv.svlen == len(sv.sequence)

    def test_contraction_svlen_equals_ref_span(self):
        """For deletions, svlen is ref_span."""
        sv = _run_contraction()
        assert sv.svlen == sv.ref_span


# ---------------------------------------------------------------------------
# min_svlen parameter
# ---------------------------------------------------------------------------

# MOCK_LOCUS_EXP: 4-mer, ref=10, pop_max=18 → max expansion = (18-10)*4 = 32 bp
# MOCK_LOCUS_CON: 5-mer, ref=12, pop_min=3  → max contraction = (12-3)*5 = 45 bp
# Both comfortably exceed the min_svlen=20 used in these tests.

class TestMinSVLen:
    """min_svlen parameter enforces a lower bound on inserted/deleted bp."""

    def test_expansion_default_is_any_positive(self):
        """Without min_svlen the default is 1 — any positive insertion accepted."""
        svlens = [_run_expansion(seed=s).svlen for s in range(20)]
        assert all(v >= 1 for v in svlens)

    def test_contraction_default_is_any_positive(self):
        svlens = [_run_contraction(seed=s).svlen for s in range(20)]
        assert all(v >= 1 for v in svlens)

    def test_expansion_min_svlen_enforced_across_seeds(self):
        """Every expansion with min_svlen=20 must produce svlen >= 20."""
        for seed in range(50):
            sv = _run_expansion(seed=seed, params={"min_svlen": 20})
            assert sv.svlen >= 20, f"seed={seed}: svlen={sv.svlen}"

    def test_contraction_min_svlen_enforced_across_seeds(self):
        """Every contraction with min_svlen=20 must produce svlen >= 20."""
        for seed in range(50):
            sv = _run_contraction(seed=seed, params={"min_svlen": 20})
            assert sv.svlen >= 20, f"seed={seed}: svlen={sv.svlen}"

    def test_expansion_min_svlen_independent_of_contraction(self):
        """Expansion and contraction can carry different min_svlen values."""
        sv_exp = _run_expansion(params={"min_svlen": 24})
        sv_con = _run_contraction(params={"min_svlen": 10})
        assert sv_exp.svlen >= 24
        assert sv_con.svlen >= 10

    def test_expansion_min_svlen_exact_ceiling(self):
        """min_svlen equal to the locus maximum should always produce exactly that."""
        # MOCK_LOCUS_EXP max expansion = (18-10)*4 = 32 bp.
        # copy_step = 32/4 = 8; copies_bound = 10+8 = 18 = pop_max → always 32 bp.
        sv = _run_expansion(params={"min_svlen": 32})
        assert sv.svlen == 32

    def test_contraction_min_svlen_exact_ceiling(self):
        # MOCK_LOCUS_CON max contraction = (12-3)*5 = 45 bp.
        # copy_step = 45/5 = 9; copies_bound = 12-9 = 3 = pop_min → always 45 bp.
        sv = _run_contraction(params={"min_svlen": 45})
        assert sv.svlen == 45
