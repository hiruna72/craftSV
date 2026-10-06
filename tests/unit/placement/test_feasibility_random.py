"""Feasibility handling of random_insertion / random_deletion: no check, a warning."""

from pathlib import Path

import pytest

from craftsv.config.schema import ExplicitEntry, MechanismType, OnCapacityExceeded
from craftsv.placement.feasibility import ClassCapacity, assess_feasibility

RI = MechanismType.RANDOM_INSERTION
RD = MechanismType.RANDOM_DELETION
IDX = Path("/nonexistent_idx")   # never read for random-only configs


def _e(mtype, n):
    tag = "RNDINS.INS" if mtype == RI else "RNDDEL.DEL"
    return ExplicitEntry(id=f"craftSV.{tag}.{n:03d}", type=mtype, haplotype=1)


def _cap(report, mtype):
    return next(c for c in report.classes if c.label == mtype.value)


class TestRandomFeasibility:
    def test_class_present_and_unchecked(self):
        report = assess_feasibility([_e(RI, 1), _e(RI, 2)], IDX)
        cap = _cap(report, RI)
        assert cap.requested == 2 and cap.adjusted == 2 and cap.checked is False

    def test_warning_names_the_mechanism(self):
        report = assess_feasibility([_e(RD, 1)], IDX)
        w = [i for i in report.issues.warnings if i.check == "random_not_checked"]
        assert len(w) == 1 and "random_deletion" in w[0].message
        assert "No feasibility check" in w[0].message

    def test_one_warning_per_mechanism(self):
        report = assess_feasibility([_e(RI, 1), _e(RD, 1), _e(RI, 2)], IDX)
        checks = [i.check for i in report.issues.warnings if i.check == "random_not_checked"]
        assert len(checks) == 2

    def test_no_warning_without_random_entries(self):
        report = assess_feasibility(
            [ExplicitEntry(id="craftSV.NAHR.DEL.001", type=MechanismType.NAHR_DELETION, haplotype=1)], IDX)
        assert not [i for i in report.issues.warnings if i.check == "random_not_checked"]

    def test_never_over_capacity(self):
        cap = _cap(assess_feasibility([_e(RI, n) for n in range(1, 500)], IDX), RI)
        assert not cap.is_over_capacity and cap.reduction == 0

    def test_fail_policy_does_not_raise(self):
        report = assess_feasibility([_e(RI, n) for n in range(1, 500)], IDX,
                                    on_capacity_exceeded=OnCapacityExceeded.FAIL)
        assert _cap(report, RI).adjusted == 499

    def test_no_errors(self):
        assert not assess_feasibility([_e(RI, 1), _e(RD, 1)], IDX).has_errors

    def test_adjusted_count_by_type(self):
        report = assess_feasibility([_e(RI, 1), _e(RI, 2), _e(RD, 1)], IDX)
        assert report.adjusted_count(RI) == 2 and report.adjusted_count(RD) == 1

    def test_not_reported_as_index_stub(self):
        report = assess_feasibility([_e(RI, 1)], IDX)
        assert not [i for i in report.issues.warnings if i.check == "index_stub"]


class TestClassCapacityChecked:
    def test_default_is_checked(self):
        assert ClassCapacity("x", 5, 3, 3).checked is True

    def test_checked_over_capacity_unchanged(self):
        c = ClassCapacity("x", 5, 3, 3)
        assert c.is_over_capacity and c.reduction == 2

    def test_unchecked_never_over_capacity(self):
        c = ClassCapacity("x", 5, 0, 5, checked=False)
        assert not c.is_over_capacity and c.reduction == 0
