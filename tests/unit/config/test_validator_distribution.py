"""Validator handling of distribution parameters.

Fixed distributions (the default) must not be user-supplied; those marked
``user_overridable`` in the mechanism YAML are validated when supplied.
Uses a synthetic mechanism dict so it does not depend on which mechanisms
are registered in MechanismType.
"""

from __future__ import annotations

from craftsv.config.schema import ExplicitEntry, MechanismType
from craftsv.config.validator import _check_entry_params
from craftsv.validation.types import Severity, ValidationResult

MECH = {
    "parameters": {
        "fixed": {"type": "distribution", "family": "uniform", "min": 1, "max": 2},
        "size": {"type": "distribution", "family": "loguniform",
                 "min": 50, "max": 10_000, "user_overridable": True,
                 "min_allowed": 1},
    }
}


def _check(**params) -> ValidationResult:
    entry = ExplicitEntry(id="craftSV.TPRT.INS.001",
                          type=MechanismType.RETROTRANSPOSITION_ALU,
                          haplotype=1, **params)
    result = ValidationResult()
    _check_entry_params(entry, MECH, result)
    return result


def _checks(result: ValidationResult) -> set[str]:
    return {i.check for i in result.issues}


class TestOverridableDistribution:
    def test_not_supplied_is_ok(self):
        assert not _check().issues

    def test_shorthand_ok(self):
        assert not _check(size=[100, 2000]).issues

    def test_full_mapping_ok(self):
        assert not _check(size={"family": "uniform", "min": 100, "max": 200}).issues

    def test_inverted_bounds_is_error(self):
        r = _check(size=[2000, 100])
        assert r.has_errors and "param_distribution_invalid" in _checks(r)

    def test_non_numeric_is_error(self):
        assert _check(size=["a", "b"]).has_errors

    def test_scalar_is_error(self):
        assert _check(size=500).has_errors

    def test_unknown_family_is_error(self):
        assert _check(size={"family": "zipf"}).has_errors

    def test_min_below_min_allowed_is_error(self):
        r = _check(size={"family": "uniform", "min": 0, "max": 3})
        assert "param_distribution_invalid" in _checks(r)
        assert ">= 1" in r.issues[0].message

    def test_unbounded_normal_is_error(self):
        assert _check(size={"family": "normal", "mean": 10, "sd": 50}).has_errors

    def test_unbounded_exponential_is_error(self):
        assert _check(size={"family": "exponential", "mean": 5}).has_errors

    def test_normal_with_min_ok(self):
        assert not _check(size={"family": "normal", "mean": 500, "sd": 100, "min": 50}).issues

    def test_error_message_names_entry_and_param(self):
        msg = _check(size=[2000, 100]).issues[0].message
        assert "craftSV.TPRT.INS.001" in msg and "'size'" in msg


class TestFixedDistribution:
    def test_user_value_warns_not_errors(self):
        r = _check(fixed=[5, 6])
        assert not r.has_errors
        assert "param_not_overridable" in _checks(r)
        assert r.issues[0].severity == Severity.WARNING

    def test_not_supplied_is_silent(self):
        assert "param_not_overridable" not in _checks(_check())
