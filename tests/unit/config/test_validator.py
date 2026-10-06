"""
Tests for craftsv.config.validator.

validate_config() checks expanded ExplicitEntry objects against mechanism
YAML definitions. The Alu YAML is the only populated definition, so tests
for unknown params, missing params, and enum validation all use Alu entries.
Other mechanism types hit the "YAML missing / stub" path.
"""

from __future__ import annotations

from craftsv.config.schema import ExplicitEntry, MechanismType
from craftsv.config.validator import validate_config
from craftsv.validation.types import Severity


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _alu(sv_id: str = "craftSV.TPRT.INS.001", haplotype: int = 1,
         **params) -> ExplicitEntry:
    return ExplicitEntry(id=sv_id, type=MechanismType.RETROTRANSPOSITION_ALU,
                         haplotype=haplotype, **params)


def _nahr_del(sv_id: str = "craftSV.NAHR.DEL.001",
              haplotype: int = 1, **params) -> ExplicitEntry:
    return ExplicitEntry(id=sv_id, type=MechanismType.NAHR_DELETION,
                         haplotype=haplotype, **params)


# ---------------------------------------------------------------------------
# Valid entries produce no errors
# ---------------------------------------------------------------------------

class TestValidEntries:
    def test_valid_alu_no_errors(self):
        result = validate_config([_alu(subfamily="AluYa5")])
        assert not result.has_errors

    def test_valid_alu_no_warnings(self):
        result = validate_config([_alu(subfamily="AluYa5")])
        checks = {w.check for w in result.warnings}
        assert "param_unknown" not in checks

    def test_multiple_valid_alu_entries(self):
        entries = [
            _alu("craftSV.TPRT.INS.001", subfamily="AluYa5"),
            _alu("craftSV.TPRT.INS.002", subfamily="AluYb8"),
        ]
        result = validate_config(entries)
        assert not result.has_errors

    def test_empty_list_no_issues(self):
        result = validate_config([])
        assert not result.has_errors
        assert not result.warnings


# ---------------------------------------------------------------------------
# Missing required param
# ---------------------------------------------------------------------------

class TestMissingRequiredParam:
    def test_missing_subfamily_is_error(self):
        result = validate_config([_alu()])   # no subfamily
        errors = [e for e in result.errors if e.check == "param_required"]
        assert errors

    def test_error_mentions_param_name(self):
        result = validate_config([_alu()])
        errors = [e for e in result.errors if e.check == "param_required"]
        assert any("subfamily" in e.message for e in errors)

    def test_error_mentions_sv_id(self):
        result = validate_config([_alu("craftSV.TPRT.INS.007")])
        errors = [e for e in result.errors if e.check == "param_required"]
        assert any("craftSV.TPRT.INS.007" in e.message for e in errors)

    def test_error_severity_is_error(self):
        result = validate_config([_alu()])
        errors = [e for e in result.errors if e.check == "param_required"]
        assert all(e.severity == Severity.ERROR for e in errors)


# ---------------------------------------------------------------------------
# Unknown param
# ---------------------------------------------------------------------------

class TestUnknownParam:
    def test_unknown_param_is_warning(self):
        result = validate_config([_alu(subfamily="AluYa5", typo_param="x")])
        warnings = [w for w in result.warnings if w.check == "param_unknown"]
        assert warnings

    def test_unknown_param_mentions_key(self):
        result = validate_config([_alu(subfamily="AluYa5", typo_param="x")])
        warnings = [w for w in result.warnings if w.check == "param_unknown"]
        assert any("typo_param" in w.message for w in warnings)

    def test_unknown_param_does_not_error(self):
        result = validate_config([_alu(subfamily="AluYa5", extra="x")])
        assert not result.has_errors


# ---------------------------------------------------------------------------
# Enum validation
# ---------------------------------------------------------------------------

class TestEnumParam:
    def test_invalid_enum_value_is_error(self):
        result = validate_config([_alu(subfamily="AluZZZ")])
        errors = [e for e in result.errors if e.check == "param_enum_invalid"]
        assert errors

    def test_invalid_enum_mentions_value(self):
        result = validate_config([_alu(subfamily="AluZZZ")])
        errors = [e for e in result.errors if e.check == "param_enum_invalid"]
        assert any("AluZZZ" in e.message for e in errors)

    def test_invalid_enum_mentions_allowed_set(self):
        result = validate_config([_alu(subfamily="AluZZZ")])
        errors = [e for e in result.errors if e.check == "param_enum_invalid"]
        assert any("AluYa5" in e.message for e in errors)

    def test_all_valid_alu_subfamilies_accepted(self):
        valid = ["AluYa5", "AluYb8", "AluY", "AluSx", "AluJb"]
        for subfamily in valid:
            result = validate_config([_alu(subfamily=subfamily)])
            enum_errors = [e for e in result.errors if e.check == "param_enum_invalid"]
            assert not enum_errors, f"{subfamily} should be valid"


# ---------------------------------------------------------------------------
# Mechanism YAML missing / stub (other mechanism types)
# ---------------------------------------------------------------------------

class TestMissingMechanismYaml:
    def test_stub_mechanism_produces_warning(self):
        result = validate_config([_nahr_del()])
        checks = {w.check for w in result.warnings}
        assert "mechanism_yaml_missing" in checks

    def test_stub_mechanism_no_error(self):
        result = validate_config([_nahr_del()])
        assert not result.has_errors

    def test_stub_warning_mentions_mechanism(self):
        result = validate_config([_nahr_del()])
        warnings = [w for w in result.warnings if w.check == "mechanism_yaml_missing"]
        assert any("nahr_deletion" in w.message for w in warnings)


# ---------------------------------------------------------------------------
# Distribution params not checked
# ---------------------------------------------------------------------------

class TestDistributionParamsNotChecked:
    def test_distribution_params_not_user_supplied_no_error(self):
        # poly_a_length and tsd_length are distribution params — they must NOT
        # be required from the user; only subfamily (enum) is required.
        result = validate_config([_alu(subfamily="AluYa5")])
        required_errors = [e for e in result.errors if e.check == "param_required"]
        names = [e.message for e in required_errors]
        assert not any("poly_a_length" in n or "tsd_length" in n for n in names)


class TestRandomMechanisms:
    def _rnd(self, mtype, **params):
        return ExplicitEntry(id="craftSV.RNDINS.INS.001", type=mtype,
                             haplotype=1, **params)

    def test_no_params_valid(self):
        r = validate_config([self._rnd(MechanismType.RANDOM_INSERTION)])
        assert not r.issues

    def test_size_and_gc_valid(self):
        r = validate_config([self._rnd(MechanismType.RANDOM_INSERTION,
                                       size=[100, 2000], gc=0.5)])
        assert not r.issues

    def test_bad_size_is_error(self):
        r = validate_config([self._rnd(MechanismType.RANDOM_INSERTION, size=[2000, 100])])
        assert r.has_errors

    def test_deletion_inherits_size_parameter(self):
        # size is declared only in random_insertion.yaml; deletion must see it.
        r = validate_config([self._rnd(MechanismType.RANDOM_DELETION, size=[100, 2000])])
        assert not r.issues

    def test_unknown_param_warns(self):
        r = validate_config([self._rnd(MechanismType.RANDOM_INSERTION, motif="ACGT")])
        assert [i.check for i in r.issues] == ["param_unknown"]
