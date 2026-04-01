"""
Shared validation types used across all craftSV validation stages:
  - Genome loading (loader.py)
  - Config validation (config/validator.py)
  - Post-placement validation (validation/post_placement.py)

Every check follows the architecture's pattern:
    detect → classify severity → explain → suggest
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum


class Severity(str, Enum):
    ERROR   = "ERROR"
    WARNING = "WARNING"
    INFO    = "INFO"


@dataclass
class ValidationIssue:
    severity: Severity
    check:    str       # short machine-readable label, e.g. "build_chromosome_count"
    message:  str       # human-readable explanation + suggestion

    def __str__(self) -> str:
        return f"[{self.severity}] {self.check}: {self.message}"


@dataclass
class ValidationResult:
    issues: list[ValidationIssue] = field(default_factory=list)

    def add(self, severity: Severity, check: str, message: str) -> None:
        self.issues.append(ValidationIssue(severity, check, message))

    @property
    def errors(self) -> list[ValidationIssue]:
        return [i for i in self.issues if i.severity == Severity.ERROR]

    @property
    def warnings(self) -> list[ValidationIssue]:
        return [i for i in self.issues if i.severity == Severity.WARNING]

    @property
    def infos(self) -> list[ValidationIssue]:
        return [i for i in self.issues if i.severity == Severity.INFO]

    @property
    def has_errors(self) -> bool:
        return bool(self.errors)

    def __str__(self) -> str:
        return "\n".join(str(i) for i in self.issues)
