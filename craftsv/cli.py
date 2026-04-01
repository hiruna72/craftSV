"""
craftSV command-line interface.

Commands
--------
  craftsv run <config.yaml>
      Full pipeline: load config → validate → build index → assess
      feasibility → place SVs → export JSON + VCF + BED.

  craftsv expand <config.yaml> [-o OUTPUT]
      Expand a config to explicit entries and print YAML (or write to file).

  craftsv validate <config.yaml>
      Dry-run: load config → feasibility check → print report. No placement.

  craftsv index <fasta> --index-dir <dir> [--max-degeneracy N]
      Build (or rebuild) the genome index without running a full simulation.

  craftsv list-mechanisms
      Print all available mechanism types with implementation status and
      required parameters.

  craftsv generate-vcf -i INPUT_JSON -o OUTPUT_VCF [--vcf-version 4.2|4.3]
      Write a VCF from an existing craftsv_output.json.

  craftsv generate-bed -i INPUT_JSON -o OUTPUT_BASE
      Write per-haplotype VISOR BED files from an existing craftsv_output.json.
"""

from __future__ import annotations

import argparse
import contextlib
import importlib.metadata
import random
import sys
import time
from pathlib import Path

import yaml

from craftsv.config.parser import ConfigParseError, expand_config, load_config
from craftsv.config.validator import validate_config
from craftsv.export.bed_writer import write_bed
from craftsv.export.json_writer import write_json
from craftsv.export.vcf_writer import write_vcf
from craftsv.genome.indexer import build_index, index_is_fresh
from craftsv.genome.loader import load_genome
from craftsv.mechanisms.executor import MechanismExecutor
from craftsv.mechanisms.registry import OperationRegistry
from craftsv.placement.coordinator import place_svs
from craftsv.placement.feasibility import FeasibilityError, assess_feasibility


# ---------------------------------------------------------------------------
# Timing helper
# ---------------------------------------------------------------------------

@contextlib.contextmanager
def _stage(label: str):
    """Context manager that prints label on enter and elapsed time on exit.

    Usage::

        with _stage("Building genome index → /path"):
            build_index(...)

    Prints to stderr::

        Building genome index → /path ... done (1.24s)
    """
    print(f"{label} ...", end="", flush=True, file=sys.stderr)
    t0 = time.perf_counter()
    yield
    elapsed = time.perf_counter() - t0
    print(f" done ({elapsed:.2f}s)", file=sys.stderr)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args   = parser.parse_args(argv)

    if not hasattr(args, "func"):
        parser.print_help()
        return 1

    t0 = time.perf_counter()
    try:
        rc = args.func(args)
    except (ConfigParseError, FeasibilityError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    total = time.perf_counter() - t0
    print(f"Total: {total:.2f}s", file=sys.stderr)
    return rc


# ---------------------------------------------------------------------------
# Subcommand: run
# ---------------------------------------------------------------------------

def _cmd_run(args: argparse.Namespace) -> int:
    # 1. Load and validate config
    try:
        with _stage("Loading config"):
            config     = load_config(args.config)
            rng        = random.Random(config.seed)
            entries    = expand_config(config, rng=random.Random(config.seed))
            validation = validate_config(entries)
    except ConfigParseError as exc:
        print(f"Config error: {exc}", file=sys.stderr)
        return 1

    if validation.has_errors:
        print("Config validation errors:", file=sys.stderr)
        print(str(validation), file=sys.stderr)
        return 1
    for w in validation.warnings:
        print(f"  warning: {w.message}", file=sys.stderr)

    # 2. Load genome
    with _stage(f"Loading genome  {config.genome.path}"):
        genome = load_genome(
            config.genome.path,
            build=config.genome.build,
            strict=False,
            rng=random.Random(config.seed),
        )

    # 3. Build / verify genome index
    index_dir = Path(config.genome.index_dir)
    if not index_is_fresh(genome, index_dir) or args.reindex:
        with _stage(f"Building genome index → {index_dir}"):
            build_index(genome, index_dir)
    else:
        print(f"Genome index up-to-date: {index_dir}", file=sys.stderr)

    # 4. Feasibility
    try:
        with _stage("Feasibility check"):
            feasibility = assess_feasibility(
                entries, index_dir,
                on_capacity_exceeded=config.on_capacity_exceeded,
            )
    except FeasibilityError as exc:
        print(f"Feasibility error: {exc}", file=sys.stderr)
        return 1
    for w in feasibility.issues.warnings:
        print(f"  warning: {w.message}", file=sys.stderr)

    # 5. Load mechanism definitions
    with _stage("Loading mechanism definitions"):
        registry   = OperationRegistry.build_default()
        executor   = MechanismExecutor(registry)
        mech_dir   = Path(__file__).parent / "mechanisms" / "definitions"
        mechanisms = {}
        for entry in entries:
            if entry.type not in mechanisms:
                yaml_path = mech_dir / f"{entry.type.value}.yaml"
                if yaml_path.exists():
                    mechanisms[entry.type] = executor.load_mechanism(yaml_path)

    # 6. Place SVs
    with _stage(f"Placing {len(entries)} SVs"):
        result = place_svs(
            entries=entries,
            feasibility=feasibility,
            genome=genome,
            executor=executor,
            mechanisms=mechanisms,
            index_dir=index_dir,
            rng=rng,
            min_sv_distance=config.min_sv_distance,
        )
    print(
        f"  placed: {result.n_placed}  failed: {result.n_failed}  "
        f"success rate: {result.success_rate:.1%}",
        file=sys.stderr,
    )

    # 7. Export
    out_dir = Path(config.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    json_path = out_dir / "craftsv_output.json"
    with _stage(f"JSON  → {json_path}"):
        write_json(result, json_path)

    vcf_path = out_dir / "truth.vcf"
    with _stage(f"VCF   → {vcf_path}"):
        write_vcf(json_path, vcf_path, vcf_version=args.vcf_version)

    bed_base = out_dir / "truth"
    with _stage(f"BED   → {bed_base}.h1.bed  {bed_base}.h2.bed"):
        write_bed(json_path, bed_base)

    return 0


# ---------------------------------------------------------------------------
# Subcommand: expand
# ---------------------------------------------------------------------------

def _cmd_expand(args: argparse.Namespace) -> int:
    try:
        with _stage("Expanding config"):
            config  = load_config(args.config)
            rng     = random.Random(config.seed)
            entries = expand_config(config, rng=rng)
    except ConfigParseError as exc:
        print(f"Config error: {exc}", file=sys.stderr)
        return 1

    output = {
        "svs": [
            {
                "id":        e.id,
                "type":      e.type.value,
                "haplotype": e.haplotype,
                **e.params,
            }
            for e in entries
        ]
    }
    out_yaml = yaml.dump(output, sort_keys=False, allow_unicode=True)

    if args.output:
        Path(args.output).write_text(out_yaml, encoding="utf-8")
        print(f"  {len(entries)} entries written to {args.output}", file=sys.stderr)
    else:
        print(out_yaml, end="")

    return 0


# ---------------------------------------------------------------------------
# Subcommand: validate
# ---------------------------------------------------------------------------

def _cmd_validate(args: argparse.Namespace) -> int:
    """Dry-run: load config, expand, check params, assess feasibility.
    Prints a structured report and exits. No SV placement performed.
    """
    # 1. Load and validate config
    try:
        with _stage("Loading config"):
            config  = load_config(args.config)
            entries = expand_config(config, rng=random.Random(config.seed))
            result  = validate_config(entries)
    except ConfigParseError as exc:
        print(f"Config error: {exc}", file=sys.stderr)
        return 1

    print(f"\nConfig: {args.config}", file=sys.stderr)
    print(f"  SVs requested: {len(entries)}", file=sys.stderr)

    if result.has_errors:
        print("\nValidation errors:", file=sys.stderr)
        for issue in result.errors:
            print(f"  ERROR   {issue.message}", file=sys.stderr)
        for issue in result.warnings:
            print(f"  WARNING {issue.message}", file=sys.stderr)
        return 1

    for issue in result.warnings:
        print(f"  warning: {issue.message}", file=sys.stderr)

    # 2. Load genome
    with _stage(f"Loading genome  {config.genome.path}"):
        genome = load_genome(
            config.genome.path,
            build=config.genome.build,
            strict=False,
            rng=random.Random(config.seed),
        )

    # 3. Build / verify index
    index_dir = Path(config.genome.index_dir)
    if not index_is_fresh(genome, index_dir):
        with _stage(f"Building genome index → {index_dir}"):
            build_index(genome, index_dir)
    else:
        print(f"Genome index up-to-date: {index_dir}", file=sys.stderr)

    # 4. Feasibility report
    try:
        with _stage("Feasibility check"):
            feasibility = assess_feasibility(
                entries, index_dir,
                on_capacity_exceeded=config.on_capacity_exceeded,
            )
    except FeasibilityError as exc:
        print(f"\nFeasibility error: {exc}", file=sys.stderr)
        return 1

    print("\nFeasibility report:", file=sys.stderr)
    for cap in feasibility.classes:
        status = "OK" if not cap.is_over_capacity else f"REDUCED ({cap.reduction} dropped)"
        print(
            f"  {cap.label:<20}  requested={cap.requested:>4}  "
            f"available={cap.available:>6}  adjusted={cap.adjusted:>4}  {status}",
            file=sys.stderr,
        )
    for issue in feasibility.issues.warnings:
        print(f"  warning: {issue.message}", file=sys.stderr)

    total_adjusted = sum(
        feasibility.adjusted_count(e.type) for e in entries
    )
    # adjusted_count returns per-type total, so sum uniquely
    from craftsv.config.schema import MechanismType
    seen: set[MechanismType] = set()
    total_adjusted = 0
    for e in entries:
        if e.type not in seen:
            total_adjusted += feasibility.adjusted_count(e.type)
            seen.add(e.type)

    print(f"\nSummary: {total_adjusted} of {len(entries)} SVs can be placed.", file=sys.stderr)
    print("No SVs were placed (dry run).", file=sys.stderr)
    return 0


# ---------------------------------------------------------------------------
# Subcommand: index
# ---------------------------------------------------------------------------

def _cmd_index(args: argparse.Namespace) -> int:
    """Build (or rebuild) the genome index for a given FASTA file."""
    from craftsv.genome.loader import GenomeBuild

    fasta_path = Path(args.fasta)
    index_dir  = Path(args.index_dir)

    with _stage(f"Loading genome  {fasta_path}"):
        genome = load_genome(
            fasta_path,
            build=GenomeBuild.UNKNOWN,
            strict=False,
            rng=random.Random(0),
        )

    if not args.force and index_is_fresh(genome, index_dir):
        print(f"Index already up-to-date: {index_dir}", file=sys.stderr)
        print("Use --force to rebuild.", file=sys.stderr)
        return 0

    with _stage(f"Building genome index → {index_dir}"):
        build_index(genome, index_dir, en_max_degeneracy=args.max_degeneracy)

    # Print a brief summary of what was indexed
    from craftsv.genome.indexer import load_en_sites
    en_sites = load_en_sites(index_dir)
    print(f"  EN sites indexed: {len(en_sites)}", file=sys.stderr)
    print(f"  Chromosomes:      {genome.chromosome_count}", file=sys.stderr)
    print(f"  Index directory:  {index_dir}", file=sys.stderr)
    return 0


# ---------------------------------------------------------------------------
# Subcommand: list-mechanisms
# ---------------------------------------------------------------------------

# Status table: mechanism type → (status_label, required_user_params)
_MECHANISM_STATUS: dict[str, tuple[str, list[str]]] = {
    "retrotransposition_alu":  ("live",  ["subfamily"]),
    "retrotransposition_l1":   ("stub",  ["subfamily"]),
    "retrotransposition_sva":  ("stub",  []),
    "nahr_deletion":           ("stub",  []),
    "nahr_inversion":          ("stub",  []),
    "nahr_duplication":        ("stub",  []),
    "nahr_translocation":      ("stub",  []),
    "tandem_repeat_expansion": ("stub",  []),
}


def _cmd_list_mechanisms(_args: argparse.Namespace) -> int:
    """Print all mechanism types with implementation status and required params."""
    col_w = 26
    print(f"{'MECHANISM':<{col_w}}  {'STATUS':<6}  REQUIRED PARAMS")
    print("-" * 60)
    for name, (status, params) in _MECHANISM_STATUS.items():
        params_str = ", ".join(params) if params else "(none)"
        marker = "✓" if status == "live" else "·"
        print(f"{marker} {name:<{col_w - 2}}  {status:<6}  {params_str}")
    print()
    print("✓ = fully implemented   · = stub (not yet simulated)")
    return 0


# ---------------------------------------------------------------------------
# Subcommand: generate-vcf
# ---------------------------------------------------------------------------

def _cmd_generate_vcf(args: argparse.Namespace) -> int:
    with _stage(f"Writing VCF (v{args.vcf_version}) → {args.output}"):
        write_vcf(args.input, args.output, vcf_version=args.vcf_version)
    return 0


# ---------------------------------------------------------------------------
# Subcommand: generate-bed
# ---------------------------------------------------------------------------

def _cmd_generate_bed(args: argparse.Namespace) -> int:
    with _stage(f"Writing BED → {args.output}.h1.bed  {args.output}.h2.bed"):
        write_bed(args.input, args.output)
    return 0


# ---------------------------------------------------------------------------
# Argument parser
# ---------------------------------------------------------------------------

def _build_parser() -> argparse.ArgumentParser:
    try:
        version = importlib.metadata.version("craftsv")
    except importlib.metadata.PackageNotFoundError:
        version = "unknown"

    parser = argparse.ArgumentParser(
        prog="craftsv",
        description="Mechanism-driven structural variant simulator.",
    )
    parser.add_argument(
        "--version", "-V",
        action="version",
        version=f"craftsv {version}",
    )
    sub = parser.add_subparsers(dest="command")

    # run
    p_run = sub.add_parser("run", help="Run the full simulation pipeline.")
    p_run.add_argument("config", help="Path to craftSV config YAML.")
    p_run.add_argument(
        "--vcf-version", default="4.2", choices=["4.2", "4.3"],
        dest="vcf_version",
        help="VCF format version (default: 4.2).",
    )
    p_run.add_argument(
        "--reindex", action="store_true",
        help="Force rebuild of the genome index even if already fresh.",
    )
    p_run.set_defaults(func=_cmd_run)

    # expand
    p_exp = sub.add_parser("expand", help="Expand config to explicit SV entries.")
    p_exp.add_argument("config", help="Path to craftSV config YAML.")
    p_exp.add_argument("-o", "--output", default=None,
                       help="Write expanded YAML to file (default: stdout).")
    p_exp.set_defaults(func=_cmd_expand)

    # validate
    p_val = sub.add_parser(
        "validate",
        help="Dry-run: check config and feasibility without placing SVs.",
    )
    p_val.add_argument("config", help="Path to craftSV config YAML.")
    p_val.set_defaults(func=_cmd_validate)

    # index
    p_idx = sub.add_parser(
        "index",
        help="Build the genome index for a FASTA file.",
    )
    p_idx.add_argument("fasta", help="Path to reference FASTA.")
    p_idx.add_argument(
        "--index-dir", required=True, dest="index_dir",
        help="Directory to write index files into.",
    )
    p_idx.add_argument(
        "--max-degeneracy", type=int, default=2, dest="max_degeneracy",
        help="Maximum mismatches allowed in EN motif (default: 2).",
    )
    p_idx.add_argument(
        "--force", action="store_true",
        help="Rebuild even if index is already up-to-date.",
    )
    p_idx.set_defaults(func=_cmd_index)

    # list-mechanisms
    p_lst = sub.add_parser(
        "list-mechanisms",
        help="Show available mechanism types and their implementation status.",
    )
    p_lst.set_defaults(func=_cmd_list_mechanisms)

    # generate-vcf
    p_vcf = sub.add_parser("generate-vcf", help="Write VCF from craftsv_output.json.")
    p_vcf.add_argument("-i", "--input",  required=True, help="craftsv_output.json path.")
    p_vcf.add_argument("-o", "--output", required=True, help="Output VCF path.")
    p_vcf.add_argument(
        "--vcf-version", default="4.2", choices=["4.2", "4.3"],
        dest="vcf_version",
        help="VCF format version (default: 4.2).",
    )
    p_vcf.set_defaults(func=_cmd_generate_vcf)

    # generate-bed
    p_bed = sub.add_parser("generate-bed", help="Write VISOR BED from craftsv_output.json.")
    p_bed.add_argument("-i", "--input",  required=True, help="craftsv_output.json path.")
    p_bed.add_argument("-o", "--output", required=True,
                       help="Base path for output BED files (<output>.h1.bed, <output>.h2.bed).")
    p_bed.set_defaults(func=_cmd_generate_bed)

    return parser
