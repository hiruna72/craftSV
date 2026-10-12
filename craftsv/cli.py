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

  craftsv generate-vcf -i INPUT_JSON -o OUTPUT_VCF [-g REFERENCE_FASTA] [--vcf-version 4.2|4.3]
      Write a VCF from an existing craftsv_output.json. Pass the reference
      (-g) to get real REF bases and contig lengths, as `craftsv run` writes.

  craftsv generate-bed -i INPUT_JSON -o OUTPUT_BASE
      Write per-haplotype VISOR BED files from an existing craftsv_output.json.
"""

from __future__ import annotations

import argparse
import contextlib
import importlib.metadata
import logging
import random
import sys
import time
from pathlib import Path

import yaml

from craftsv.config.parser import ConfigParseError, expand_config, load_config
from craftsv.config.validator import validate_config
from craftsv.export.bed_writer import write_bed
from craftsv.export.json_writer import write_json
from craftsv.export.vcf_writer import bgzip_and_index, write_vcf
from craftsv.genome.indexer import (
    build_index,
    index_has_data,
    index_is_fresh,
    index_stale_reason,
    load_en_sites,
    parse_bed_regions,
    parse_tr_catalog,
)
from craftsv.genome.loader import load_genome
from craftsv.mechanisms.executor import MechanismExecutor
from craftsv.mechanisms.registry import OperationRegistry
from craftsv.placement.coordinator import place_svs
from craftsv.placement.feasibility import FeasibilityError, assess_feasibility
from craftsv.placement.random_regions import build_random_region_pool


# ---------------------------------------------------------------------------
# Timing helper
# ---------------------------------------------------------------------------

@contextlib.contextmanager
def _stage(label: str, *, multiline: bool = False):
    """Context manager that prints label on enter and elapsed time on exit.

    Default (single line):
        Building genome index → /path ... done (1.24s)

    multiline=True — for stages that emit log lines inside the block:
        Feasibility check ...
          EN sites available: 34479601
          done (0.00s)
    """
    if multiline:
        print(f"{label} ...", file=sys.stderr)
    else:
        print(f"{label} ...", end="", flush=True, file=sys.stderr)
    t0 = time.perf_counter()
    yield
    elapsed = time.perf_counter() - t0
    if multiline:
        print(f"  done ({elapsed:.2f}s)", file=sys.stderr)
    else:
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

    try:
        _version = importlib.metadata.version("craftsv")
    except importlib.metadata.PackageNotFoundError:
        _version = "unknown"
    print(f"craftSV {_version}")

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
# Logging configuration
# ---------------------------------------------------------------------------

def _configure_logging(verbosity: int) -> None:
    """Set up the craftsv logger based on -v count.

    0  →  WARNING  (default — only warnings and errors)
    1  →  INFO     (per-mechanism placement breakdown)
    2+ →  DEBUG    (per-SV placement events, live during placement)
    """
    levels = {0: logging.WARNING, 1: logging.INFO}
    level  = levels.get(verbosity, logging.DEBUG)

    craftsv_log = logging.getLogger("craftsv")
    craftsv_log.setLevel(level)
    craftsv_log.propagate = False

    if not craftsv_log.handlers:
        handler = logging.StreamHandler(sys.stderr)
        handler.setFormatter(logging.Formatter("%(message)s"))
        craftsv_log.addHandler(handler)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _entries_to_yaml(entries: list) -> str:
    """Serialise a list of ExplicitEntry objects to a YAML string."""
    data = {
        "svs": [
            {"id": e.id, "type": e.type.value, "haplotype": e.haplotype, **e.params}
            for e in entries
        ]
    }
    return yaml.dump(data, sort_keys=False, allow_unicode=True)


def _load_random_pool(config, entries: list, genome, allowed_chroms):
    """Build the random_* sampling pool when the config uses those mechanisms.

    Returns None when no random_insertion / random_deletion entries exist.
    Whole chromosomes are used unless config.random_regions_bed is set.
    """
    from craftsv.placement.feasibility import _RANDOM_TYPES
    if not any(e.type in _RANDOM_TYPES for e in entries):
        return None
    with _stage("Building random sampling regions"):
        bed = (parse_bed_regions(config.random_regions_bed)
               if config.random_regions_bed is not None else None)
        pool = build_random_region_pool(
            {c: genome.chromosome_length(c) for c in genome.chromosomes},
            allowed_chroms=allowed_chroms,
            bed_regions=bed,
        )
        source = "BED" if bed is not None else "whole chromosomes"
        print(f"  {len(pool):,} region(s), {pool.total_bases:,} bp ({source}) ",
              end="", flush=True, file=sys.stderr)
    for note in pool.notes:
        print(f"  warning: {note}", file=sys.stderr)
    if pool.total_bases == 0:
        print("  warning: no usable regions for random_insertion / random_deletion "
              "(check random_regions_bed and allowed_chromosomes); these SVs will "
              "fail placement.", file=sys.stderr)
    return pool


# ---------------------------------------------------------------------------
# Subcommand: run
# ---------------------------------------------------------------------------

def _cmd_run(args: argparse.Namespace) -> int:
    _configure_logging(args.verbosity)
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

    # Write expanded config immediately so the user can inspect it while the run proceeds
    out_dir = Path(config.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    expanded_path = out_dir / "expanded_config.yaml"
    with _stage(f"Expanded config → {expanded_path}"):
        expanded_path.write_text(_entries_to_yaml(entries), encoding="utf-8")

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
    if args.reindex:
        with _stage(f"Building genome index → {index_dir}"):
            build_index(genome, index_dir, force=True)
    else:
        _ensure_index(genome, index_dir, rebuild_hint="--reindex")

    # 4. Load index sites (only pools needed by this config)
    from craftsv.placement.feasibility import _TPRT_TYPES, _TR_TYPES
    en_sites: list = []
    tr_loci = None
    needs_en = any(e.type in _TPRT_TYPES for e in entries)
    needs_tr = any(e.type in _TR_TYPES   for e in entries)
    allowed_chroms  = config.allowed_chromosomes   # None = genome-wide
    min_en_quality  = config.min_en_site_quality   # None = no quality filter
    allowed_regions = (
        parse_bed_regions(config.allowed_regions_bed)
        if config.allowed_regions_bed is not None else None
    )
    if needs_en:
        with _stage("Loading EN sites"):
            en_sites = load_en_sites(
                index_dir,
                allowed_chroms=allowed_chroms,
                min_quality=min_en_quality,
                allowed_regions=allowed_regions,
            )
            parts = []
            if allowed_chroms:
                parts.append(f"{len(allowed_chroms)} chrom(s)")
            if min_en_quality is not None:
                parts.append(f"quality≥{min_en_quality}")
            if allowed_regions is not None:
                parts.append(f"{len(allowed_regions)} BED region(s)")
            suffix = f" (filtered: {', '.join(parts)})" if parts else ""
            print(f"  {len(en_sites):,} EN sites loaded{suffix} ",
                  end="", flush=True, file=sys.stderr)

    if needs_tr and config.repeat_loci_catalog is not None:
        with _stage("Loading TR catalog"):
            tr_loci = parse_tr_catalog(
                config.repeat_loci_catalog,
                allowed_chroms=allowed_chroms,
            )
            print(
                f"  {len(tr_loci):,} loci  "
                f"(expansion={len(tr_loci.expansion_indices):,}  "
                f"contraction={len(tr_loci.contraction_indices):,}) ",
                end="", flush=True, file=sys.stderr,
            )

    random_pool = _load_random_pool(config, entries, genome, allowed_chroms)

    # 5. Feasibility
    try:
        with _stage("Feasibility check"):
            feasibility = assess_feasibility(
                entries, index_dir,
                on_capacity_exceeded=config.on_capacity_exceeded,
                en_sites=en_sites if needs_en else None,
                tr_loci=tr_loci,
                allowed_chroms=allowed_chroms,
                allowed_regions=allowed_regions,
            )
    except FeasibilityError as exc:
        print(f"Feasibility error: {exc}", file=sys.stderr)
        return 1
    for w in feasibility.issues.warnings:
        print(f"  warning: {w.message}", file=sys.stderr)

    # 6. Load mechanism definitions
    with _stage("Loading mechanism definitions"):
        registry   = OperationRegistry.build_default()
        executor   = MechanismExecutor(registry, element_db=config.element_db)
        mech_dir   = Path(__file__).parent / "mechanisms" / "definitions"
        mechanisms = {}
        for entry in entries:
            if entry.type not in mechanisms:
                yaml_path = mech_dir / f"{entry.type.value}.yaml"
                if yaml_path.exists():
                    mechanisms[entry.type] = executor.load_mechanism(yaml_path)

    # 7. Place SVs
    with _stage(f"Placing {len(entries)} SVs", multiline=True):
        result = place_svs(
            entries=entries,
            feasibility=feasibility,
            genome=genome,
            executor=executor,
            mechanisms=mechanisms,
            index_dir=index_dir,
            rng=rng,
            min_sv_distance=config.min_sv_distance,
            en_sites=en_sites if needs_en else None,
            tr_loci=tr_loci,
            allowed_chroms=allowed_chroms,
            allowed_regions=allowed_regions,
            random_pool=random_pool,
        )
    n_hap1 = sum(1 for r in result.placed if r.entry.haplotype == 1)
    n_hap2 = sum(1 for r in result.placed if r.entry.haplotype == 2)
    print(
        f"  placed: {result.n_placed}  (hap1: {n_hap1}  hap2: {n_hap2})  "
        f"failed: {result.n_failed}  success rate: {result.success_rate:.1%}",
        file=sys.stderr,
    )

    # 7. Export
    json_path = out_dir / "craftsv_output.json"
    with _stage(f"JSON  → {json_path}"):
        write_json(result, json_path)

    vcf_path = out_dir / "truth.vcf"
    contig_lengths = {c: genome.chromosome_length(c) for c in genome.chromosomes}
    with _stage(f"VCF   → {vcf_path}"):
        write_vcf(json_path, vcf_path, vcf_version=args.vcf_version,
                  contig_lengths=contig_lengths, genome=genome)
    with _stage(f"VCF   → {vcf_path}.gz  (bgzip + tabix)"):
        bgzip_and_index(vcf_path)

    bed_base = out_dir / "truth"
    with _stage(f"VISOR BED → {bed_base}.h1.bed  {bed_base}.h2.bed"):
        write_bed(json_path, bed_base, contig_order=list(contig_lengths))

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

    out_yaml = _entries_to_yaml(entries)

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
    _configure_logging(args.verbosity)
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
    _ensure_index(genome, index_dir, rebuild_hint="'craftsv index --force'")

    # 4. Load index sites
    from craftsv.placement.feasibility import _TPRT_TYPES, _TR_TYPES
    en_sites: list = []
    tr_loci = None
    needs_en = any(e.type in _TPRT_TYPES for e in entries)
    needs_tr = any(e.type in _TR_TYPES   for e in entries)
    allowed_chroms  = config.allowed_chromosomes
    min_en_quality  = config.min_en_site_quality
    allowed_regions = (
        parse_bed_regions(config.allowed_regions_bed)
        if config.allowed_regions_bed is not None else None
    )
    if needs_en:
        with _stage("Loading EN sites"):
            en_sites = load_en_sites(
                index_dir,
                allowed_chroms=allowed_chroms,
                min_quality=min_en_quality,
                allowed_regions=allowed_regions,
            )
            parts = []
            if allowed_chroms:
                parts.append(f"{len(allowed_chroms)} chrom(s)")
            if min_en_quality is not None:
                parts.append(f"quality≥{min_en_quality}")
            if allowed_regions is not None:
                parts.append(f"{len(allowed_regions)} BED region(s)")
            suffix = f" (filtered: {', '.join(parts)})" if parts else ""
            print(f"  {len(en_sites):,} EN sites loaded{suffix} ",
                  end="", flush=True, file=sys.stderr)

    if needs_tr and config.repeat_loci_catalog is not None:
        with _stage("Loading TR catalog"):
            tr_loci = parse_tr_catalog(
                config.repeat_loci_catalog,
                allowed_chroms=allowed_chroms,
            )
            print(
                f"  {len(tr_loci):,} loci  "
                f"(expansion={len(tr_loci.expansion_indices):,}  "
                f"contraction={len(tr_loci.contraction_indices):,}) ",
                end="", flush=True, file=sys.stderr,
            )

    random_pool = _load_random_pool(config, entries, genome, allowed_chroms)

    # 5. Feasibility report
    try:
        with _stage("Feasibility check"):
            feasibility = assess_feasibility(
                entries, index_dir,
                on_capacity_exceeded=config.on_capacity_exceeded,
                en_sites=en_sites if needs_en else None,
                tr_loci=tr_loci,
                allowed_chroms=allowed_chroms,
                allowed_regions=allowed_regions,
            )
    except FeasibilityError as exc:
        print(f"\nFeasibility error: {exc}", file=sys.stderr)
        return 1

    print("\nFeasibility report:", file=sys.stderr)
    for cap in feasibility.classes:
        if not cap.checked:
            status, avail = "not checked", "n/a"
        else:
            status = "OK" if not cap.is_over_capacity else f"REDUCED ({cap.reduction} dropped)"
            avail  = str(cap.available)
        print(
            f"  {cap.label:<20}  requested={cap.requested:>4}  "
            f"available={avail:>6}  adjusted={cap.adjusted:>4}  {status}",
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

def _ensure_index(genome, index_dir: Path, *, rebuild_hint: str) -> None:
    """Use the index in *index_dir* if fresh, warn and use it if stale, or
    build it if absent."""
    reason = index_stale_reason(genome, index_dir)
    if reason is None:
        print(f"Genome index up-to-date: {index_dir}", file=sys.stderr)
    elif index_has_data(index_dir):
        print(
            f"  warning: {reason} — proceeding with existing index. "
            f"Use {rebuild_hint} to rebuild, or 'craftsv index --refresh-manifest' "
            f"to trust it for this genome.",
            file=sys.stderr,
        )
    else:
        with _stage(f"Building genome index → {index_dir}"):
            build_index(genome, index_dir)


def _cmd_index(args: argparse.Namespace) -> int:
    """Build (or rebuild) the genome index for a given FASTA file."""
    from craftsv.genome.loader import GenomeBuild
    from craftsv.genome.indexer import refresh_manifest

    fasta_path = Path(args.fasta)
    index_dir  = Path(args.index_dir)

    if args.refresh_manifest and (args.force or args.write_tsv):
        print("Error: --refresh-manifest cannot be combined with --force or --write-tsv.",
              file=sys.stderr)
        return 1

    with _stage(f"Loading genome  {fasta_path}"):
        genome = load_genome(
            fasta_path,
            build=GenomeBuild.UNKNOWN,
            strict=False,
            rng=random.Random(0),
        )

    if args.refresh_manifest:
        try:
            with _stage(f"Refreshing index manifest → {index_dir}"):
                refresh_manifest(genome, index_dir)
        except FileNotFoundError as exc:
            print(f"Error: {exc}", file=sys.stderr)
            return 1
        return 0

    if not args.force and index_is_fresh(genome, index_dir):
        print(f"Index already up-to-date: {index_dir}", file=sys.stderr)
        print("Use --force to rebuild.", file=sys.stderr)
        return 0

    with _stage(f"Building genome index → {index_dir}"):
        build_index(genome, index_dir, en_max_degeneracy=args.max_degeneracy,
                    force=True, write_tsv=args.write_tsv)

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
    "retrotransposition_alu":    ("live",  ["subfamily"]),
    "retrotransposition_l1":     ("live",  ["subfamily"]),
    "retrotransposition_sva":    ("live",  ["subfamily"]),
    "tandem_repeat_expansion":   ("live",  []),
    "tandem_repeat_contraction": ("live",  []),
    "random_insertion":          ("live",  []),
    "random_deletion":           ("live",  []),
    "nahr_deletion":             ("stub",  []),
    "nahr_inversion":            ("stub",  []),
    "nahr_duplication":          ("stub",  []),
    "nahr_translocation":        ("stub",  []),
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
    genome = None
    contig_lengths = None
    if args.genome:
        from craftsv.export.json_writer import load_json
        from craftsv.genome.loader import FastaGenome

        genome_path = Path(args.genome)
        if not genome_path.exists():
            print(f"Genome FASTA not found: {genome_path}", file=sys.stderr)
            return 1
        genome = FastaGenome(genome_path)
        contig_lengths = {c: genome.chromosome_length(c) for c in genome.chromosomes}

        # A reference that does not match the JSON would otherwise surface as a
        # bare KeyError / ValueError from the first failed fetch.
        used: set[str] = set()
        beyond: list[str] = []
        for rec in load_json(args.input):
            if rec.get("status") != "placed":
                continue
            if rec.get("chrom"):
                used.add(rec["chrom"])
                end = rec["position"] + (rec.get("ref_span") or 0)
                if end > contig_lengths.get(rec["chrom"], end):
                    beyond.append(rec["id"])
            for bp in (rec.get("breakpoint_a"), rec.get("breakpoint_b")):
                if bp:                      # translocations only; None otherwise
                    used.add(bp["chrom"])
        missing = sorted(used - set(contig_lengths))
        if missing:
            print(
                f"Genome {genome_path.name} does not contain contig(s) used in "
                f"{Path(args.input).name}: {', '.join(missing[:5])}"
                f"{', ...' if len(missing) > 5 else ''}. "
                f"Use the reference the SVs were simulated on.",
                file=sys.stderr,
            )
            return 1
        if beyond:
            print(
                f"{len(beyond)} SV(s) lie beyond the end of their contig in "
                f"{genome_path.name} (e.g. {beyond[0]}). "
                f"Use the reference the SVs were simulated on.",
                file=sys.stderr,
            )
            return 1
    else:
        print(
            "  warning: no --genome given: insertion REF is written as 'N' and "
            "deletions use symbolic <DEL>, which fails `bcftools norm --check-ref`. "
            "Pass the simulation reference with -g/--genome for a valid VCF.",
            file=sys.stderr,
        )

    try:
        with _stage(f"Writing VCF (v{args.vcf_version}) → {args.output}"):
            write_vcf(args.input, args.output, vcf_version=args.vcf_version,
                      contig_lengths=contig_lengths, genome=genome)
    except ValueError as exc:
        print(f"Cannot write VCF with this reference: {exc}. "
              f"Use the reference the SVs were simulated on.", file=sys.stderr)
        return 1
    with _stage(f"VCF   → {args.output}.gz  (bgzip + tabix)"):
        bgzip_and_index(args.output)
    return 0


# ---------------------------------------------------------------------------
# Subcommand: generate-bed
# ---------------------------------------------------------------------------

def _cmd_generate_bed(args: argparse.Namespace) -> int:
    with _stage(f"VISOR BED → {args.output}.h1.bed  {args.output}.h2.bed"):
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
    p_run.add_argument(
        "-v", dest="verbosity", action="count", default=0,
        help="Increase verbosity (-v: per-mechanism breakdown, -vv: per-SV events).",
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
    p_val.add_argument(
        "-v", dest="verbosity", action="count", default=0,
        help="Increase verbosity (-v: per-mechanism breakdown, -vv: per-SV events).",
    )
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
    p_idx.add_argument(
        "--write-tsv", action="store_true", dest="write_tsv",
        help="Also write en_sites.tsv, a human-readable copy of the EN sites.",
    )
    p_idx.add_argument(
        "--refresh-manifest", action="store_true", dest="refresh_manifest",
        help="Rewrite the manifest of an existing index for this FASTA, trusting "
             "the en_sites.npz already there (no genome rescan).",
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
    p_vcf.add_argument(
        "-g", "--genome", default=None, metavar="FASTA",
        help="Reference FASTA the SVs were simulated on. Gives real REF bases "
             "for insertions/deletions and contig lengths in the header, as "
             "`craftsv run` writes. Without it REF is 'N' / <DEL>.",
    )
    p_vcf.set_defaults(func=_cmd_generate_vcf)

    # generate-bed
    p_bed = sub.add_parser("generate-bed", help="Write VISOR BED from craftsv_output.json.")
    p_bed.add_argument("-i", "--input",  required=True, help="craftsv_output.json path.")
    p_bed.add_argument("-o", "--output", required=True,
                       help="Base path for output BED files (<output>.h1.bed, <output>.h2.bed).")
    p_bed.set_defaults(func=_cmd_generate_bed)

    return parser
