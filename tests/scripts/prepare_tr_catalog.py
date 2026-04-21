#!/usr/bin/env python3
"""
prepare_tr_catalog.py

Parse a large TR catalog BED file and write a compact TSV with only the
columns needed by craftSV.

Input columns (tab-separated):
  1: chrom
  2: start (0-based)
  3: end
  4: motif (repeat unit)
  5: per-haplotype copy numbers (semicolon-delimited floats; '-' = not called)
  ...remaining columns ignored

Output columns (tab-separated):
  chrom, start, end, motif, ref_copies, pop_min_copies, pop_max_copies

  ref_copies      — (end - start) / len(motif); reference copy number.
  pop_min_copies  — minimum copy number observed across population haplotypes.
  pop_max_copies  — maximum copy number observed across population haplotypes.

  pop_min/max are used by craftSV to sample new copy numbers uniformly from
  the observed population range, giving locus-specific distributions rather
  than a single global distribution.
  If column 5 is absent or has no valid values, pop_min/max fall back to ref_copies.

Usage:
  python prepare_tr_catalog.py input.bed       output.tsv
  python prepare_tr_catalog.py input.bed.gz    output.tsv
  python prepare_tr_catalog.py input.bed.gz    output.tsv --min-period 2
"""

from __future__ import annotations

import argparse
import gzip
import sys
import time


def _open(path: str):
    """Open plain or bgzipped BED for reading."""
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path, 'r')


def _min_max(field: str) -> tuple[float, float] | None:
    """Return (min, max) of non-missing copy number values in a semicolon field.
    Returns None if no valid values."""
    min_v =  float('inf')
    max_v = -float('inf')
    found = False
    for v in field.split(';'):
        if not v or v == '-':
            continue
        try:
            f = float(v)
        except ValueError:
            continue
        if f < min_v:
            min_v = f
        if f > max_v:
            max_v = f
        found = True
    return (min_v, max_v) if found else None


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument('input',  help='Input BED or BED.gz file')
    parser.add_argument('output', help='Output TSV file')
    parser.add_argument(
        '--min-period', type=int, default=1, metavar='N',
        help='Skip loci with motif length shorter than N bp (default: 1).',
    )
    parser.add_argument(
        '--max-period', type=int, default=None, metavar='N',
        help='Skip loci with motif length longer than N bp (default: no limit).',
    )
    args = parser.parse_args()

    t_start   = time.perf_counter()
    n_written = 0
    n_skipped = 0

    with _open(args.input) as fh, open(args.output, 'w') as out:

        out.write('chrom\tstart\tend\tmotif\tref_copies\tpop_min_copies\tpop_max_copies\n')

        for lineno, line in enumerate(fh):

            if lineno % 500_000 == 0 and lineno > 0:
                elapsed = time.perf_counter() - t_start
                print(
                    f'  {lineno:>10,}  written={n_written:,}  '
                    f'skipped={n_skipped:,}  {elapsed:.0f}s  '
                    f'({lineno / elapsed / 1_000:.0f}k lines/s)',
                    file=sys.stderr,
                )

            line = line.rstrip('\n')
            if not line or line[0] in ('#', 't', 'b'):
                continue

            # Split only up to column 5 — ignore everything beyond
            fields = line.split('\t', 5)
            if len(fields) < 4:
                n_skipped += 1
                continue

            chrom, start_s, end_s, motif = fields[0], fields[1], fields[2], fields[3]

            try:
                start_i = int(start_s)
                end_i   = int(end_s)
            except ValueError:
                n_skipped += 1
                continue

            if not motif or end_i <= start_i:
                n_skipped += 1
                continue

            period = len(motif)
            if period < args.min_period:
                n_skipped += 1
                continue
            if args.max_period is not None and period > args.max_period:
                n_skipped += 1
                continue

            ref_copies = round((end_i - start_i) / period, 2)

            # Population min/max from column 5 (if present)
            mm = _min_max(fields[4]) if len(fields) >= 5 else None
            if mm is not None:
                pop_min, pop_max = mm
            else:
                pop_min = pop_max = ref_copies

            out.write(
                f'{chrom}\t{start_i}\t{end_i}\t{motif}\t{ref_copies}'
                f'\t{pop_min}\t{pop_max}\n'
            )
            n_written += 1

    elapsed = time.perf_counter() - t_start
    print(
        f'\nDone in {elapsed:.1f}s  |  written={n_written:,}  skipped={n_skipped:,}',
        file=sys.stderr,
    )


if __name__ == '__main__':
    main()
