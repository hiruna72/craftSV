#!/usr/bin/env python3
"""
benchmark_tr_catalog_read.py

Measure how long it takes to read and parse the slim TR catalog TSV into
the data structures craftSV will use at runtime (numpy arrays + motif list).

Reports three timings:
  1. Raw line read   — pure I/O, no parsing
  2. Full parse      — numpy arrays for numeric fields, Python list for motifs
  3. Pool split      — split into expansion / contraction pools by comparing
                       ref_copies against pop_min / pop_max

Usage:
  python benchmark_tr_catalog_read.py chm13.v2.slim.tsv
"""

from __future__ import annotations

import argparse
import array
import sys
import time
from pathlib import Path

import numpy as np


# ---------------------------------------------------------------------------
# Stage 1 — raw line read
# ---------------------------------------------------------------------------

def _raw_read(path: str) -> int:
    """Read every line; return line count."""
    n = 0
    with open(path) as fh:
        for _ in fh:
            n += 1
    return n


# ---------------------------------------------------------------------------
# Stage 2 — full parse into craftSV runtime structures
# ---------------------------------------------------------------------------

def _parse(path: str) -> dict:
    """Parse slim TSV into numpy arrays + motif list.

    Returns a dict with keys:
      chrom       — numpy array of uint16 (chrom index)
      start       — numpy array of int32
      end         — numpy array of int32
      ref_copies  — numpy array of float32
      pop_min     — numpy array of float32
      pop_max     — numpy array of float32
      motifs      — Python list of str (variable length; can't go in numpy)
      chrom_names — list[str] mapping chrom index → name
    """
    # Accumulate in Python arrays before converting to numpy (avoids
    # repeated numpy concatenation which is O(n^2))
    chrom_map: dict[str, int] = {}
    chrom_idx_buf  = array.array('H')   # uint16
    start_buf      = array.array('l')   # signed long (int32-compatible)
    end_buf        = array.array('l')
    ref_copies_buf = array.array('f')   # float32
    pop_min_buf    = array.array('f')
    pop_max_buf    = array.array('f')
    motifs: list[str] = []

    with open(path) as fh:
        next(fh)   # skip header
        for line in fh:
            parts = line.split('\t')
            chrom   = parts[0]
            start   = int(parts[1])
            end     = int(parts[2])
            motif   = parts[3]
            ref_c   = float(parts[4])
            pop_min = float(parts[5])
            pop_max = float(parts[6])

            if chrom not in chrom_map:
                chrom_map[chrom] = len(chrom_map)

            chrom_idx_buf.append(chrom_map[chrom])
            start_buf.append(start)
            end_buf.append(end)
            ref_copies_buf.append(ref_c)
            pop_min_buf.append(pop_min)
            pop_max_buf.append(pop_max)
            motifs.append(motif)

    chrom_names = [None] * len(chrom_map)
    for name, idx in chrom_map.items():
        chrom_names[idx] = name

    return {
        'chrom':       np.frombuffer(chrom_idx_buf,  dtype=np.uint16).copy(),
        'start':       np.frombuffer(start_buf,      dtype=np.int32).copy(),
        'end':         np.frombuffer(end_buf,        dtype=np.int32).copy(),
        'ref_copies':  np.frombuffer(ref_copies_buf, dtype=np.float32).copy(),
        'pop_min':     np.frombuffer(pop_min_buf,    dtype=np.float32).copy(),
        'pop_max':     np.frombuffer(pop_max_buf,    dtype=np.float32).copy(),
        'motifs':      motifs,
        'chrom_names': chrom_names,
    }


# ---------------------------------------------------------------------------
# Stage 3 — pool split
# ---------------------------------------------------------------------------

def _split_pools(arrays: dict) -> tuple[np.ndarray, np.ndarray]:
    """Return (expansion_indices, contraction_indices).

    Expansion pool  : loci where pop_max > ref_copies
                      (headroom to add copies)
    Contraction pool: loci where pop_min < ref_copies
                      (headroom to remove copies)

    Most loci appear in both pools — that is intentional and correct.
    The interval reservation in the placement coordinator guarantees the
    same locus cannot be selected for both an expansion and a contraction
    in the same run: once a locus is placed and reserved (with the standard
    min_sv_distance window), any overlapping candidate drawn from the other
    pool is rejected and a new candidate is tried.
    """
    ref = arrays['ref_copies']
    expansion_idx   = np.where(arrays['pop_max'] > ref)[0]
    contraction_idx = np.where(arrays['pop_min'] < ref)[0]
    return expansion_idx, contraction_idx


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('input', help='Slim TR catalog TSV (output of prepare_tr_catalog.py)')
    args = parser.parse_args()

    path = args.input
    size_mb = Path(path).stat().st_size / 1_048_576

    print(f'File: {path}  ({size_mb:.1f} MB)', file=sys.stderr)
    print(file=sys.stderr)

    # --- Stage 1: raw read ---
    t0 = time.perf_counter()
    n_lines = _raw_read(path)
    t1 = time.perf_counter()
    print(f'Stage 1 — raw line read:   {t1-t0:.2f}s  ({n_lines-1:,} data rows)', file=sys.stderr)

    # --- Stage 2: full parse ---
    t0 = time.perf_counter()
    arrays = _parse(path)
    t1 = time.perf_counter()
    n = len(arrays['motifs'])
    mem_mb = (
        arrays['chrom'].nbytes + arrays['start'].nbytes + arrays['end'].nbytes +
        arrays['ref_copies'].nbytes + arrays['pop_min'].nbytes + arrays['pop_max'].nbytes
    ) / 1_048_576
    print(f'Stage 2 — full parse:      {t1-t0:.2f}s  ({n:,} loci  numpy={mem_mb:.1f} MB)', file=sys.stderr)

    # --- Stage 3: pool split ---
    t0 = time.perf_counter()
    exp_idx, con_idx = _split_pools(arrays)
    t1 = time.perf_counter()
    print(f'Stage 3 — pool split:      {t1-t0:.2f}s  '
          f'(expansion={len(exp_idx):,}  contraction={len(con_idx):,})', file=sys.stderr)

    # --- Summary ---
    print(file=sys.stderr)
    print(f'Chromosomes: {arrays["chrom_names"]}', file=sys.stderr)


if __name__ == '__main__':
    main()
