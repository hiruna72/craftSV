# craftSV
Mechanism-driven structural variant simulator.

## Why craftSV?
Most SV simulators parameterise SVs by size and position. craftSV models the underlying biological *mechanism* instead, so every variant carries the structural hallmarks that real callers must detect — TSDs, poly-A tails, EN-site context, 5′ truncation state, correct element orientation — making simulated SVs indistinguishable in structure from real ones. This improves benchmark validity for MEI callers, annotation tools, and clinical interpretation pipelines that depend on these features.

## Where craftSV fits?
craftSV's mechanism engine sits between distribution-modelling tools (BVSim, SoMaCX) and genome-injection tools (insilicoSV, VISOR), providing the biological construction layer that neither end handles.

#### Upstream tools
- **[BVSim](https://github.com/YongyiLuo98/BVSim)** — data-driven SV distribution modelling learned from population data (gnomAD, etc.). Outputs realistic SV counts, size distributions, and positional biases that can be converted into a craftSV config. Planned future integration as an automated Layer 1 config generator.
- **[TEvarSim](https://github.com/daweili-lab/TEvarSim)** — an all-in-one TE variant simulator (genome generation, read simulation, VCF comparison) that includes support for real TE sequences derived from pangenome graphs. These pangenome-extracted sequences can serve as an alternative element sequence library alongside the built-in DFAM consensus sequences in `craftsv/data/element_db/`.
- **[SoMaCX](https://github.com/timothyjamesbecker/somacx)** — generative SV modelling for cancer heterogeneity, using distributions learned from real cancer data to produce realistic somatic SV spectra. Can inform craftSV configs with realistic somatic SV counts, types, and regional distribution patterns.

#### Downstream tools
- **[VISOR](https://github.com/davidlaewen/VISOR)** — genome modification using the `.h1.bed` / `.h2.bed` files
- **[insilicoSV](https://github.com/PopicLab/insilicoSV)** — genome modification using `truth.vcf` (VCF input mode)

## Benchmarks
Preliminary validation benchmarks on T2T-CHM13 chr1 using VISOR + PBSIM3 (perfect HiFi reads) + dipcall + Sniffles2 + TLDR + xtea:

- [Alu retrotransposition — chr1, 200 insertions](tests/chm13_chr1_tests/chr1_alu/results.md)
- [L1 retrotransposition — chr1, 50 insertions](tests/chm13_chr1_tests/chr1_l1/results.md)
- [SVA retrotransposition — chr1, 195 insertions](tests/chm13_chr1_tests/chr1_sva/results.md)
- [Tandem Repeats — chr1, 200 expansions/100 contractions](tests/chm13_chr1_tests/chr1_tr_sv/results.md)

## Installation

**Requirements:** Python 3.11+

```bash
# Clone the repo
git clone https://github.com/hiruna72/craftSV.git
cd craftSV

# Create and activate a virtual environment
python -m venv .venv
source .venv/bin/activate        # Linux / macOS
# .venv\Scripts\activate         # Windows

# Install craftSV and all dependencies (runtime + dev)
pip install -e ".[dev]"
```

Verify the install:

```bash
craftsv --version
craftsv list-mechanisms
```

## Quick start

### 1. Write a config

craftSV requires a reference FASTA (T2T-CHM13 or GRCh38; plain or bgzip-compressed). Copy `examples/minimal_alu.yaml` and edit the `genome.path` and `index_dir` fields:

```yaml
genome:
  path: /data/refs/T2T-CHM13.fa
  build: T2T-CHM13
  index_dir: /data/refs/craftsv_index

# Path to element consensus FASTA directory.
# Use the built-in (relative to project root after pip install -e .)
element_db: craftsv/data/element_db

output_dir: ./my_simulation
seed: 42

svs:
  - type: retrotransposition_alu
    count: 50
    haplotype: random
    subfamily: AluYa5
```

### 2. Validate before running (recommended)

```bash
craftsv validate my_config.yaml
```

Prints a feasibility report — shows how many SVs can be placed given the available candidate sites — without performing any placement. Useful before submitting long cluster jobs.

### 3. Run the simulation

```bash
craftsv run my_config.yaml
```

Example stderr output:

```
craftSV 0.5.0
Loading config ... done (0.03s)
Loading genome  /data/refs/T2T-CHM13.fa ... done (1.21s)
Building genome index → /data/refs/craftsv_index ... done (42.3s)
Loading EN sites ... 34,479,601 EN sites loaded  done (2.15s)
Feasibility check ... done (0.00s)
Loading mechanism definitions ... done (0.01s)
Placing 50 SVs ...
  [ 1/50] craftSV.TPRT.INS.001  chr1:49489173  hap=1  placed  (tried: 1)
  ...
  done (0.45s)
  placed: 50  (hap1: 26  hap2: 24)  failed: 0  success rate: 100.0%
JSON       → ./my_simulation/craftsv_output.json ... done (0.01s)
VCF        → ./my_simulation/truth.vcf ... done (0.02s)
VCF        → ./my_simulation/truth.vcf.gz  (bgzip + tabix) ... done (0.01s)
VISOR BED  → ./my_simulation/truth.h1.bed  ./my_simulation/truth.h2.bed ... done (0.00s)
Total: 46.4s
```

The genome index is built once and reused on all subsequent runs against the same reference — subsequent runs skip directly to feasibility. The index is `en_sites.npz` plus a `manifest.json` that records the sha256 of the reference FASTA and of the index files. The reference is matched by checksum, not path, so an index directory can be copied to another machine and used with the same FASTA wherever it lives.


## Output files

| File | Description |
|------|-------------|
| `craftsv_output.json` | Source of truth. All requested SVs — placed and failed — with full sequence, metadata, and failure reasons. |
| `truth.vcf` | Placed SVs in VCF 4.2 format. Full inserted sequences in ALT field. Phased genotypes (`1\|0` haplotype 1, `0\|1` haplotype 2). All SVs are heterozygous — craftSV does not simulate homozygous variants. Compatible with `bcftools sort` / `tabix`. |
| `truth.h1.bed` | Placed SVs on haplotype 1 in VISOR HACK BED format (6 columns, 1-based closed). |
| `truth.h2.bed` | Placed SVs on haplotype 2 in VISOR HACK BED format (6 columns, 1-based closed). |

All formats are derived from the JSON. You can regenerate VCF or BED independently. Pass the
reference the SVs were simulated on to `generate-vcf` (`-g`); without it the VCF has placeholder
`REF` bases (`N`, `<DEL>`) and no contig lengths, which `bcftools norm --check-ref` rejects:

```bash
craftsv generate-vcf -i craftsv_output.json -o truth.vcf -g reference.fa --vcf-version 4.3
craftsv generate-bed -i craftsv_output.json -o truth
```

## Available mechanisms

```
craftsv list-mechanisms
```

| Mechanism | Status | Required params |
|-----------|--------|-----------------|
| `retrotransposition_alu` | **live** | `subfamily` |
| `retrotransposition_l1` | **live** | `subfamily` |
| `retrotransposition_sva` | **live** | `subfamily` |
| `tandem_repeat_expansion` | **live** | `repeat_loci_catalog` (config) |
| `tandem_repeat_contraction` | **live** | `repeat_loci_catalog` (config) |
| `random_insertion` | **live** (control) | — |
| `random_deletion` | **live** (control) | — |
| `nahr_deletion` | stub (Cycle 11) | — |
| `nahr_inversion` | stub (Cycle 11) | — |
| `nahr_duplication` | stub (Cycle 11) | — |
| `nahr_translocation` | stub (Cycle 11) | — |

### Random insertion / deletion (control mechanisms)

`random_insertion` and `random_deletion` model no biological process. They place a random-sequence insertion or a plain deletion at a random position, so the SV carries none of the hallmarks of the other mechanisms (no TSD, poly-A tail or repeat structure). They are negative controls for callers and annotators: a mobile-element or tandem-repeat classifier should report nothing for them.

Unlike the biological mechanisms, **size is a user parameter**:

| Param | Default | Meaning |
|-------|---------|---------|
| `size` | log-uniform `[50, 10000]` bp | `size: [min, max]` (log-uniform), or a mapping with `family` (`uniform`, `loguniform`, `normal`, `exponential`) and `min`/`max`/`mean`/`sd`. `min` must be set and >= 1 (so `normal`/`exponential` need an explicit `min`) |
| `gc` | `0.41` | GC fraction of the inserted sequence (`random_insertion` only). Bases are independent; no CpG depletion or dinucleotide structure is modelled |

```yaml
random_regions_bed: /path/to/regions.bed   # optional; omit to sample the whole genome

svs:
  - type: random_insertion
    count: 100
    size: [100, 5000]
    gc: 0.41
  - type: random_deletion
    count: 100
```

- **Where:** a region is drawn with probability proportional to its length, then the position is drawn uniformly inside it. Regions are whole chromosomes (restricted by `allowed_chromosomes`) or, with `random_regions_bed`, the BED intervals. `random_regions_bed` applies to all random entries and is independent of `allowed_regions_bed` (EN sites) and `repeat_loci_catalog`.
- **Deletions in a BED:** the whole deleted span stays inside one interval, so the size maximum is lowered to the interval length. In short intervals the realised sizes therefore skew smaller than the nominal distribution; whole-genome sampling is unaffected. Intervals shorter than the minimum `size` are skipped.
- **No N-awareness:** sampled positions and spans may overlap N bases in assemblies that contain them (e.g. GRCh38). T2T-CHM13 is recommended; GRCh38 is supported with this caveat.
- **No feasibility check:** `validate` and `run` print a warning instead. Each SV needs about `2 × min_sv_distance` free bases on its haplotype, so a small BED or a large count can leave SVs unplaced. Each SV gets up to 1000 draws; failures are recorded in the JSON as `max_attempts_exceeded` with the number of regions too small and placements blocked by other SVs.
- **Output:** the JSON metadata records `length`, `gc_requested`, `gc_observed` (insertion) and the sampling `region_start`/`region_end`. The VCF carries the usual `SVTYPE`, `SVLEN`, `END` and `MECHANISM` tags.

**Alu subfamilies available:**

| Subfamily | Age | Notes |
|-----------|-----|-------|
| `AluYa5`  | ~5 Mya  | Most common young active subfamily |
| `AluYb8`  | ~5 Mya  | Second most active; frequently detected de novo |
| `AluYb9`  | ~5 Mya  | One mutation from AluYb8; highly active |
| `AluYa8`  | ~5 Mya  | Derived from AluYa5 |
| `AluY`    | ~10 Mya | Active ancestral Y lineage |
| `AluSx`   | ~30 Mya | High-copy background; most common Alu in genome |
| `AluSp`   | ~30 Mya | High-copy background |
| `AluSq2`  | ~25 Mya | High-copy background |
| `AluSg`   | ~30 Mya | High-copy background |
| `AluJb`   | ~65 Mya | Oldest subfamily; rarely mobile |

**L1 subfamilies available:**

| Subfamily | Length  | Notes |
|-----------|---------|-------|
| `L1HS`    | ~6020 bp | Full-length human-specific; most active |
| `L1PA2`   | ~6142 bp | Near-full-length; reconstructed from RepBase |
| `L1PA3`   | ~6148 bp | Near-full-length; reconstructed from RepBase |
| `L1PA4`   | ~6145 bp | Near-full-length; reconstructed from RepBase |
| `L1PA8`   | ~6159 bp | Near-full-length; reconstructed from RepBase |

**SVA subfamilies available:**

| Subfamily | DFAM accession | Notes |
|-----------|----------------|-------|
| `SVA_A`   | DF000001067 | Oldest; rarely mobile |
| `SVA_B`   | DF000001068 | Older subfamily |
| `SVA_C`   | DF000001069 | Intermediate age |
| `SVA_D`   | DF000001070 | Young; actively mobile |
| `SVA_E`   | DF000001071 | Young; actively mobile |
| `SVA_F`   | DF000001072 | Youngest; most actively mobile |

SVA elements are assembled dynamically from three domain files: `SINE_SVA_alu_like.fa` (550 bp hex+Alu-like), `SINE_SVA_vntr_unit.fa` (49 bp VNTR unit), `SINE_SVA_siner.fa` (525 bp SINE-R). VNTR copy number is sampled from `Uniform[7.0, 52.0]` with fractional counts supported (partial repeats at the 3' end of the VNTR domain). Hex repeat variability is not modeled (fixed copy number from DFAM). SVA insertions also model **5' truncation** (~85% rate) identical to L1.

All three TPRT mechanisms (Alu, L1, SVA) model both strand orientations:
- **Sense** (EN nick on minus strand, TTAAAA motif): `TSD + element + poly-A`
- **Antisense** (EN nick on plus strand, TTTTAA motif): `RC(element + poly-A) + TSD`

Insertion position, TSD direction, and VCF REF anchor all follow from the nick position within the EN motif.

The L1 and SVA mechanisms additionally model **5' truncation**: ~85% of insertions are 5'-truncated due to incomplete reverse transcription. When truncated, a random fraction of the element is retained from the 3' end (`Uniform[0.01, 0.99]`). The `truncation`, `truncated_length`, and `full_length` metadata fields capture this per-insertion.

**L1 sequence database note:** All entries in `LINE_L1.fa` are near-full-length (~6 kb) sourced from RepBase with poly-A tails removed at the TATAAT endpoint. L1PA2–L1PA8 are reconstructed from the RepBase primate L1 5' consensus merged with the corresponding RepBase 3'-end fragment at the 150 bp overlap point.

**Element database format:** one FASTA file per element family (e.g. `SINE_Alu.fa`), with headers `>SubfamilyName Family Accession`. The first whitespace-delimited token is matched. craftSV ships `craftsv/data/element_db/` with built-in consensus sequences sourced from DFAM and RepBase. To use a custom database (e.g. extracted from a full DFAM download via FamDB), point `element_db:` at a directory with the same naming convention.

**Sequence sources and licences:** the bundled Alu and SVA consensus sequences are from [Dfam](https://dfam.org) and the L1 sequences are from [RepBase](https://dfam.org/repbase); both are released under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) (RepBase since 25 June 2026). If you use them, please cite Dfam, RepBase and Kojima et al., "Unifying Repbase and Dfam: a new open foundation for transposable element research", *Mobile DNA* (2026), [doi:10.1186/s13100-026-00409-9](https://doi.org/10.1186/s13100-026-00409-9).

## CLI reference

```
craftsv --version
craftsv run         <config.yaml> [--vcf-version 4.2|4.3] [--reindex] [-v|-vv]
craftsv validate    <config.yaml> [-v|-vv]
craftsv index       <fasta> --index-dir <dir> [--max-degeneracy N] [--force] [--write-tsv]
craftsv index       <fasta> --index-dir <dir> --refresh-manifest
craftsv expand      <config.yaml> [-o output.yaml]
craftsv list-mechanisms
craftsv generate-vcf  -i craftsv_output.json -o truth.vcf [-g reference.fa] [--vcf-version 4.2|4.3]
craftsv generate-bed  -i craftsv_output.json -o truth
```

**`-v` / `-vv`** controls log verbosity: `-v` shows per-SV placement progress; `-vv` adds debug detail including skip reasons when a candidate site is blocked.

**`craftsv index`** is useful on HPC clusters where the reference genome is shared: build the index once, point all config files at the same `index_dir`. `--write-tsv` also writes `en_sites.tsv`, a human-readable copy of the EN sites that craftSV itself never reads. `--refresh-manifest` rewrites the manifest for the given FASTA without rescanning, trusting the `en_sites.npz` already there. Use it to adopt an index built before craftSV 0.5.0 (whose manifest has no format version or genome checksum; such indexes are used with a warning until refreshed).

**`craftsv expand`** converts a compact config (with `count:`) into a fully explicit per-SV YAML, which can be hand-edited and re-run.

## Config reference

```yaml
genome:
  path: /path/to/reference.fa   # required; T2T-CHM13 or GRCh38 recommended
  build: T2T-CHM13               # GRCh38 | T2T-CHM13 | unknown
  index_dir: /path/to/idx        # required

element_db: craftsv/data/element_db  # path to consensus FASTA dir; required for TPRT mechanisms

output_dir: ./output             # required
seed: 42                         # integer, default 42
min_sv_distance: 10000           # minimum bp between any two SVs on same haplotype
on_capacity_exceeded: reduce     # reduce | relax | degrade | fail
allowed_chromosomes: [chr1, chrX]  # optional; restrict all SVs to these chromosomes
min_en_site_quality: 0.833       # optional; minimum EN site score [0.0–1.0]; 1.0=perfect TTTTAA, 0.833≈1 mismatch
allowed_regions_bed: /path/to/regions.bed  # optional; restrict EN site selection to BED intervals (0-based half-open)
repeat_loci_catalog: /path/to/tr_catalog.tsv  # required for tandem_repeat_expansion/contraction; generated by tests/scripts/prepare_tr_catalog.py
random_regions_bed: /path/to/regions.bed  # optional; regions random_insertion/random_deletion sample from (0-based half-open); omit for whole genome

svs:
  - type: retrotransposition_alu
    count: 50                    # expand into 50 explicit entries
    haplotype: random            # random | 1 | 2
    subfamily: AluYa5            # mechanism-specific param

  - type: tandem_repeat_expansion
    count: 100
    haplotype: random
    min_svlen: 50                # optional; minimum inserted bp (default 1)

  - type: tandem_repeat_contraction
    count: 50
    haplotype: random
    min_svlen: 20                # optional; minimum deleted bp (default 1); independent of expansion min_svlen

  - type: random_insertion       # control mechanism; see "Random insertion / deletion"
    count: 50
    size: [100, 5000]            # optional; log-uniform [min, max] bp (default [50, 10000])
    gc: 0.41                     # optional; GC fraction of the inserted sequence

  - type: random_deletion
    count: 50
```

See `examples/` for complete annotated configs.

<!-- ## Running tests

```bash
# All tests
pytest

# A specific module
pytest tests/unit/primitives/test_sequence_ops.py -v

# With coverage
pytest --cov=craftsv --cov-report=term-missing
```

 -->

## Acknowledgements

The research gap that craftSV addresses — the absence of mechanism-aware SV simulation — was identified with assistance from [Claude Code](https://claude.ai/code) (Anthropic). The overall architecture and all key design decisions (mechanism engine design, genome scanning model, coordinated placement strategy, output format hierarchy) were made by the author. Claude Code was used extensively in the implementation: writing code, tests, and documentation across all development cycles.

*This acknowledgement section was written by Claude Code.*
