# craftSV output format reference

craftSV writes four output files per run. The JSON is the source of truth; all
other formats are derived from it.

| File | Description |
|------|-------------|
| `craftsv_output.json` | Every planned SV — placed and failed — with full sequence and metadata |
| `truth.vcf` / `truth.vcf.gz` | Placed SVs only, VCF 4.2 format (bgzip + tabix index written automatically) |
| `truth.h1.bed` / `truth.h2.bed` | Placed SVs per haplotype, VISOR HACK BED format |

---

## Coordinate conventions

craftSV stores all coordinates in **0-based, half-open** (BED) convention
internally and in the JSON.

| Format | Convention | Example: insertion at base 100 |
|--------|-----------|-------------------------------|
| JSON | 0-based, half-open | `position=100` |
| VCF POS | 1-based, closed | `POS=101` |
| VISOR BED | 1-based, closed | `START=101  END=101` |

Conversion: `VCF_POS = JSON_position + 1`.

---

## JSON (`craftsv_output.json`)

Top-level structure:

```json
{
  "svs": [ ... ]
}
```

Each element of `svs` is one SV record regardless of placement outcome.

### Common fields (all records)

| Field | Type | Description |
|-------|------|-------------|
| `id` | string | Stable ID assigned at config expansion: `craftSV.<MECH>.<SVTYPE>.<NUM>` |
| `status` | `"placed"` \| `"failed"` | Placement outcome |
| `type` | string | Mechanism name (e.g. `retrotransposition_l1`, `tandem_repeat_contraction`) |
| `haplotype` | 1 \| 2 | Target haplotype |

### Placed SV fields (`status == "placed"`)

| Field | Type | Description |
|-------|------|-------------|
| `sv_type` | string | `insertion` \| `deletion` \| `inversion` \| `duplication` \| `translocation` |
| `chrom` | string \| null | Chromosome (e.g. `chr1`). `null` for translocations. |
| `position` | int \| null | 0-based insertion point (INS) or interval start (DEL / INV / DUP). `null` for translocations. |
| `ref_span` | int \| null | Reference bases consumed at the event site (see [ref_span semantics](#ref_span-semantics)). `null` for translocations. |
| `sequence` | string \| null | Full inserted sequence for insertions; `""` for deletions, inversions, duplications; `null` for translocations. |
| `breakpoint_a` | object \| null | `{"chrom": "...", "position": N}` — translocation only (0-based) |
| `breakpoint_b` | object \| null | `{"chrom": "...", "position": N}` — translocation only (0-based) |
| `balanced` | bool \| null | Translocation only |
| `metadata` | object | Mechanism-specific fields (see [Metadata fields](#metadata-fields)) |
| `failure` | `null` | Always null for placed records |

### Failed SV fields (`status == "failed"`)

All placement fields (`sv_type`, `chrom`, `position`, `ref_span`, `sequence`,
`breakpoint_*`, `balanced`) are `null`. `metadata` is `{}`.

| Field | Type | Description |
|-------|------|-------------|
| `failure.reason` | string | `candidates_exhausted` — all candidate sites tried and rejected; `no_index_for_mechanism` — no index built for this mechanism; `execution_error: <msg>` — sequence construction failed |
| `failure.candidates_tried` | int | Number of candidate sites attempted before giving up |

### ref_span semantics

`ref_span` is the number of **reference bases consumed** (deleted from the
reference) at the event site.

| SV class | `ref_span` | Notes |
|----------|-----------|-------|
| All insertions (TPRT, TR expansion, random insertion) | `0` | Point insertion; no reference bases removed. Inserted sequence size = `len(sequence)`. |
| Tandem repeat contraction | deleted bp | `floor(motif_length × delta_copies)`, min 1 |
| Random deletion | deleted bp | Sampled `size`, bounded by the sampling region |
| NAHR deletion | deleted bp | Reference bases removed |
| NAHR inversion / duplication | spanned bp | Reference bases inverted / duplicated |
| Translocation | `null` | Not applicable |

The VCF `SVLEN` for any insertion is always `len(sequence)`, not `ref_span`.

---

## Metadata fields

### TPRT — Alu, L1, SVA

Mechanisms: `retrotransposition_alu`, `retrotransposition_l1`, `retrotransposition_sva`

| Key | Type | Description |
|-----|------|-------------|
| `mechanism` | string | `"retrotransposition"` |
| `element_family` | string | `"SINE/Alu"`, `"LINE/L1"`, or `"SINE/SVA_..."` |
| `subfamily` | string | Consensus subfamily used (e.g. `AluYa5`, `L1HS`, `SVA_D`) |
| `tsd_sequence` | string | Target site duplication sequence |
| `tsd_length` | int | TSD length in bp |
| `poly_a_length` | int | Poly-A tail length in bp |
| `truncation` | bool | Whether the element is 5′-truncated. Always `false` for Alu; stochastic for L1 / SVA (~85% rate). |
| `truncated_length` | int | bp retained from the 3′ end after truncation. Present only when `truncation=true`. |
| `full_length` | int | Full consensus length before truncation. Present only when `truncation=true`. |
| `en_site_quality` | float | EN cleavage site match quality ∈ [0, 1] (1.0 = perfect TTTTAA, 0.833 ≈ 1 mismatch) |
| `en_site_strand` | `"+"` \| `"-"` | Strand of the EN motif at the insertion site |
| `orientation` | `"sense"` \| `"antisense"` | Insertion orientation relative to the EN nick strand |
| `ref_base_at_nick` | string | 1 bp reference base at the EN nick position (used as VCF REF anchor) |

**Inserted sequence structure:**
- Sense (EN nick on minus strand, TTAAAA motif): `TSD + element + poly-A`
- Antisense (EN nick on plus strand, TTTTAA motif): `RC(element + poly-A) + TSD`

### Tandem repeat expansion (`tandem_repeat_expansion`)

| Key | Type | Description |
|-----|------|-------------|
| `mechanism` | string | `"tandem_repeat_expansion"` |
| `motif` | string | Repeat unit sequence |
| `motif_length` | int | `len(motif)` |
| `ref_copies` | float | Reference copy number at this locus |
| `pop_min` | float | Population minimum copy number |
| `pop_max` | float | Population maximum copy number |
| `new_copies` | float | Sampled new copy number (Uniform[ref_copies, pop_max]) |
| `delta_copies` | float | Additional copies inserted (`new_copies − ref_copies`) |
| `locus_start` | int | Locus start in the TR catalog (0-based) |
| `locus_end` | int | Locus end in the TR catalog (0-based exclusive) |

Note: very small `delta_copies` values (where `floor(delta_copies × motif_length) < 1`) produce an empty `sequence`. This is a valid edge case where the sampled copy-number increase is too small to add even one base pair.

### Tandem repeat contraction (`tandem_repeat_contraction`)

All fields from tandem repeat expansion, plus:

| Key | Type | Description |
|-----|------|-------------|
| `mechanism` | string | `"tandem_repeat_contraction"` |
| `new_copies` | float | Sampled new copy number (Uniform[pop_min, ref_copies]) |
| `delta_copies` | float | Copies removed (`ref_copies − new_copies`) |
| `deletion_length` | int | Reference bases deleted (`floor(motif_length × delta_copies)`, min 1). Equals `ref_span`. |

### Random insertion (`random_insertion`)

| Key | Type | Description |
|-----|------|-------------|
| `mechanism` | string | `"random_insertion"` |
| `length` | int | Inserted length in bp (equals `len(sequence)`) |
| `gc_requested` | float | Target GC fraction of the inserted sequence (`gc` parameter) |
| `gc_observed` | float | Realised GC fraction of `sequence` |
| `region_start`, `region_end` | int | Sampling region the position was drawn from (0-based half-open): a whole chromosome, or a `random_regions_bed` interval |

### Random deletion (`random_deletion`)

| Key | Type | Description |
|-----|------|-------------|
| `mechanism` | string | `"random_deletion"` |
| `length` | int | Deleted length in bp (equals `ref_span`) |
| `region_start`, `region_end` | int | Sampling region the deleted span lies inside |

Failed random SVs carry `reason` `max_attempts_exceeded: N draws (a regions too small for the minimum size, b blocked by reserved intervals)`, or `no_regions_for_random_sampling` when no usable region exists (e.g. `random_regions_bed` has no interval on an allowed chromosome).

---

## VCF (`truth.vcf` / `truth.vcf.gz`)

Derived from `craftsv_output.json`. Placed SVs only. Failed SVs are excluded.

- Default version: VCF 4.2. Pass `--vcf-version 4.3` for VCF 4.3.
- Sorted by (contig order from genome, POS).
- `truth.vcf.gz` and `truth.vcf.gz.tbi` (tabix index) are written automatically alongside `truth.vcf`.

### Genotypes

Phased diploid, single sample column (`SAMPLE`):

| Haplotype | Genotype |
|-----------|---------|
| 1 | `1\|0` |
| 2 | `0\|1` |

### ALT alleles

For insertions with a stored sequence: `REF_base + inserted_sequence` (non-symbolic, full
sequence in the ALT field). `REF_base` is always the reference base at `POS`
(0-based `position`), taken from:

1. `ref_base_at_nick` in the metadata (TPRT: the base at the EN nick), else
2. the reference genome, when `craftsv run` writes the VCF (tandem repeat expansion,
   `random_insertion`), else
3. `N` — only when no genome is available (`craftsv generate-vcf` run without `-g`) or the
   insertion sits at the very end of a contig.

`craftsv generate-vcf -g reference.fa` supplies the genome, so it writes the same records as
`craftsv run` (real `REF` bases, deletion `REF`/`ALT` sequences, `##contig` lengths). Without
`-g` it prints a warning and writes `N` / `<DEL>` placeholders. It refuses a reference that
lacks a contig used by the JSON, or whose contigs are shorter than the SV positions.

VCF files written by craftSV before v0.5.0 have `REF = N` for tandem repeat expansion
insertions. Symbolic fallback when no sequence is stored:

| Version | Fallback ALT |
|---------|-------------|
| VCF 4.2 | `<INS>` |
| VCF 4.3 (TPRT only) | `<INS:ME:ALU>` / `<INS:ME:LINE1>` / `<INS:ME:SVA>` |

Deletions → `<DEL>`, inversions → `<INV>`, duplications → `<DUP>`.

### INFO tags

| Tag | Type | Description |
|-----|------|-------------|
| `SVTYPE` | String | `INS` / `DEL` / `INV` / `DUP` / `BND` |
| `SVLEN` | Integer | Insertions: `len(sequence)` (positive). Deletions: `−ref_span` (negative). |
| `END` | Integer | End position (1-based, closed). For insertions: same as POS. |
| `MECHANISM` | String | craftSV mechanism name |
| `TSD_SEQ` | String | TSD sequence (TPRT only) |
| `TSD_LEN` | Integer | TSD length in bp (TPRT only) |
| `POLY_A_LEN` | Integer | Poly-A tail length in bp (TPRT only) |
| `EN_QUAL` | Float | EN site quality score (TPRT only) |
| `ME_SUBFAMILY` | String | Mobile element subfamily e.g. `AluYa5`, `L1HS` (TPRT only) |
| `TRUNCATED` | Flag | Present if element is 5′-truncated (L1 / SVA only) |

### Translocations

Two paired BND records per event (IDs suffixed `a` / `b`). INFO contains only
`SVTYPE=BND;MECHANISM=<type>`.

---

## VISOR BED (`truth.h1.bed`, `truth.h2.bed`)

Derived from `craftsv_output.json`. Placed SVs only. One file per haplotype.
Format: VISOR HACK BED, tab-separated, no header, **1-based closed** coordinates.

```
CHROM  START  END  TYPE  INFO  NTI_LEN
```

`NTI_LEN` (column 6) is always `0` (craftSV does not add random non-template
sequence at breakpoints).

| SV class | START | END | TYPE | INFO |
|----------|-------|-----|------|------|
| Insertion | `position + 1` | `position + 1` | `insertion` | inserted sequence |
| Deletion | `position + 1` | `position + ref_span` | `deletion` | `None` |
| Inversion | `position + 1` | `position + ref_span` | `inversion` | `None` |
| Duplication | `position + 1` | `position + ref_span` | `tandem duplication` | `2` |
| Translocation | — | — | skipped | skipped |

Translocations are not supported in VISOR HACK BED and are omitted; the JSON
is the authoritative record.

Records within each haplotype file are sorted by (chromosome order from genome, START).
