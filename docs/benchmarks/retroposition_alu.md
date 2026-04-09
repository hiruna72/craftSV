# craftSV Alu Benchmark — chr1_alu2

> **Note:** This is a preliminary benchmark on a single chromosome (T2T-CHM13 chr1) with a small SV set (200 insertions) and perfect simulated reads. It is intended to validate the structural correctness of craftSV's output, not to provide an exhaustive evaluation of caller performance. Minor discrepancies in TSD/poly-A metrics reflect known caller limitations rather than simulation errors.

## Overview

Benchmarks craftSV's `retrotransposition_alu` mechanism against a generic SV caller (Sniffles2) and a MEI-specialized caller (TLDR), using chr1 of T2T-CHM13 as the reference.

---

## Pipeline

**1. Simulation — craftSV v0.2.0**
- Reference: T2T-CHM13 chr1 (`chm13v2.0.fa`, `allowed_chromosomes: [chr1]`)
- Subfamilies: AluYa5, AluYb8, AluYb9, AluYa8 (all present in TLDR's reference database)
- 50 insertions per subfamily, 200 total; `min_en_site_quality: 0.833` (≤1 mismatch at EN site)
- Haplotype: random (diploid)
- Output: `truth.vcf`, `truth.h1.bed`, `truth.h2.bed`, `craftsv_output.json`

**2. Genome modification — VISOR HACk**
- Injected SVs into T2T chr1 independently for each haplotype using craftSV BED output

**3. Read simulation — PBSIM3**
- Model: PacBio RSII (`QSHMM-RSII.model`), perfect reads (`--difference-ratio 0:0:0`)
- Depth: 15× per haplotype (~30× total); `--pass-num 3`
- CCS conversion: PacBio `ccs` v6.4.0

**4. Alignment — minimap2**
- Preset: `map-hifi`; reference: T2T chr1; sorted and indexed with samtools

**5. SV calling**
- Generic: Sniffles2 v2.7.5 (`--minsvlen 50`)
- MEI-specialized: TLDR v1.3.0

---

## Results

### Generic SV caller — Sniffles2

Evaluated with truvari v5.4.0 (`--refdist 500 --pctseq 0.7 --pctsize 0.7 --no-ref a`).

| Metric | Value |
|--------|-------|
| Truth SVs | 200 |
| TP | 196 |
| FP | 0 |
| FN | 4 |
| Recall | 0.980 |
| Precision | 1.000 |
| F1 | 0.990 |
| Genotype concordance | 1.000 |

Sniffles2 detects Alu insertions as generic insertions with near-perfect recall and no false positives. Genotype concordance is 100% — all haplotype assignments are correct.

### MEI caller — TLDR

| Metric | Count | Rate |
|--------|-------|------|
| Truth SVs | 200 | — |
| Detected | 200 | 100% |
| Unmatched TLDR calls | 1 | — |
| Subfamily concordance | 200/200 | 100% |
| TSD match | 179/192 | 93% (8 bleed-in artefacts skipped) |
| Poly-A/T match | 148/200 | 74% |

TLDR detects all 200 insertions. Subfamily annotation is correct for all 4 simulated subfamilies. TSD and poly-A/T discrepancies are attributable to known TLDR limitations (consensus boundary ambiguity at repeat-rich flanks, occasional assembly failures on antisense insertions).
