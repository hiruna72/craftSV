# craftSV L1 Benchmark — chr1_l1

> **Note:** This is a preliminary benchmark on a single chromosome (T2T-CHM13 chr1) with a small SV set (50 insertions) and perfect simulated reads. It is intended to validate the structural correctness of craftSV's output and characterise caller behaviour under realistic L1 truncation distributions, not to serve as an exhaustive performance evaluation. Minor discrepancies reflect known TLDR limitations with mid-truncated elements and absent subfamily references.

## Overview

Benchmarks craftSV's `retrotransposition_l1` mechanism against a generic SV caller (Sniffles2) and a MEI-specialized caller (TLDR), using chr1 of T2T-CHM13 as the reference.

---

## Pipeline

**1. Simulation — craftSV v0.2.0**
- Reference: T2T-CHM13 chr1 (`chm13v2.0.fa`, `allowed_chromosomes: [chr1]`)
- Subfamilies: L1HS (30 insertions), L1PA3 (20 insertions); 50 total
- `min_en_site_quality: 0.833` (≤1 mismatch at EN site); haplotype: random (diploid)
- 85% of insertions are 5′-truncated (Uniform[1–99%] retained from 3′ end)
- Output: `truth.vcf`, `truth.h1.bed`, `truth.h2.bed`, `craftsv_output.json`

**2. Genome modification — VISOR HACk**
- Injected SVs into T2T chr1 per haplotype using craftSV BED output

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
| Truth SVs | 50 |
| TP | 45 |
| FP | 0 |
| FN | 5 |
| Recall | 0.900 |
| Precision | 1.000 |
| F1 | 0.947 |
| Genotype concordance | 0.956 |

Lower recall than Alu (0.980) due to the wide size range of L1 insertions (~60 bp to ~6 kb depending on truncation), which makes generic SV calling harder. No false positives.

### MEI caller — TLDR

**Note:** TLDR names L1HS as `L1Ta`; L1PA3 is not in TLDR's reference (`teref.human.fa` contains only `L1Ta` and `L1preTa`). Subfamily concordance is evaluated after applying the L1HS → L1Ta synonym.

| Metric | Count | Rate |
|--------|-------|------|
| Truth SVs | 50 | — |
| Detected | 49/50 | 98% |
| Unmatched TLDR calls | 0 | — |
| Subfamily concordance | 16/49 | 33% |
| TSD match | 27/44 | 61% (5 bleed-in artefacts skipped) |
| Poly-A match | 11/49 | 22% |

#### Subfamily breakdown

Of the 30 L1HS insertions detected:
- 16 correctly classified as `L1Ta` (PASS)
- 14 returned `NA` with filter `NoFamily,NoTEAlignment,ShortIns`

The 14 NA cases are not explained by truncation depth alone. Insertions retaining 3–9% or >53% of the element body are classified correctly; those retaining 11–58% fail with `NoTEAlignment`. This reflects a TLDR alignment limitation for mid-truncated L1HS insertions, where the retained ORF2 region does not align reliably to the L1Ta reference. All 19 L1PA3 insertions are misclassified (13 → `L1Ta`, 6 → `NA`) as expected since L1PA3 is absent from TLDR's reference.

#### TSD and poly-A

TSD match rate (61%) and poly-A match rate (22%) are notably lower than in the Alu benchmark (93% and 74% respectively). L1 insertions span a wide size range due to truncation, making TLDR's consensus boundary estimation less reliable. Poly-A failures follow the same two patterns seen in the Alu benchmark: consensus assembly failures (0 bp reported) and boundary bleed (undercount).
