# craftSV Alu Benchmark — chr1_alu2

## Overview

Benchmarks craftSV's `retrotransposition_alu` mechanism (v0.3.0) against a generic SV caller (Sniffles2) and two MEI-specialized callers (TLDR v1.3.0 and xTEA long-read v0.1.0), using chr1 of T2T-CHM13 as the reference. An assembly-based experiment (dipcall) is included as a pipeline validity check — it confirms that craftSV's truth VCF exactly describes what VISOR embedded into the haplotype genomes.

---

## Pipeline

**1. Simulation — craftSV**
- Reference: T2T-CHM13 chr1 (`chm13v2.0.fa`, `allowed_chromosomes: [chr1]`)
- Subfamilies: AluYa5, AluYb8, AluYb9, AluYa8 (50 each) = 200 total
- `min_en_site_quality: 0.833` (≤1 mismatch at EN site); haplotype: random (diploid)
- Alu insertions are full-length (~280–300 bp); craftSV's Alu mechanism does not simulate 5′ truncation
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
- Assembly-based: dipcall v0.3 — VISOR-modified haplotype contigs used directly as assemblies (bypasses read simulation; pipeline validity check)
- Generic: Sniffles2 v2.7.5 (`--minsvlen 50`)
- MEI-specialized: TLDR v1.3.0
- MEI-specialized: xTEA long-read v0.1.0 (`-y 2` Alu, `-f 27` skip ghost L1 step, CHM13 pipeline)
  - Note: single-type `-y 2` runs write results to `classified_results.txt.ALU.txt`, not `Combined.txt`; use ALU.txt directly

**6. Benchmarking — Truvari v5.4.0**
- dipcall and Sniffles2: `truvari bench -r 500 -p 0.7 -P 0.7 --no-ref a --passonly`
- TLDR and xTEA: assessed manually against truth VCF (±50 bp position wiggle)

---

## Results

### Detection summary

All callers produce zero or one false positive. Detection rates are directly comparable using the same position-wiggle criterion (±50 bp).

| Caller | Type | Detected | FP | Recall |
|--------|------|---------|-----|--------|
| dipcall v0.3 | assembly-based (pipeline check) | 200/200 | 0 | 1.000 |
| Sniffles2 (generic) | read-based | 195/200 | 0 | 0.975 |
| TLDR (MEI) | read-based | 200/200 | 1 | 1.000 |
| xTEA (MEI) | read-based | 193/200 | 0 | 0.965 |

### Assembly-based validation — dipcall v0.3

dipcall aligns the VISOR-modified haplotype contigs directly to the reference as assemblies and calls variants. Because the input contigs *are* the ground-truth modified genomes (the same ones used for read simulation), this experiment answers: does craftSV's truth VCF exactly describe what VISOR embedded?

Benchmarked with Truvari v5.4.0 (`--refdist 500 --pctseq 0.7 --pctsize 0.7 --no-ref a`), base = `truth.vcf.gz`, comp = `dipcall_out.dip.vcf.gz`.

| Metric | Value |
|--------|-------|
| TP | 200 |
| FP | 0 |
| FN | 0 |
| Precision | 1.000 |
| Recall | 1.000 |
| F1 | 1.000 |
| Genotype concordance | 1.000 |

Perfect concordance on all 200 insertions with correct phased genotypes — (0,1)→(0,1): 87, (1,0)→(1,0): 113. This confirms that craftSV's truth VCF coordinates and sequences are correct, VISOR correctly embeds each insertion at the specified haplotype and position, and the BED→VISOR→dipcall chain faithfully reconstructs the truth. The dipcall result is a necessary precondition for interpreting the read-based caller results.

### Generic SV caller — Sniffles2

Evaluated with Truvari v5.4.0 (`--refdist 500 --pctseq 0.7 --pctsize 0.7 --no-ref a`).

| Metric | Value |
|--------|-------|
| TP | 195 |
| FP | 0 |
| FN | 5 |
| Precision | 1.000 |
| Recall | 0.975 |
| F1 | 0.987 |
| Genotype concordance | 1.000 |

Sniffles2 achieves near-perfect recall on Alu. Alu insertions (~280–300 bp) are compact and uniformly full-length, making them the easiest ME class to span with HiFi reads — consistent with Sniffles2's best per-class recall across the three benchmarks.

**Genotype note:** Sniffles2 reports all heterozygous calls as unphased `0/1` regardless of which haplotype carried the insertion. Truvari counts these as concordant (gt_concordance=1.0) since both truth and call are heterozygous. The GT matrix reflects this: (0,1)→(0,1): 84, (1,0)→(0,1): 111 — all hap1 truth entries match to Sniffles2 `0/1` calls.

### MEI callers — annotation capabilities

TLDR and xTEA have complementary annotation capabilities. The table below separates detection (comparable across callers) from annotation (caller-specific features assessed independently).

| Annotation | TLDR | xTEA |
|------------|------|------|
| Subfamily | 200/200 (100%) | not reported |
| TSD detected | 179/192 evaluable (93%) | 51/193 (26%) |
| Poly-A detected (binary) | 177/200 (89%) | 193/193 (100%) |
| Poly-A length match (±3 bp) | 148/200 (74%) | not reported |

TLDR provides full per-insertion annotation (subfamily, TSD sequence, poly-A length) for all its detections with high accuracy. xTEA reliably detects poly-A presence across all calls but succeeds on TSD detection for only 26% of Alu calls.

### MEI caller — TLDR

**Note:** TLDR's reference (`teref.human.fa`) contains all four simulated Alu subfamilies (AluYa5, AluYa8, AluYb8, AluYb9) using the same naming as craftSV; no synonym mapping is required.

#### Detection and subfamily concordance

TLDR detects all 200 insertions and correctly classifies the subfamily for all of them. Unlike SVA (where VNTR repetitiveness limits PASS assembly to 26% of calls), Alu insertions are compact and low-complexity relative to the consensus, allowing TLDR to assemble and annotate every insertion.

The one unmatched TLDR call is a false positive (no corresponding craftSV truth entry within ±50 bp).

#### TSD and poly-A

Of the 200 matched insertions, 8 TSDs were flagged as bleed-in artefacts (TSD > 30 bp), leaving 192 evaluable. Among those, 179/192 (93%) matched. Binary poly-A detection (any poly-A in the assembled consensus) succeeds for 177/200 (89%); the 23 failures are cases where TLDR's consensus assembly truncates before the poly-A tail. Poly-A length concordance within ±3 bp is 148/200 (74%), reflecting inherent fuzziness in measuring soft-clipped poly-A boundaries.

### MEI caller — xTEA

| Metric | Count | Rate |
|--------|-------|------|
| Detected | 193/200 | 97% |
| Unmatched xTEA calls | 0 | — |
| TE type correct | 193/193 | 100% |
| TSD detected | 51/193 | 26% |
| Poly-A detected | 193/193 | 100% |

#### Missed insertions

All 200 Alu insertions simulated by craftSV are full-length (retained fraction = 1.000) — the Alu mechanism does not simulate 5′ truncation. The 7 missed insertions therefore cannot be attributed to truncation. All misses are positional: xTEA's clip-read assembly either fails to reach minimum coverage at those loci or is confounded by local sequence context. Detection is slightly uneven across subfamilies: AluYa5 49/50 (98%), AluYa8 50/50 (100%), AluYb8 48/50 (96%), AluYb9 46/50 (92%).

#### TSD

xTEA attempts TSD detection via clip-read analysis at the insertion breakpoint. The 26% success rate (51/193) is substantially lower than TLDR's 93% on evaluable calls. Since all Alu insertions are full-length and compact, the lower TSD rate is not explained by size-related assembly failure; it likely reflects the clip-read approach being less precise than TLDR's consensus-assembly boundary estimation for short (~10–15 bp) TSDs.
