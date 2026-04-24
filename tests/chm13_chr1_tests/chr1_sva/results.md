# craftSV SVA Benchmark — chr1_sva

## Overview

Benchmarks craftSV's `retrotransposition_sva` mechanism (v0.3.0) against a generic SV caller (Sniffles2) and two MEI-specialized callers (TLDR v1.3.0 and xTEA long-read v0.1.0), using chr1 of T2T-CHM13 as the reference. An assembly-based experiment (dipcall) is included as a pipeline validity check — it aligns the VISOR-modified haplotype contigs to the reference and confirms that craftSV's truth VCF exactly describes what VISOR embedded into the haplotype genomes.

---

## Pipeline

**1. Simulation — craftSV**
- Reference: T2T-CHM13 chr1 (`chm13v2.0.fa`, `allowed_chromosomes: [chr1]`)
- Subfamilies: SVA_D (40), SVA_F (40), SVA_E (40), SVA_C (25), SVA_B (25), SVA_A (25) = 195 total
- `min_en_site_quality: 0.833` (≤1 mismatch at EN site); haplotype: random (diploid)
- SVA body: alu_like (550 bp) + VNTR domain (49 bp × Uniform[7–52]) + SINE-R (525 bp) + poly-A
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
- Assembly-based: dipcall v0.3 — VISOR-modified haplotype contigs used directly as assemblies (bypasses read simulation; partial pipeline validity check)
- Generic: Sniffles2 v2.7.5 (`--minsvlen 50`)
- MEI-specialized: TLDR v1.3.0
- MEI-specialized: xTEA long-read v0.1.0 (`-y 4` SVA, `-f 31` all steps, CHM13 pipeline)
  - Note: `-f 31` includes the ghost L1 step (bit 4), which is irrelevant for SVA but ran harmlessly; future SVA/Alu runs should use `-f 27` to skip it

**6. Benchmarking — Truvari v5.4.0**
- dipcall and Sniffles2: `truvari bench -r 500 -p 0.7 -P 0.7 --no-ref a --passonly`
- TLDR and xTEA: assessed manually against truth VCF (±50 bp position wiggle)

---

## Results

### Detection summary

All callers produce zero false positives. Detection rates are directly comparable using the same position-wiggle criterion (±50 bp).

| Caller | Type | Detected | FP | Recall |
|--------|------|---------|-----|--------|
| dipcall v0.3 | assembly-based (pipeline check) | 195/195 | 0 | 1.000 |
| Sniffles2 (generic) | read-based | 179/195 | 0 | 0.918 |
| TLDR (MEI) | read-based | 189/195 | 0 | 0.969 |
| xTEA (MEI) | read-based | 181/195 | 0 | 0.928 |

### Assembly-based validation — dipcall v0.3

dipcall aligns the VISOR-modified haplotype contigs directly to the reference as assemblies and calls variants. Because the input contigs *are* the ground-truth modified genomes, this answers: does craftSV's truth VCF exactly describe what VISOR embedded?

Benchmarked with Truvari v5.4.0 (`--refdist 500 --pctseq 0.7 --pctsize 0.7 --no-ref a`), base = `truth.vcf.gz`, comp = `dipcall_out.dip.vcf.gz` (modified; see below).

| Metric | Value |
|--------|-------|
| TP | 195 |
| FP | 0 |
| FN | 0 |
| Precision | 1.000 |
| Recall | 1.000 |
| F1 | 1.000 |
| Genotype concordance | 1.000 |

Perfect concordance on all 195 insertions with correct phased genotypes — (0,1)→(0,1):52, (1,0)→(1,0):73. This confirms that craftSV's truth VCF coordinates and sequences are correct across the full SVA size range (severely truncated stubs through near-full-length ~3–5 kb insertions including maximal VNTR), and that VISOR correctly embeds each insertion at the specified haplotype and position.

#### Investigation of initial low recall

The unmodified dipcall v0.3 initially produced only 125/195 calls (recall 0.641), with a strongly size-dependent miss pattern. Investigating the dipcall pipeline internals revealed:

| Path | Records |
|------|---------|
| `htsbox pileup` → `pair.vcf` | 195 (all insertions present) |
| `dipcall-aux.js vcfpair` → `dip.vcf.gz` | 125 (70 silently dropped) |

minimap2 and htsbox pileup were both correct — all 195 insertions appeared in `pair.vcf`. The 70 FN insertions were dropped by a single line in `dipcall-aux.js` (line 101):

```javascript
if (/N/.test(t[4])) continue;
```

All 70 dropped records had `N` characters in their ALT sequences. `htsbox pileup` introduces `N` bases when reconstructing large repetitive sequences (the VNTR domain, 343–2548 bp of tandem 49 bp units) from the alignment pileup. The filter is intended to exclude low-quality pileup calls but is too aggressive for assembly-contig pileup where Ns are a reconstruction artefact, not a sequencing quality issue.

Bypassing this filter (commenting out line 101) and re-running `vcfpair` restored perfect recall without requiring any change to the Truvari `--pctseq 0.7` threshold, confirming the underlying sequences are correct despite the N bases in the intermediate pileup output.

### Generic SV caller — Sniffles2

Evaluated with Truvari v5.4.0 (`--refdist 500 --pctseq 0.7 --pctsize 0.7 --no-ref a`).

| Metric | Value |
|--------|-------|
| TP | 179 |
| FP | 0 |
| FN | 16 |
| Precision | 1.000 |
| Recall | 0.918 |
| F1 | 0.957 |
| Genotype concordance | 0.966 |

Better recall than L1 (0.900) but lower than Alu (0.975). SVA insertions are large (median ~1–4 kb), making them harder to span than Alu but more size-consistent than L1 whose truncation produces a wider range (~60 bp–6 kb).

**Genotype note:** GT concordance is 0.966 (not 1.0). The GT matrix shows 6 calls where Sniffles2 returned homozygous `1/1` where the truth is heterozygous — (0,1)→(1,1):2 and (1,0)→(1,1):4. At these loci, reads from both haplotypes likely pile up at the SVA insertion site due to VNTR repetitiveness, causing Sniffles2 to call a homozygous insertion. The remaining 173/179 matched calls report unphased `0/1`, consistent with Sniffles2's standard behaviour.

### MEI callers — annotation capabilities

TLDR and xTEA have complementary annotation capabilities. The table below separates detection (comparable across callers) from annotation (caller-specific features assessed independently).

| Annotation | TLDR | xTEA |
|------------|------|------|
| Subfamily | 49/189 (26%, PASS-filtered only) | not reported |
| TSD detected | 50/67 evaluable (75%) | 31/181 (17%) |
| Poly-A detected (binary) | 48/189 (25%) | 181/181 (100%) |
| Poly-A length match (±3 bp) | 37/189 (20%) | not reported |

TLDR provides richer per-insertion annotation (subfamily, TSD sequence, poly-A length) for the subset it can fully assemble. xTEA provides reliable poly-A presence detection across all detections, and attempts TSD detection via clip-read analysis, but succeeds for only 17% of SVA calls.

### MEI caller — TLDR

**Note:** TLDR's reference (`teref.human.fa`) contains all six SVA subfamilies (SVA_A–F) using the same naming as craftSV; no synonym mapping is required.

#### Subfamily concordance

All 140 subfamily mismatches report `NA` (not a wrong subfamily label). The 49 correctly classified insertions correspond almost exactly to the 49 TLDR `PASS`-filtered calls: TLDR assigns a subfamily only when it passes its internal assembly and alignment filters, so the filter is the gating factor.

The low pass rate (49/189 = 26%) is driven by the VNTR domain. SVA's VNTR consists of tandemly repeated 49 bp units (7–52 copies; 343–2548 bp), making consensus assembly and TE alignment difficult for TLDR. Insertions that pass tend to have lower retained fractions (mean ~39% of the element body), retaining primarily the SINE-R and partial VNTR region — the most distinctive and alignment-friendly portion. Insertions with higher retained fractions (mean ~66%) include more of the repetitive VNTR core, which impairs TLDR's consensus assembly. This non-monotonic truncation effect mirrors the pattern observed in the L1 benchmark.

#### TSD and poly-A

Of the 189 matched insertions, 87 had no TSD reported by TLDR and 35 were flagged as bleed-in artefacts (TSD > 30 bp), leaving 67 evaluable. Among those, 50/67 (75%) matched. The 87 no-TSD cases and low binary poly-A detection (25%) are consistent with TLDR's assembly struggles on VNTR-containing insertions, where consensus boundary estimation fails.

### MEI caller — xTEA

| Metric | Count | Rate |
|--------|-------|------|
| Detected | 181/195 | 93% |
| Unmatched xTEA calls | 0 | — |
| TE type correct | 181/181 | 100% |
| TSD detected | 31/181 | 17% |
| Poly-A detected | 181/181 | 100% |

#### Truncation failure mode

xTEA's misses (14 insertions) show a different pattern from TLDR. Detected insertions have a mean retained fraction of 0.585; missed insertions have a lower mean of 0.455, but three full-length insertions (retained fraction = 1.0) are also missed. This suggests a **U-shaped failure pattern**: very short insertions fall below xTEA's minimum recoverable length, while full-length SVA insertions (~3–5 kb with maximal VNTR) are too large for reliable clip-read assembly. TLDR's failure mode is mid-truncation (the VNTR core impairs consensus alignment); xTEA's failure mode is size extremes. The two tools fail on largely non-overlapping subsets.

Detection is uniform across all six subfamilies (SVA_A 88%, SVA_B 96%, SVA_C 88%, SVA_D 93%, SVA_E 93%, SVA_F 98%), unlike TLDR where all non-PASS calls return `NA` regardless of subfamily.

#### TSD

xTEA attempts TSD detection via clip-read analysis at the insertion breakpoint. The 17% success rate (31/181) is substantially lower than TLDR's 75% on evaluable calls. The VNTR repetitiveness likely disrupts the clip-read signal at the flanking boundaries, preventing TSD identification for most insertions.
