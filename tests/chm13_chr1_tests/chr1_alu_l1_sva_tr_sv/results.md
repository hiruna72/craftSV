# craftSV Mixed-Mechanism Benchmark — chr1_alu_l1_sva_tr_sv

## Overview

Benchmarks all five live craftSV mechanisms together (v0.4.0) — Alu retrotransposition, L1 retrotransposition, SVA retrotransposition, tandem repeat expansion, and tandem repeat contraction — on chr1 of T2T-CHM13. Uses a pipeline validity check (dipcall v0.3), a generic SV caller (Sniffles2 v2.7.5), and an SV annotation tool (SVscanner v0.3.0) to evaluate both detection and mechanism-level annotation concordance. SVscanner classifies SVs as mobile element insertions (MEI) or tandem repeats using RepeatMasker and TRF, making it a direct counterpart to craftSV's mechanism labels.

SVA subfamilies are restricted to those present in TLDR's `teref.human.fa` (AluYa5, AluYb8, AluYb9, AluYa8) to enable future subfamily concordance evaluation with TLDR.

---

## Pipeline

**1. Simulation — craftSV**
- Reference: T2T-CHM13 chr1 (`chm13v2.0.fa`, `allowed_chromosomes: [chr1]`)
- `min_en_site_quality: 0.833` (at most 1 mismatch from TTTTAA)
- Alu retrotransposition: 200 insertions (AluYa5:50, AluYb8:50, AluYb9:50, AluYa8:50)
- L1 retrotransposition: 50 insertions (L1HS:30, L1PA3:20)
- SVA retrotransposition: 195 insertions (SVA_D:40, SVA_F:40, SVA_E:40, SVA_C:25, SVA_B:25, SVA_A:25)
- Tandem repeat expansions (INS): 200, `min_svlen: 50`
- Tandem repeat contractions (DEL): 100, `min_svlen: 50`
- Total: 745 SVs; catalog: `chm13.v2.slim.tsv`; seed: 42; haplotype: random (diploid)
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
- Assembly-based: dipcall v0.3 — VISOR-modified haplotype contigs used directly as assemblies (pipeline validity check). N-filter bypass applied (`dipcall-aux.js` line 101 commented out; required for SVA VNTR sequences — see [chr1_sva results](../chr1_sva/results.md)).
- Generic: Sniffles2 v2.7.5

**6. MEI + TR annotation — SVscanner v0.3.0**
- Input: Sniffles2 VCF (full ALT insertion sequences)
- Tools: RepeatMasker 4.2.0 (Dfam 3.9) for MEI classification; TRF for tandem repeat classification; STRchive for pathogenic STR locus intersection
- Output: `validation_output/svscanner/annotated.vcf.gz`
- Key INFO tag: `FINAL_CLASSIFICATION` — hierarchical label combining both signals: `Repetitive/Mobile/SINE`, `Repetitive/Mobile/LINE`, `Repetitive/Mobile/Retroposon`, `Repetitive/Tandem/VNTR`, `Repetitive/Tandem/STR`, etc.

**7. Benchmarking — Truvari v5.4.0**
- dipcall and Sniffles2: `truvari bench -r 500 -p 0.7 -P 0.7 --no-ref a --passonly`
- Annotation concordance: `scripts/compare_craftsv_svscanner.py --bench validation_output/sv_comp/bench_sniffles_svscanner`
- Concordance outputs: `validation_output/craftsv_svscanner_concord.txt` (summary), `validation_output/craftsv_svscanner_concord.tsv` (per-variant table)

---

## Results

### Detection summary

All callers produce zero false positives. dipcall provides the pipeline validity check; Sniffles2 reflects realistic read-based detection performance.

| Caller | TP | FP | FN | Recall | Precision | F1 |
|--------|----|----|-----|--------|-----------|-----|
| dipcall v0.3 | 745 | 0 | 0 | 1.000 | 1.000 | 1.000 |
| Sniffles2 v2.7.5 | 705 | 0 | 40 | 0.946 | 1.000 | 0.972 |

---

### Assembly-based validation — dipcall v0.3

Perfect concordance across all 745 variants with correct phased genotypes — (1,0)→(1,0):375, (0,1)→(0,1):370. Confirms that craftSV's truth VCF exactly describes what VISOR embedded across all five mechanism types simultaneously.

| Metric | Value |
|--------|-------|
| TP | 745 |
| FP | 0 |
| FN | 0 |
| Precision | 1.000 |
| Recall | 1.000 |
| F1 | 1.000 |
| Genotype concordance | 1.000 |

---

### Generic SV caller — Sniffles2 v2.7.5

| Metric | Value |
|--------|-------|
| TP | 705 |
| FP | 0 |
| FN | 40 |
| Precision | 1.000 |
| Recall | 0.946 |
| F1 | 0.972 |
| Genotype concordance | 0.986 |

GT matrix: (1,0)→(0,1):349, (1,0)→(1,1):6, (0,1)→(0,1):346, (0,1)→(1,1):4. Sniffles2 reports all heterozygous calls as unphased `0/1`; the 10 homozygous miscalls (`1/1`) are counted as GT errors.

#### Per-mechanism detection

| Mechanism | Truth | TP | FN | Recall |
|-----------|-------|----|----|--------|
| `retrotransposition_alu` | 200 | 194 | 6 | 0.970 |
| `retrotransposition_l1` | 50 | 45 | 5 | 0.900 |
| `retrotransposition_sva` | 195 | 170 | 25 | 0.872 |
| `tandem_repeat_expansion` | 200 | 196 | 4 | 0.980 |
| `tandem_repeat_contraction` | 100 | 100 | 0 | 1.000 |

#### False negatives

**Alu (6 FNs):** All six are full-length insertions (~311–338 bp), spanning all four simulated subfamilies (AluYa5:2, AluYb8:2, AluYb9:1, AluYa8:1).

**L1 (5 FNs):** All five are large insertions (2,105–6,085 bp); four are L1HS, one is L1PA3.

**SVA (25 FNs):** Sizes range from 645 to 3,400 bp, spanning all six subfamilies. The same pattern was observed in the [chr1_sva benchmark](../chr1_sva/results.md).

**TR expansion (4 FNs):** Sizes 53, 1,227, 2,311, and 38,608 bp. The 38,608 bp event is the largest simulated TR expansion.

---

### SVscanner annotation concordance

SVscanner annotates Sniffles2 calls with `FINAL_CLASSIFICATION` using RepeatMasker (Dfam 3.9) for mobile elements and TRF for tandem repeats. Classification is at the **repeat family level** — `SINE`, `LINE`, `Retroposon`, `VNTR`, `STR` — not subfamily level (no AluYa5 vs AluYb8 distinction in the VCF).

Expected classification per craftSV mechanism:

| craftSV mechanism | Expected SVscanner family |
|-------------------|--------------------------|
| `retrotransposition_alu` | `Repetitive/Mobile/SINE` |
| `retrotransposition_l1` | `Repetitive/Mobile/LINE` |
| `retrotransposition_sva` | `Repetitive/Mobile/Retroposon` |
| `tandem_repeat_expansion` | `Repetitive/Tandem/*` |
| `tandem_repeat_contraction` | `Repetitive/Tandem/*` |

Concordance categories: **correct** = expected family present in `FINAL_CLASSIFICATION`; **ambiguous** = mixed TRF+RM signal or no-subtype mobile/tandem label (SVscanner detected repetitive content but could not resolve the family cleanly); **wrong** = clearly incorrect family or `NON_REPETITIVE`.

#### Per-mechanism concordance

| Mechanism | Matched | Correct | Ambiguous | Wrong |
|-----------|---------|---------|-----------|-------|
| `retrotransposition_alu` | 194 | 187 (96%) | 7 (4%) | 0 |
| `retrotransposition_l1` | 45 | 44 (98%) | 1 (2%) | 0 |
| `retrotransposition_sva` | 170 | 96 (56%) | 71 (42%) | 3 (2%) |
| `tandem_repeat_expansion` | 196 | 176 (90%) | 17 (9%) | 3 (2%) |
| `tandem_repeat_contraction` | 100 | 80 (80%) | 8 (8%) | 12 (12%) |

#### Classification breakdown

**Alu (194 matched):**
- 184 → `Repetitive/Mobile/SINE` ✓
- 3 → `Repetitive/Mixed/SINE` ✓
- 7 → `Repetitive/Mixed/TR` ~

**L1 (45 matched):**
- 44 → `Repetitive/Mobile/LINE` ✓
- 1 → `Repetitive/Mobile` ~

**SVA (170 matched):**
- 96 → `Repetitive/Mobile/Retroposon` ✓
- 36 → `Repetitive/Mobile` ~
- 20 → `Repetitive/Mixed` ~
- 12 → `Repetitive/Tandem` ~
- 3 → `Repetitive/Mixed/VNTR` ~
- 3 → `Repetitive/Tandem/VNTR` ✗

The SVA ambiguous/wrong rate (44%) is consistent with SVA's VNTR domain structure: SVA insertions contain 343–2,548 bp of tandemly repeated 49 bp units, which TRF can classify independently of the mobile element signal.

**Tandem repeat expansion (196 matched):**
- 118 → `Repetitive/Tandem/VNTR` ✓ (period 7–100 bp)
- 52 → `Repetitive/Tandem/STR` ✓ (period 2–6 bp)
- 5 → `Repetitive/Tandem/HOMO` ✓ (period 1 bp)
- 1 → `Repetitive/Tandem/TR` ✓ (period > 100 bp)
- 16 → `Repetitive/Mixed/VNTR` ~
- 1 → `Repetitive/Mixed/STR` ~
- 2 → `Repetitive/Mobile/LTR` ✗
- 1 → `NON_REPETITIVE` ✗

**Tandem repeat contraction (100 matched):**
- 41 → `Repetitive/Tandem/VNTR` ✓
- 34 → `Repetitive/Tandem/STR` ✓
- 4 → `Repetitive/Tandem` ✓
- 1 → `Repetitive/Tandem/TR` ✓
- 8 → `Repetitive/Mixed/VNTR` ~
- 9 → `NON_REPETITIVE` ✗
- 2 → `Repetitive/Mobile/LTR` ✗
- 1 → `Repetitive/Mobile/Retroposon` ✗
