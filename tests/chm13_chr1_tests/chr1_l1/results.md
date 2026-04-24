# craftSV L1 Benchmark — chr1_l1

## Overview

Benchmarks craftSV's `retrotransposition_l1` mechanism (v0.3.0) against a generic SV caller (Sniffles2) and two MEI-specialized callers (TLDR v1.3.0 and xTEA long-read v0.1.0), using chr1 of T2T-CHM13 as the reference. An assembly-based experiment (dipcall) is included as a pipeline validity check — it confirms that craftSV's truth VCF exactly describes what VISOR embedded into the haplotype genomes.

---

## Pipeline

**1. Simulation — craftSV**
- Reference: T2T-CHM13 chr1 (`chm13v2.0.fa`, `allowed_chromosomes: [chr1]`)
- Subfamilies: L1HS (30 insertions), L1PA3 (20 insertions); 50 total
- `min_en_site_quality: 0.833` (≤1 mismatch at EN site); haplotype: random (diploid)
- 85% of insertions are 5′-truncated (Uniform[1–99%] retained from 3′ end); full-length L1 ~6 kb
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
- MEI-specialized: xTEA long-read v0.1.0 (`-y 1` LINE1, `-f 31` all steps including ghost, CHM13 pipeline)
  - Ghost step (`-N`): collects reads from full-length L1 reference copies; requires `tmp/ghost/` to be pre-created before running
  - Output: `classified_results.txt.LINE1.txt` (single-type `-y 1` run; `Combined.txt` is empty)

**6. Benchmarking — Truvari v5.4.0**
- dipcall and Sniffles2: `truvari bench -r 500 -p 0.7 -P 0.7 --no-ref a --passonly`
- TLDR and xTEA: assessed manually against truth VCF (±50 bp position wiggle)

---

## Results

### Detection summary

All callers produce zero false positives. Detection rates are directly comparable using the same position-wiggle criterion (±50 bp).

| Caller | Type | Detected | FP | Recall |
|--------|------|---------|-----|--------|
| dipcall v0.3 | assembly-based (pipeline check) | 50/50 | 0 | 1.000 |
| Sniffles2 (generic) | read-based | 45/50 | 0 | 0.900 |
| TLDR (MEI) | read-based | 49/50 | 0 | 0.980 |
| xTEA (MEI) | read-based | 49/50 | 0 | 0.980 |

### Assembly-based validation — dipcall v0.3

dipcall aligns the VISOR-modified haplotype contigs directly to the reference as assemblies and calls variants. Because the input contigs *are* the ground-truth modified genomes, this answers: does craftSV's truth VCF exactly describe what VISOR embedded?

Benchmarked with Truvari v5.4.0 (`--refdist 500 --pctseq 0.7 --pctsize 0.7 --no-ref a`), base = `truth.vcf.gz`, comp = `dipcall_out.dip.vcf.gz`.

| Metric | Value |
|--------|-------|
| TP | 50 |
| FP | 0 |
| FN | 0 |
| Precision | 1.000 |
| Recall | 1.000 |
| F1 | 1.000 |
| Genotype concordance | 1.000 |

Perfect concordance on all 50 insertions including correct phased genotypes — (1,0)→(1,0): 32, (0,1)→(0,1): 18. This confirms that craftSV's truth VCF coordinates and sequences are correct across the full L1 size range (severely truncated stubs through near-full-length ~6 kb insertions), and that VISOR correctly embeds each insertion at the specified haplotype and position.

### Generic SV caller — Sniffles2

Evaluated with Truvari v5.4.0 (`--refdist 500 --pctseq 0.7 --pctsize 0.7 --no-ref a`).

| Metric | Value |
|--------|-------|
| TP | 45 |
| FP | 0 |
| FN | 5 |
| Precision | 1.000 |
| Recall | 0.900 |
| F1 | 0.947 |
| Genotype concordance | 0.956 |

Lowest recall across the three benchmarks (Alu 0.975, SVA 0.933, L1 0.900). L1 insertions span a wide size range (~220 bp–6 kb depending on truncation depth), making them harder for Sniffles2 to call consistently, particularly at very short and very long extremes.

**Genotype note:** GT concordance is 0.956 (not 1.0), lower than the other benchmarks. The GT matrix shows 2 calls where Sniffles2 returned homozygous `1/1` where the truth is heterozygous — (1,0)→(1,1): 1 and (0,1)→(1,1): 1. At these two loci, reads from both haplotypes likely pile up at the insertion site (possible due to the repetitive nature of the L1 locus or read mismapping), causing Sniffles2 to call a homozygous insertion. The remaining 43/45 matched calls have unphased `0/1` genotypes, consistent with Sniffles2's standard behaviour.

### MEI callers — annotation capabilities

TLDR and xTEA have complementary annotation capabilities. The table below separates detection (comparable across callers) from annotation (caller-specific features assessed independently).

| Annotation | TLDR | xTEA |
|------------|------|------|
| Subfamily (L1HS only) | 16/29 detected (55%; all PASS) | not reported |
| Subfamily (L1PA3) | 0/20 detected (0%; not in TLDR reference) | not reported |
| TSD detected | 27/33 evaluable (82%) | 12/49 (24%) |
| Poly-A detected (binary) | 25/49 (51%) | 48/49 (98%) |
| Poly-A length match (±3 bp) | 11/49 (22%) | not reported |

TLDR provides rich per-insertion annotation when it passes its assembly filter, but subfamily annotation is only available for L1HS (L1PA3 is absent from TLDR's reference). xTEA provides reliable poly-A presence detection across all calls and correctly identifies the TE type (LINE1) for both subfamilies.

### MEI caller — TLDR

**Note:** TLDR names L1HS as `L1Ta`; L1PA3 has no equivalent in TLDR's reference (`teref.human.fa` contains only `L1Ta` and `L1preTa`). Subfamily concordance is evaluated after applying the L1HS → L1Ta synonym; all L1PA3 detections are necessarily miscalls regardless of filter status.

#### Detection and subfamily concordance

TLDR misses 1 insertion: INS.043 (L1PA3, full-length = 6148 bp), likely a locus-specific failure at that position.

Of the 30 L1HS insertions, 16 are correctly classified as `L1Ta` (all with PASS filter). The remaining 14 L1HS pass as calls but receive `NA` subfamily with filter `LeftFlankSize,UnmapCoverNA,NoFamily,NoTEAlignment,ShortIns`. Of the 19 detected L1PA3 insertions, 14 are mislabeled as `L1Ta` and 5 as `NA` — expected since L1PA3 is absent from TLDR's reference.

#### Non-monotonic truncation effect in TLDR (L1HS)

TLDR's PASS rate for L1HS shows a non-monotonic relationship with truncation depth:

| Retained fraction | Behavior |
|---|---|
| ≤9% (~200–550 bp) | PASS — 3' end stubs (3' UTR + poly-A) align cleanly to the L1Ta reference |
| 11–58% | Predominantly FAIL (NoTEAlignment) — partial ORF2 without sufficient flanking context |
| >53% | Predominantly PASS — enough ORF1+ORF2 present for confident alignment |

The failure zone corresponds to insertions retaining primarily the ORF2 reverse transcriptase domain without the landmark 3' UTR or enough ORF1 for anchor. The bimodal structure of PASS recalls (very short stubs + near-full-length) is the defining characteristic of TLDR's L1 failure mode.

#### TSD and poly-A

Of the 49 matched insertions, 5 TSDs were flagged as bleed-in artefacts (>30 bp) and 11 had no TSD reported by TLDR, leaving 33 evaluable. Among those, 27/33 (82%) matched — the same rate as Alu (82%) when evaluated on eligible cases. Binary poly-A detection (any poly-A in the assembled consensus) succeeds for 25/49 (51%), lower than Alu (89%). The low poly-A rate tracks TLDR's assembly failures: the 24 non-PASS/NA calls uniformly return 0 bp poly-A. Poly-A length concordance within ±3 bp is 11/49 (22%).

### MEI caller — xTEA

| Metric | Count | Rate |
|--------|-------|------|
| Detected | 49/50 | 98% |
| Unmatched xTEA calls | 0 | — |
| TE type correct | 49/49 | 100% |
| TSD detected | 12/49 | 24% |
| Poly-A detected | 48/49 | 98% |

#### Per-subfamily detection

| Subfamily | Detected | Rate |
|-----------|---------|------|
| L1HS | 29/30 | 97% |
| L1PA3 | 20/20 | 100% |

#### Missed insertion and failure mode

xTEA misses 1 insertion: INS.006 (L1HS, retained fraction = 0.091, 547 bp). This is the only miss despite xTEA successfully detecting L1HS insertions as short as 222 bp (ret_frac = 0.037), indicating a locus-specific failure rather than a size threshold. Unlike SVA (where xTEA showed a U-shaped failure pattern across size extremes), L1 shows a single, locus-specific miss with no obvious size-dependent pattern.

xTEA correctly types all 49 detections as LINE1, including all L1PA3 insertions — providing correct family-level classification where TLDR must fall back to the closest reference entry (L1Ta). TLDR and xTEA miss different insertions (TLDR: full-length L1PA3; xTEA: short L1HS), making their failure modes complementary.

#### TSD

xTEA detects TSDs for 12/49 (24%) of L1 calls (L1HS: 7/29; L1PA3: 5/20), consistent with the low rates observed in SVA (17%) and Alu (26%). Clip-read-based TSD detection is limited by mapping ambiguity near repetitive insertion boundaries and by short TSD length (~7–20 bp), which is difficult to recover from clip-read alignment alone.



<!-- echo "sample1" > /tmp/xtea_ids.txt
echo "sample1	/data/hirsam/data_craftsv/chr1_l1/validation_output/mapped.bam" > /tmp/xtea_bams.txt

python /install/xtea_long/xtea_long/gnrt_pipeline_local_long_read_CHM13.py \
-i /tmp/xtea_ids.txt \
-b /tmp/xtea_bams.txt \
-p /data/hirsam/data_craftsv/chr1_l1/validation_output/xtea_out/ \
-o /data/hirsam/data_craftsv/chr1_l1/validation_output/xtea_run.sh \
-r /genome/chm13v2.0.fa \
--xtea /install/xtea_long/xtea_long/ \
--rep /install/xtea_long/ \
--gene /install/xtea_long/rep_lib_annotation/gene_annotation/chm13v2.0_GENCODEv35_CAT_Liftoff.vep.gff3 \
	--rmsk /install/xtea_long/LINE/chm13/chm13_L1_larger_500_with_all_L1HS.out \
	--cns /install/xtea_long/consensus/ \
	-f 31 -y 1 \
-n 8 -->
