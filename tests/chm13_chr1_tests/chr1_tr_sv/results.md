# craftSV TR-SV Benchmark — chr1_tr_sv

## Overview

Benchmarks craftSV's `tandem_repeat_expansion` and `tandem_repeat_contraction` mechanisms (v0.4.0) against a generic SV caller (Sniffles2 v2.7.5) and an assembly-based pipeline validity check (dipcall v0.3), using chr1 of T2T-CHM13 as the reference. Loci are drawn from the population-informed slim TR catalog (`chm13.v2.slim.tsv`), which carries per-locus `ref_copies`, `pop_min`, and `pop_max` derived from population data.

---

## Pipeline

**1. Simulation — craftSV**
- Reference: T2T-CHM13 chr1 (`chm13v2.0.fa`, `allowed_chromosomes: [chr1]`)
- Catalog: `chm13.v2.slim.tsv` (population-informed TR loci)
- Tandem repeat expansions (INS): 200, `min_svlen: 50`; haplotype: random (diploid)
- Tandem repeat contractions (DEL): 100, `min_svlen: 50`; haplotype: random (diploid)
- Total: 300 SVs (200 INS, 100 DEL)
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
- Generic: Sniffles2 v2.7.5

**6. Benchmarking — Truvari v5.4.0**
- dipcall and Sniffles2: `truvari bench -r 500 -p 0.7 -P 0.7 --no-ref a --passonly`

---

## Results

### Detection summary

All callers produce zero or one false positive. Detection rates are directly comparable using the same Truvari criterion (`--refdist 500 --pctseq 0.7 --pctsize 0.7`).

| Caller | Type | TP | FP | FN | Recall | Precision | F1 |
|--------|------|----|----|----|--------|-----------|-----|
| dipcall v0.3 | assembly-based (pipeline check) | 300 | 0 | 0 | 1.000 | 1.000 | 1.000 |
| Sniffles2 (generic) | read-based | 299 | 1 | 1 | 0.997 | 0.997 | 0.997 |

### Assembly-based validation — dipcall v0.3

dipcall aligns the VISOR-modified haplotype contigs directly to the reference as assemblies and calls variants. Because the input contigs *are* the ground-truth modified genomes, this confirms that craftSV's truth VCF exactly describes what VISOR embedded.

Benchmarked with Truvari v5.4.0 (`--refdist 500 --pctseq 0.7 --pctsize 0.7 --no-ref a`), base = `truth.vcf.gz`, comp = `dipcall_out.dip.vcf.gz`.

| Metric | Value |
|--------|-------|
| TP | 300 |
| FP | 0 |
| FN | 0 |
| Precision | 1.000 |
| Recall | 1.000 |
| F1 | 1.000 |
| Genotype concordance | 1.000 |

Perfect concordance on all 300 variants with correct phased genotypes — (1,0)→(1,0):168, (0,1)→(0,1):132. This confirms that craftSV's truth VCF coordinates and sequences are correct across the full simulated size range (50 bp contractions through 11 kb expansions), and that VISOR correctly embeds each variant at the specified haplotype and position.

### Generic SV caller — Sniffles2

Evaluated with Truvari v5.4.0 (`--refdist 500 --pctseq 0.7 --pctsize 0.7 --no-ref a`).

| Metric | Value |
|--------|-------|
| TP | 299 |
| FP | 1 |
| FN | 1 |
| Precision | 0.997 |
| Recall | 0.997 |
| F1 | 0.997 |
| Genotype concordance | 0.993 |

Near-perfect performance. Sniffles2 reports all heterozygous calls as unphased `0/1`; Truvari counts these as concordant. The GT matrix shows 2 homozygous miscalls (truth het → called `1/1`): (1,0)→(1,1):1 and (0,1)→(1,1):1, likely at loci where reads from both haplotypes pile up at the insertion site due to the repetitive nature of the expanded TR.

#### False negative

The one missed insertion is **INS.171** (chr1:5,532,648, 11,066 bp, motif `CACACTCCACCCTCACCCCTCAGCTCAGCTCCCACA`, haplotype 1). At 11 kb, this is the largest simulated TR expansion and exceeds the typical span of individual HiFi reads, making it difficult for Sniffles2 to recover enough reads bridging the full insertion for a confident call.

#### False positive

The one spurious call is a 5,776 bp `CACACTCCCCC` insertion at chr1:304,804 (Sniffles2 support: 6 reads, VAF=0.395). The nearest truth variant is INS.147 (chr1:306,357, 7,302 bp, same CACACTCCCCC motif). The two positions are 1,553 bp apart — outside Truvari's 500 bp refdist window — so they cannot be matched. This is a positional displacement artifact: for very large TR expansions, reads spanning the insertion do not anchor reliably at the exact breakpoint, causing Sniffles2 to place the call at an incorrect but nearby position and with a smaller recovered size (5,776 vs 7,302 bp, below the 70% size match threshold).
