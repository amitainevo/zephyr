# Zephyr respiratory-virus surveillance — Q1: viruses present, confidence & genome coverage

**Question.** Across ten or more swab pools: what viruses are present, and how confident are we?
What kind of genome coverage do we see for common respiratory viruses?

**Sample.** 10 pools chosen to span the full timeline (Jun 18th 2024 → Jun 13th 2026) across five
Boston collection sites (KEN, MBTA_Ha, Copl, SoS, Other_fs). The pipeline scales to any subset or
all 315 published pools by changing one argument.

## Method (one existing tool, applied)

Reads carry no taxonomy in their headers (bare ONT read UUIDs), so we assign taxonomy ourselves.
Each read is aligned with **minimap2** (via its official Python binding `mappy`, `map-ont` preset)
against a curated panel of 34 RefSeq genomes for common respiratory viruses (SARS-CoV-2, RSV A/B,
hMPV, parainfluenza 1–4, seasonal coronaviruses 229E/OC43/NL63/HKU1, rhinovirus A/B/C,
enterovirus-D68, adenovirus B/C, influenza A/B segments). We keep each read's best primary hit and
aggregate per species. One tool answers both questions: *which* reference a read hits → identity;
*where* it lands → coverage.

### Columns

| column | meaning |
|---|---|
| `reads` | number of reads assigned to the species (best primary hit) |
| `mean_pid` | mean alignment % identity = matching bases / alignment block length |
| `breadth_pct` | % of the reference genome covered by ≥1 read (how *much* of the genome we saw) |
| `mean_depth` | average per-base read depth over the reference (how *many times* we saw it) |
| `mean_mapq` | mean minimap2 mapping quality, 0–60 (60 = read maps **uniquely**; low = read also matches other references → ambiguous) |
| `confidence` | High / Medium / Low (rule below) |

### Confidence rule

- **High** — `reads ≥ 10` **and** `breadth ≥ 40%` **and** `mean_mapq ≥ 10`
- **Medium** — `reads ≥ 5` **and** `breadth ≥ 10%`
- **Low** — otherwise (few reads, sliver of genome, or ambiguous mapping)

Low `mean_pid` does **not** by itself lower the call: a divergent strain can still be a confident
hit (full breadth + many reads), it just means the species label is approximate (exact subtype
differs from the reference genome).

---

## Full results (all detections, including low-confidence)

### Jun 18th 2024 — KEN-NAS-P1  *(1 read total, 1 assigned)*

| species | reads | mean_pid | breadth% | mean_depth | mean_mapq | confidence |
|---|---|---|---|---|---|---|
| SARS-CoV-2 | 1 | 100.0 | 0.2 | 0.00 | 33.0 | Low |

### Aug 12th 2025 — MBTA_Ha-NAS  *(386 reads, 112 assigned)*

| species | reads | mean_pid | breadth% | mean_depth | mean_mapq | confidence |
|---|---|---|---|---|---|---|
| SARS-CoV-2 | 70 | 98.7 | 40.2 | 3.02 | 60.0 | **High** |
| hCoV-NL63 | 38 | 97.8 | 23.2 | 1.68 | 60.0 | Medium |
| Rhinovirus-C | 3 | 74.9 | 19.3 | 0.47 | 53.0 | Low |
| Rhinovirus-A | 1 | 72.2 | 13.9 | 0.14 | 36.0 | Low |

### Nov 8th 2025 — Copl-NAS-P2  *(22 reads, 5 assigned)*

| species | reads | mean_pid | breadth% | mean_depth | mean_mapq | confidence |
|---|---|---|---|---|---|---|
| Rhinovirus-B | 5 | 77.9 | 27.5 | 0.72 | 13.0 | Medium |

### Dec 5th 2025 — MBTA_Ha-NAS-P2  *(52 reads, 0 assigned)*

No reads assigned to the panel. The 52 reads are vertebrate-infecting viral reads outside our
curated respiratory panel (see caveats).

### Jan 22nd 2026 — Copl-NAS-P1  *(71 reads, 62 assigned)*

| species | reads | mean_pid | breadth% | mean_depth | mean_mapq | confidence |
|---|---|---|---|---|---|---|
| hCoV-229E | 45 | 97.9 | 26.0 | 0.70 | 59.6 | Medium |
| hCoV-NL63 | 10 | 98.8 | 1.5 | 0.06 | 49.0 | Low |
| hCoV-HKU1 | 4 | 98.9 | 11.3 | 0.14 | 60.0 | Low |
| SARS-CoV-2 | 2 | 98.3 | 4.1 | 0.08 | 60.0 | Low |
| Rhinovirus-C | 1 | 77.4 | 3.3 | 0.03 | 14.0 | Low |

### Feb 18th 2026 — Copl-NAS-P2  *(121,514 reads, 120,732 assigned)*

| species | reads | mean_pid | breadth% | mean_depth | mean_mapq | confidence |
|---|---|---|---|---|---|---|
| hCoV-229E | 119,795 | 97.1 | 96.8 | 13153.01 | 60.0 | **High** |
| hCoV-OC43 | 474 | 97.6 | 32.1 | 39.43 | 60.0 | Medium |
| Rhinovirus-B | 239 | 69.5 | 14.7 | 33.02 | 12.5 | Medium |
| Rhinovirus-C | 205 | 72.1 | 92.0 | 61.83 | 49.4 | **High** |
| Rhinovirus-A | 12 | 75.8 | 64.5 | 1.13 | 37.4 | **High** |
| hCoV-HKU1 | 4 | 98.8 | 32.3 | 0.46 | 60.0 | Low |
| SARS-CoV-2 | 2 | 98.3 | 18.8 | 0.19 | 60.0 | Low |
| Influenza-A | 1 | 95.8 | 10.0 | 0.10 | 60.0 | Low |

### Mar 16th 2026 — SoS-NAS-P2  *(299,930 reads, 109,251 assigned)*

| species | reads | mean_pid | breadth% | mean_depth | mean_mapq | confidence |
|---|---|---|---|---|---|---|
| Rhinovirus-C | 79,945 | 69.7 | 91.5 | 38729.32 | 53.9 | **High** |
| Rhinovirus-A | 28,683 | 77.9 | 90.2 | 1735.29 | 28.1 | **High** |
| Rhinovirus-B | 576 | 79.1 | 6.9 | 20.72 | 2.8 | Low |
| hCoV-NL63 | 27 | 96.9 | 86.0 | 2.25 | 60.0 | **High** |
| hCoV-229E | 18 | 95.7 | 76.4 | 1.84 | 60.0 | **High** |
| Human metapneumovirus | 1 | 83.3 | 17.9 | 0.18 | 60.0 | Low |
| Enterovirus-D68 | 1 | 76.5 | 2.7 | 0.03 | 6.0 | Low |

### Apr 4th 2026 — SoS-NAS-P1  *(129,031 reads, 59,710 assigned)*

| species | reads | mean_pid | breadth% | mean_depth | mean_mapq | confidence |
|---|---|---|---|---|---|---|
| Rhinovirus-A | 43,713 | 72.1 | 99.6 | 16965.55 | 32.1 | **High** |
| hCoV-229E | 15,909 | 96.8 | 100.0 | 1446.52 | 60.0 | **High** |
| SARS-CoV-2 | 76 | 97.3 | 24.2 | 8.17 | 60.0 | Medium |
| hCoV-NL63 | 6 | 95.0 | 24.7 | 0.46 | 60.0 | Medium |
| Rhinovirus-C | 5 | 74.3 | 37.9 | 0.64 | 30.6 | Medium |
| Rhinovirus-B | 1 | 67.0 | 11.4 | 0.11 | 3.0 | Low |

### May 9th 2026 — Other_fs-NAS-P3  *(30,417 reads, 15,802 assigned)*

| species | reads | mean_pid | breadth% | mean_depth | mean_mapq | confidence |
|---|---|---|---|---|---|---|
| Rhinovirus-A | 15,621 | 76.4 | 92.2 | 5695.73 | 54.2 | **High** |
| Rhinovirus-C | 156 | 73.6 | 40.2 | 45.82 | 16.4 | **High** |
| hCoV-NL63 | 18 | 94.3 | 57.2 | 1.76 | 60.0 | **High** |
| Rhinovirus-B | 6 | 73.9 | 87.5 | 1.99 | 44.5 | Medium |
| hCoV-229E | 1 | 96.9 | 11.9 | 0.12 | 60.0 | Low |

### Jun 13th 2026 — MBTA_Ha-NAS-P1  *(23,830 reads, 21,057 assigned)*

| species | reads | mean_pid | breadth% | mean_depth | mean_mapq | confidence |
|---|---|---|---|---|---|---|
| Rhinovirus-B | 19,955 | 78.1 | 96.4 | 9020.99 | 54.2 | **High** |
| Rhinovirus-A | 1,101 | 73.9 | 94.0 | 396.66 | 58.1 | **High** |
| hCoV-OC43 | 1 | 98.7 | 12.2 | 0.12 | 60.0 | Low |

---

## What is circulating (cross-pool synthesis)

- **Rhinovirus (A/B/C)** is the most consistently detected agent — present in 8/10 pools and the
  dominant virus in four of them, often at enormous depth.
- **Seasonal "common-cold" coronaviruses** (229E, NL63, OC43, HKU1) are the second theme. hCoV-229E
  is the single most abundant detection in the whole set (Feb 18th 2026, ~120k reads).
- **SARS-CoV-2** recurs at low levels in many pools and is High-confidence only once (Aug 12th 2025).
- **Influenza A, hMPV, enterovirus-D68** appear only as single-read traces (all Low).
- Multiple viruses co-occur per pool — expected, since each pool is many swabs combined.

## Genome coverage for common respiratory viruses

- **High-titer pools yield near-complete genomes**: hCoV-229E at 97–100% breadth and 1,400–13,000×
  depth; rhinovirus at 90–100% breadth and up to ~39,000× depth. That is consensus- and
  variant-calling quality.
- **Most other detections are partial** — single-digit to ~40% breadth, sub-1× depth — real reads
  but not genome-complete.
- **Identity splits by family**: coronaviruses map at ~95–99% identity (close to the reference),
  rhinoviruses at ~70–78% — clearly rhinovirus by breadth and depth, but a divergent genotype
  relative to the RefSeq genome.

---

## Why the High-confidence calls are trustworthy (beyond the three thresholds)

The thresholds (reads, breadth, MAPQ) are the gate, but the *reason* these calls hold up is deeper:

1. **Independent signals converge.** Read count, breadth, depth, % identity and MAPQ measure
   different things and can fail independently. A contaminant or a spurious hit typically trips one
   but not all. When all five agree (e.g. hCoV-229E on Feb 18th 2026: 120k reads, 97% breadth,
   13,000× depth, 97% id, MAPQ 60), there is no single-point failure mode left that explains the
   data — that agreement, not any one number, is the confidence.

2. **Breadth rules out the classic false positives.** A read matching only a short *conserved*
   region (a motif shared across related viruses), or a PCR/index artifact, produces a tall but
   *narrow* pile — high depth, low breadth. Coverage spread across **90–100% of the genome** means
   reads tile the *entire* genome, including non-conserved regions unique to that species. That
   pattern can only come from the actual genome being present, not from a shared sub-sequence.

3. **High MAPQ = specificity, derived from the runner-up.** minimap2's MAPQ is driven by the gap
   between the best and second-best alignment score (the `s1` vs `s2` chaining scores). MAPQ ≈ 60
   means *no other reference in the panel explains these reads nearly as well* — the call is
   specific to this species, not borrowed from a relative. This is what separates a true 229E
   signal (MAPQ 60) from rhinovirus reads that spill ambiguously between A/B/C (low MAPQ, demoted).

4. **% identity is internally consistent with the platform.** ONT long reads carry ~5–10% basecall
   error, so a perfect strain match against a perfect reference tops out around ~90–97% observed
   identity. Coronaviruses sit exactly there (95–99%) → the circulating strain *matches* the
   reference. Rhinoviruses sit lower (70–78%); the excess gap beyond ONT error is real genotype
   divergence — yet full breadth + high depth still nail the *presence*. The identity number is not
   ignored; it is read as "right group, approximate subtype," which is the honest call.

5. **Long reads make chance matches negligible.** These are ~3 kb reads. A 3 kb read aligning across
   a multi-kb stretch of a small viral genome with consistent identity is astronomically unlikely by
   chance — a single such read is already strong evidence, and the High calls have thousands to tens
   of thousands of them. Long-read length is itself a confidence multiplier that short-read pipelines
   don't get for free.

6. **Depth implies the virus is a major nucleic-acid species in the pool.** Thousands-fold mean
   depth means the virus dominates the sequenced material, consistent with an active, high-titer
   infection in the contributing swabs — not a stray environmental or reagent read.

7. **Biological plausibility.** Rhinovirus and seasonal coronaviruses circulate year-round and are
   the expected leading causes of community respiratory infection. The detections match prior
   epidemiological expectation, which (while not a metric) is consistent with — rather than
   contradicting — the molecular evidence.

## Why the Medium / Low calls are lower (same lens, inverted)

- **Cross-mapping (caught by MAPQ).** `Rhinovirus-B` on Mar 16th 2026 has 576 reads but **MAPQ 2.8**
  → Low. Rhinovirus-C and -A dominate that pool; these reads align nearly as well to those relatives,
  so the species call is not specific. Low MAPQ correctly demotes apparent abundance.
- **Sparse traces.** Single-read hits with a sliver of breadth (Influenza-A, hMPV, enterovirus-D68,
  stray SARS-CoV-2) may be real low-titer presence or spillover/index hopping — too little evidence
  to call, so Low. They are reported, not discarded, for surveillance completeness.
- **Real but incomplete.** Medium calls (e.g. hCoV-229E on Jan 22nd 2026: 45 reads, 26% breadth,
  MAPQ 60) are specific and credible but cover too little genome to be High.

## Caveats

1. **Curated-panel limit (observed live):** Dec 5th 2025 (MBTA_Ha-P2) had 52 reads but **0
   assigned** — vertebrate-infecting viral reads outside our respiratory panel. A full viral RefSeq
   would catch off-panel viruses at the cost of a larger index.
2. **Partial assignment rate:** large pools (e.g. Mar 16th 2026: 109k / 300k reads assigned) leave a
   remainder that is off-panel or too divergent to map.
3. **Influenza coverage is per-segment** (segmented genome); none reached High here.
4. **Divergent rhinovirus identity** means subtype labels (A/B/C) are approximate; confident at the
   genus level.

## Files / reproducibility

- `build_panel.py` → fetches 34 RefSeq accessions into `panel.fasta` (+ `panel_map.tsv`)
- `analyze_pool.py` → maps reads, computes the table; `--all` or a list of pool URLs/paths
- `summary.tsv` → machine-readable version of every row above (40 rows × 10 pools)
- Environment: Python venv, single dependency `mappy` (minimap2 binding)
