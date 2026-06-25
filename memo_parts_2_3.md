# Part 2 — Respiratory viruses present, confidence, and genome coverage

Across 10 swab pools spanning Jun 2024 → Jun 2026 (five Boston sites):

**What is circulating.** Rhinovirus (A/B/C) is the most consistent agent — in 8/10 pools
and dominant in four, often at very high depth. Seasonal coronaviruses (229E, NL63, OC43,
HKU1) are the second theme, with hCoV-229E the single most abundant detection (~120k reads,
Feb 2026). SARS-CoV-2 recurs at low levels and was high-confidence once (Aug 2025). Influenza
A, hMPV, and enterovirus-D68 appear only as single-read traces (low confidence). Multiple
viruses co-occur per pool, as expected when each pool combines many swabs.

**High-confidence detections** (≥10 reads, ≥40% breadth, unambiguous mapping). The strongest:

| Virus | Reads | %id | Breadth | Mean depth |
|---|---:|---:|---:|---:|
| hCoV-229E (Feb 2026) | 119,795 | 97.1 | 96.8% | 13,153× |
| Rhinovirus-C (Mar 2026) | 79,945 | 69.7 | 91.5% | 38,729× |
| Rhinovirus-A (Apr 2026) | 43,713 | 72.1 | 99.6% | 16,966× |
| Rhinovirus-B (Jun 2026) | 19,955 | 78.1 | 96.4% | 9,021× |

15 detections reach high confidence overall (Rhinovirus A/B/C, hCoV-229E/NL63, SARS-CoV-2);
lower-confidence detections add hCoV-OC43/HKU1, Influenza-A, hMPV, and enterovirus-D68 at few
reads or partial breadth. Full per-pool tables in `summary.tsv`.

**Genome coverage.** High-titer pools yield near-complete genomes — hCoV-229E at 97–100%
breadth and 1,400–13,000× depth, rhinovirus at 90–100% breadth and up to ~39,000× depth
(consensus-/variant-calling quality). Most other detections are partial (single-digit to
~40% breadth, sub-1× depth). Identity splits by family: coronaviruses map at ~95–99% identity
(close to reference); rhinoviruses at ~70–78% — clearly rhinovirus by breadth/depth but a
divergent genotype, so the genus call is confident while the exact subtype is approximate.

# Part 3 — Viral proteins, RdRp, and structure prediction

**Proteins.** The Jun 2026 pool resolves into the **complete Rhinovirus-B proteome** — all 11
canonical picornavirus mature proteins (VP4-VP2-VP3-VP1 / 2A-2B-2C / 3A-3B-3C-3D), each
supported by thousands of reads (capsid/protease/helicase at 82–97% aa id). A secondary
Rhinovirus-A signal and trace Rhinovirus-C / enterovirus-D68 / coronavirus hits also appear.

**RdRp present? Yes.** The dominant RdRp is the **Rhinovirus-B 3D polymerase (1,393 reads,
78.1% id)**; Rhinovirus-A 3D (730 reads) and Rhinovirus-C 3D (3 reads) are also identified.

**Complete protein + structure.** From 20,629 mapped reads (~9,000× depth), the Rhinovirus-B
consensus translates to a **complete 2,178-aa polyprotein** (starts with Met, no internal
stops, exact reference length, 90.2% aa-identical to RefSeq — a genuine diverged strain). Its
complete **3C protease (182 aa)** folds with ESMFold at **mean pLDDT 91.1/100 (very high)**,
recovering the expected chymotrypsin-like two-β-barrel picornaviral 3C fold.

A multi-pool scan finds a much less-divergent strain — **hCoV-229E (pool 260404-SoS-NAS-P1)**
— yielding complete proteins at far higher identity to RefSeq: membrane 99.6%, 3CL-PRO 99.3%,
nsp12 99.1%, full replicase-1ab (6,758 aa) 98.5%, all at 100% coverage. **Key finding: higher
aa-identity does not mean a more confident fold** — the soluble single-domain Rhinovirus-B 3C
(86.3% id) folds at pLDDT 91.1, while high-identity hCoV-229E proteins fold lower (3CL-PRO 66.7,
membrane 54.8, nucleocapsid 43.0) because pLDDT reflects fold compactness/solubility, not
reference identity.
