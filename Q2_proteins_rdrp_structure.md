# Zephyr respiratory-virus surveillance — Q2: viral proteins, RdRp & structure

**Question.** Identify and annotate viral protein sequences. Are any RdRp sequences
present? Can you identify a complete protein and predict its structure?

## Viral proteins identified & annotated

`diamond blastx -F 15 --range-culling --top 10` (frameshift-aware for ONT indel error;
range-culling so a long read spanning several genes reports a hit per region) against a
labelled viral-protein DB built from the 18-virus panel's CDS + mature peptides.

```
python annotate_proteins.py        # -> protein_summary.tsv
```

The pool's reads resolve into the **full Rhinovirus-B proteome**, mature protein by
mature protein (top rows of `protein_summary.tsv`):

| species | product | reads | mean %id |
|---|---|---:|---:|
| Rhinovirus-B | 1D (VP1) capsid | 19,700 | 84.4 |
| Rhinovirus-B | 2A protease | 17,027 | 89.3 |
| Rhinovirus-B | 2C helicase | 16,468 | 89.6 |
| Rhinovirus-B | 2B | 16,292 | 96.8 |
| Rhinovirus-B | 1C (VP3) capsid | 16,045 | 87.2 |
| Rhinovirus-B | 1B (VP2) capsid | 12,561 | 87.1 |
| Rhinovirus-B | 3A | 9,641 | 88.0 |
| Rhinovirus-B | 1A (VP4) capsid | 8,056 | 95.2 |
| Rhinovirus-B | 3C protease | 7,862 | 83.8 |
| Rhinovirus-B | 3B (VPg) | 7,091 | 82.0 |
| **Rhinovirus-B** | **3D (polymerase) = RdRp** | **1,393** | **78.1** |

All 11 canonical picornavirus mature proteins (VP4-VP2-VP3-VP1 / 2A-2B-2C / 3A-3B-3C-3D)
are detected. A secondary, lower-identity Rhinovirus-A signal (~1k reads/protein, 64–94%
id) and trace Rhinovirus-C / Enterovirus-D68 / coronavirus hits are also present
(co-detection / nearest-reference assignment of divergent reads). This agrees with the
nucleotide `summary.tsv` (Q1), which calls Rhinovirus-B at High confidence (96% breadth).

## Are any RdRp sequences present?

**Yes.** DIAMOND identifies the RNA-dependent RNA polymerase directly by product label:

```
RdRp present: YES -- Rhinovirus-B 3D (polymerase) (1393 reads, 78.1% id);
                     Rhinovirus-A 3D (730 reads, 65.7% id);
                     Rhinovirus-C 3D (3 reads, 61.7% id)
```

The dominant RdRp is the **Rhinovirus-B `3D` polymerase**, supported by **1,393 reads**.
(`3D` is the picornaviral RdRp; the RdRp classifier matches the catalytic-polymerase
products across families — `3D`, `nsp12`, `L`, `PB1` — and excludes adenovirus DNA
polymerase. The mature-peptide DB is what makes RdRp a distinct, labelled entry rather
than buried inside a "polyprotein".)

## A complete protein and its predicted structure

```
python consensus_and_fold.py       # -> <pool>_<acc>_consensus.fa, NC_038312.1_3C.pdb
```

1. **Consensus** of Rhinovirus-B from **20,629 mapped reads** (majority base per
   reference position via minimap2 `cs` tags; ~9000x depth makes this reliable).
2. **Complete protein recovered:** the consensus translates to a **2,178-aa polyprotein,
   starts with Met, has 0 internal stop codons, and matches the reference length exactly**
   — a complete CDS. It is **90.2% aa-identical** to the RefSeq, i.e. a genuine diverged
   circulating strain, not the reference sequence echoed back.
3. **Structure prediction (ESMFold):** the complete **3C protease (182 aa, 86.3% aa id to
   ref)** was folded via the ESMFold public API → `NC_038312.1_3C.pdb`.
   **Mean pLDDT = 91.1 / 100 (very high confidence).** The fold is the expected
   chymotrypsin-like two-β-barrel picornaviral 3C protease.

> The complete **3D RdRp (460 aa, 89.1% aa id)** is also recovered in the consensus, but
> exceeds ESMFold's ~400-residue API limit, so the compact 3C protease was folded instead.
> View the PDB in Mol\*/PyMOL, colouring by B-factor = pLDDT.

Each consensus is built from a **single pool** (`build_consensus(ref, src)` reads one pool;
no reads are pooled across samples).

### Scanning more pools for higher-identity complete proteins

`scan_complete_proteins.py` extends the above across several pools/viruses: per (pool,
reference) it builds a per-pool consensus and scores every protein for coverage,
amino-acid identity to the RefSeq, and completeness (→ `complete_proteins.tsv`).

```
python scan_complete_proteins.py        # -> complete_proteins.tsv
```

A much **less-divergent strain** turns up — **hCoV-229E in pool `260404-SoS-NAS-P1`**
(15.9k reads, 100% breadth) — whose proteins are recovered complete at far higher aa
identity than Rhinovirus-B:

| pool | virus | protein | aa | cover% | aa_id% |
|---|---|---|---:|---:|---:|
| 260404-SoS-NAS-P1 | hCoV-229E | membrane (M) | 225 | 100 | **99.6** |
| 260404-SoS-NAS-P1 | hCoV-229E | 3CL-PRO (Mpro) | 302 | 100 | **99.3** |
| 260404-SoS-NAS-P1 | hCoV-229E | nsp12 (RdRp fragment) | 348 | 100 | 99.1 |
| 260404-SoS-NAS-P1 | hCoV-229E | envelope (E) | 77 | 100 | 98.7 |
| 260404-SoS-NAS-P1 | hCoV-229E | nucleocapsid (N) | 389 | 100 | 97.7 |
| 260404-SoS-NAS-P1 | hCoV-229E | replicase 1ab (full) | 6758 | 100 | 98.5 |
| 260613-MBTA_Ha-NAS-P1 | Rhinovirus-B | 3C protease | 182 | 100 | 86.3 |

**Key finding: higher aa-identity-to-RefSeq does *not* mean a more confident fold.**
Folding the high-identity hCoV-229E candidates gives lower ESMFold confidence than the
divergent rhinovirus 3C, because pLDDT depends on the protein being a compact, soluble,
single-domain fold — not on identity to a chosen reference:

| structure | aa_id% | mean pLDDT |
|---|---:|---:|
| Rhinovirus-B 3C protease (`NC_038312.1_3C.pdb`) | 86.3 | **91.1** (very high) |
| hCoV-229E 3CL-PRO/Mpro (`NC_002645.1_3CLpro.pdb`) | 99.3 | 66.7 |
| hCoV-229E membrane (`NC_002645.1_membrane.pdb`) | 99.6 | 54.8 (transmembrane) |
| hCoV-229E nucleocapsid | 97.7 | 43.0 (disordered linker) |

So the multi-pool scan delivers the **highest-aa-match complete protein** (hCoV-229E
membrane, 99.6%, 100% coverage), while the **most confident structure model** remains the
soluble single-domain Rhinovirus-B 3C protease (pLDDT 91.1). The 229E nsp peptides are
*putative* cleavage products in this old RefSeq and the structural M/E proteins are
membrane-embedded, which is why their single-sequence folds are less confident.

---

## Outputs
- `viral_proteins.faa` + `viral_proteins.dmnd` — labelled protein DB (336 proteins).
- `protein_summary.tsv` — per-protein read annotation (incl. RdRp flag), `pool` column.
- `complete_proteins.tsv` — complete proteins across pools, ranked by aa identity.
- `*_consensus.fa` — per-pool/reference consensus genomes (e.g. Rhinovirus-B complete
  2,178-aa polyprotein; hCoV-229E complete 6,758-aa replicase 1ab).
- `NC_038312.1_3C.pdb` (3C protease, pLDDT 91.1), `NC_002645.1_3CLpro.pdb`,
  `NC_002645.1_membrane.pdb` — predicted structures.

Scripts: `build_protein_db.py`, `annotate_proteins.py`, `consensus_and_fold.py`,
`scan_complete_proteins.py`. All default to pool `260613-MBTA_Ha-NAS-P1` and accept
explicit pools / `--all` (reusing `list_pools()`) to scale to every Zephyr pool;
`consensus_and_fold.py ACC PRODUCT POOL` folds any protein of any detected virus.

## Notes / limitations
- DB covers only the 18-virus panel; off-panel viruses get the nearest-reference label
  (a full RefSeq-viral-protein DB would broaden coverage).
- Consensus fills no-/gappy-coverage positions with the reference base to preserve frame;
  true sample indels in low-coverage regions are not represented.
- Structure is a single-sequence ESMFold prediction (fast, no MSA); ColabFold/AlphaFold2
  would give higher-fidelity models if needed.
