#!/usr/bin/env python3
"""Scan several pools for COMPLETE viral proteins, ranked by amino-acid identity to
the RefSeq protein -- i.e. find the cleanest, least-divergent complete protein to fold.

For each (pool, reference) candidate we build a per-pool consensus (reusing
consensus_and_fold.build_consensus -- one pool in, no mixing) and evaluate every CDS /
mat_peptide:
  cover%   - fraction of the protein's reference positions with read support
  aa_id%   - amino-acid identity of the consensus protein to the RefSeq protein
  complete - cover% == 100, no internal stop codons (and starts with Met for a CDS)
A protein is a good structure target when it is complete, high aa_id, and short enough
for the ESMFold API (<= ~400 aa).

Candidates are taken from summary.tsv (High-confidence, high-breadth species) mapped to
their panel accession; edit CANDIDATES to scan a different set.

Usage:
  scan_complete_proteins.py            # scan the built-in candidate list -> complete_proteins.tsv
"""
import collections
import sys

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from analyze_pool import BASE
from consensus_and_fold import build_consensus, fetch_record

# (pool, accession, species) -- High-confidence, high-breadth hits from summary.tsv,
# chosen to span multiple pools/viruses and find higher aa-identity than Rhinovirus-B.
CANDIDATES = [
    ("260404-SoS-NAS-P1",       "NC_002645.1", "hCoV-229E"),     # 97% nt id, 100% breadth
    ("260509-Other_fs-NAS-P3",  "NC_038311.1", "Rhinovirus-A"),  # 92% breadth
    ("260613-MBTA_Ha-NAS-P1",   "NC_038312.1", "Rhinovirus-B"),  # original POC baseline
]
OUT = "complete_proteins.tsv"
MAX_FOLD_AA = 400          # ESMFold public API length ceiling


def aa_of(seq_str, feat):
    return str(feat.extract(SeqRecord(Seq(seq_str))).seq.translate(to_stop=False)).rstrip("*")


def evaluate(pool, acc, species, rows):
    src = BASE + f"{pool}.respiratory.fasta.gz"
    rec = fetch_record(acc)
    ref = str(rec.seq)
    consensus, n, depth = build_consensus(ref, src)
    print(f"# {pool} / {species} ({acc}): {n} reads mapped")
    for feat in rec.features:
        if feat.type not in ("CDS", "mat_peptide"):
            continue
        product = feat.qualifiers.get("product", ["unknown"])[0]
        span = list(feat.location)                       # reference nt positions used
        cover = sum(depth[p] > 0 for p in span) / len(span) * 100
        caa, raa = aa_of(consensus, feat), aa_of(ref, feat)
        if not raa:
            continue
        ident = sum(a == b for a, b in zip(caa, raa)) / len(raa) * 100
        stops = caa.count("*")
        complete = cover >= 99.5 and stops == 0 and (feat.type != "CDS" or caa[:1] == "M")
        rows.append({
            "pool": pool, "species": species, "type": feat.type, "product": product,
            "aa_len": len(raa), "cover_pct": round(cover, 1),
            "aa_id_pct": round(ident, 1), "stops": stops,
            "complete": complete, "foldable": complete and len(raa) <= MAX_FOLD_AA,
        })


def main():
    rows = []
    for pool, acc, sp in CANDIDATES:
        try:
            evaluate(pool, acc, sp, rows)
        except Exception as e:
            print(f"  !! {pool}/{acc} failed: {e}")

    cols = ["pool", "species", "type", "product", "aa_len",
            "cover_pct", "aa_id_pct", "stops", "complete", "foldable"]
    with open(OUT, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")

    foldable = sorted([r for r in rows if r["foldable"]],
                      key=lambda r: r["aa_id_pct"], reverse=True)
    print(f"\nWrote {OUT} ({len(rows)} proteins). "
          f"Top complete + foldable (<= {MAX_FOLD_AA} aa) by aa identity:")
    hdr = ["pool", "species", "product", "aa_len", "cover_pct", "aa_id_pct"]
    print("\t".join(hdr))
    for r in foldable[:12]:
        print("\t".join(str(r[c]) for c in hdr))


if __name__ == "__main__":
    main()
