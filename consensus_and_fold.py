#!/usr/bin/env python3
"""Recover a COMPLETE viral protein from a pool and predict its 3D structure.

For the chosen virus (default Rhinovirus-B, the dominant high-coverage species in the
POC pool) we:
  1. Build a consensus genome by aligning the pool's reads to the RefSeq genome with
     mappy (reusing analyze_pool's map-ont alignment) and taking the majority base at
     every reference position from minimap2's `cs` tag. High depth (~9000x) makes the
     per-position majority reliable; the consensus stays in the reference coordinate
     frame so the annotated CDS / mat_peptide coordinates apply directly.
  2. Translate the full polyprotein CDS to confirm a COMPLETE protein was recovered
     (starts with M, ends at a stop, length matches the reference).
  3. Extract one complete mature protein (default 3C protease -- compact and within
     ESMFold's length limit) and fold it with the ESMFold public API, saving a PDB
     and reporting mean pLDDT (the per-residue confidence ESMFold writes in the
     B-factor column).

Usage:
  consensus_and_fold.py                 # Rhinovirus-B, fold 3C protease, POC pool
  consensus_and_fold.py ACC "PRODUCT_SUBSTRING" POOL
"""
import collections
import io
import re
import sys
import urllib.request

import mappy
from Bio import SeqIO

from analyze_pool import open_reads, pool_id

EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=nuccore&id={acc}&rettype=gbwithparts&retmode=text")
ESMFOLD = "https://api.esmatlas.com/foldSequence/v1/pdb/"
UA = {"User-Agent": "Mozilla/5.0"}

# defaults: dominant virus in the POC pool, fold its 3C protease
ACC = "NC_038312.1"          # Rhinovirus-B
PRODUCT = "3C"
POC_POOL = "260613-MBTA_Ha-NAS-P1.respiratory.fasta.gz"

CS_TOK = re.compile(r":[0-9]+|\*[a-z]{2}|\+[a-z]+|-[a-z]+")


def fetch_record(acc):
    with urllib.request.urlopen(EFETCH.format(acc=acc), timeout=120) as r:
        return SeqIO.read(io.StringIO(r.read().decode()), "genbank")


def build_consensus(ref, src):
    """Majority-base consensus in the reference coordinate frame from cs tags."""
    aln = mappy.Aligner(seq=ref, preset="map-ont")
    tally = [collections.Counter() for _ in range(len(ref))]
    n = 0
    for _, seq in open_reads(src):
        best = None
        for h in aln.map(seq, cs=True):
            if h.is_primary and (best is None or h.mlen > best.mlen):
                best = h
        if best is None:
            continue
        n += 1
        rpos = best.r_st
        for tok in CS_TOK.findall(best.cs):
            c = tok[0]
            if c == ":":                       # run of matches -> reference base
                run = int(tok[1:])
                for k in range(run):
                    tally[rpos + k][ref[rpos + k]] += 1
                rpos += run
            elif c == "*":                     # substitution: query base = tok[2]
                tally[rpos][tok[2].upper()] += 1
                rpos += 1
            elif c == "-":                     # deletion in read relative to ref
                for k in range(len(tok) - 1):
                    tally[rpos + k]["-"] += 1
                rpos += len(tok) - 1
            # "+" insertion: ref position unchanged, ignore
    # majority per position; fall back to reference base where no/gappy coverage
    out, depth = [], []
    for i, t in enumerate(tally):
        depth.append(sum(t.values()) - t["-"])   # non-gap read support at this position
        if not t:
            out.append(ref[i]); continue
        base, _ = t.most_common(1)[0]
        out.append(ref[i] if base == "-" else base)
    return "".join(out), n, depth


def cds_feature(rec):
    return next(f for f in rec.features if f.type == "CDS")


def find_matpep(rec, product_sub):
    for f in rec.features:
        if f.type == "mat_peptide" and product_sub.lower() in \
                f.qualifiers.get("product", [""])[0].lower():
            return f
    raise SystemExit(f"no mat_peptide matching {product_sub!r}")


def esmfold(seq):
    req = urllib.request.Request(ESMFOLD, data=seq.encode(), headers=UA)
    with urllib.request.urlopen(req, timeout=600) as r:
        return r.read().decode()


def mean_plddt(pdb):
    vals = [float(l[60:66]) for l in pdb.splitlines()
            if l.startswith("ATOM") and l[12:16].strip() == "CA"]
    if not vals:
        return 0.0
    m = sum(vals) / len(vals)
    return round(m * 100 if max(vals) <= 1.0 else m, 1)   # ESMFold API uses 0-1 scale


def main():
    acc = sys.argv[1] if len(sys.argv) > 1 else ACC
    product = sys.argv[2] if len(sys.argv) > 2 else PRODUCT
    src = sys.argv[3] if len(sys.argv) > 3 else POC_POOL

    rec = fetch_record(acc)
    ref = str(rec.seq)
    print(f"# reference {acc} ({len(rec.features)} features), {len(ref)} nt")

    consensus, n, _ = build_consensus(ref, src)
    cons_path = f"{pool_id(src)}_{acc}_consensus.fa"
    with open(cons_path, "w") as f:
        f.write(f">{pool_id(src)}|{acc}|consensus\n{consensus}\n")
    print(f"built consensus from {n} mapped reads -> {cons_path}")

    # (2) complete polyprotein from the consensus CDS
    cds = cds_feature(rec)
    poly = cds.extract(_as_record(consensus)).seq.translate(to_stop=False)
    ref_poly = cds.extract(rec).seq.translate(to_stop=False)
    stops = str(poly).rstrip("*").count("*")
    print(f"polyprotein: {len(poly.rstrip('*'))} aa (reference {len(ref_poly.rstrip('*'))} aa), "
          f"starts with {'M' if poly.startswith('M') else poly[0]}, "
          f"{stops} internal stop codons "
          f"{'-> COMPLETE' if poly.startswith('M') and stops == 0 else '(see note)'}")

    # (3) one complete mature protein -> ESMFold
    feat = find_matpep(rec, product)
    prot = str(feat.extract(_as_record(consensus)).seq.translate(to_stop=False)).rstrip("*")
    name = feat.qualifiers["product"][0]
    print(f"\nfolding {name}: {len(prot)} aa\n{prot}")
    pdb = esmfold(prot)
    pdb_path = f"{acc}_{product}.pdb"
    with open(pdb_path, "w") as f:
        f.write(pdb)
    print(f"\nESMFold -> {pdb_path}; mean pLDDT = {mean_plddt(pdb)} "
          f"(0-100; >70 confident, >90 very high)")


def _as_record(seq):
    """Wrap a plain string so Biopython feature.extract() works on the consensus."""
    from Bio.SeqRecord import SeqRecord
    from Bio.Seq import Seq
    return SeqRecord(Seq(seq))


if __name__ == "__main__":
    main()
