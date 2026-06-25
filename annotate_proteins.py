#!/usr/bin/env python3
"""Annotate the viral PROTEIN content of a Zephyr pool and flag RdRp.

Runs DIAMOND blastx (translated search) of the pool's reads against the labelled
viral_proteins database built by build_protein_db.py. We use frameshift-aware mode
(-F 15) because ONT long reads carry indel errors that shift reading frames, and
range-culling (--range-culling -k 1 --top 10) so a single long read that spans
several genes reports a separate best hit per region -- e.g. one rhinovirus read
covering both the 3C protease and the 3D polymerase contributes a hit to each.

Per (species, product) we report how many reads carry that protein and the mean
%identity, then explicitly answer whether an RNA-dependent RNA polymerase (RdRp) is
present. Output: protein_summary.tsv (one row per protein, `pool` column included so
it scales to many pools just by appending rows).

Usage:
  annotate_proteins.py [POOL_URL_OR_PATH ...]   # default: the POC pool below
  annotate_proteins.py --all                    # every pool on the Zephyr page
"""
import collections
import os
import re
import subprocess
import sys
import tempfile

from analyze_pool import open_reads, pool_id, list_pools

DB = "viral_proteins"
OUT = "protein_summary.tsv"
POC_POOL = "260613-MBTA_Ha-NAS-P1.respiratory.fasta.gz"

# An RdRp is the RNA virus replicase. Match the catalytic-polymerase product names
# used across the panel, but EXCLUDE adenovirus "DNA polymerase" (a DNA virus).
RDRP_RE = re.compile(
    r"rna-(?:directed|dependent) rna pol|rdrp|\b3d\b|polymerase pb1|"
    r"\bl polymerase|polymerase protein|large structural protein", re.I)


def is_rdrp(product):
    return bool(RDRP_RE.search(product)) and "dna pol" not in product.lower()


def run_diamond(reads_fa, out_tsv):
    cmd = ["diamond", "blastx", "-q", reads_fa, "-d", DB,
           "-F", "15", "--range-culling", "--top", "10",
           "-f", "6", "qseqid", "sseqid", "pident", "length", "stitle",
           "-o", out_tsv, "--quiet"]
    subprocess.run(cmd, check=True)


def annotate(pid, src):
    """Return rows [{pool,species,product,reads,hits,mean_pid,is_rdrp}] for one pool."""
    with tempfile.NamedTemporaryFile("w", suffix=".fasta", delete=False) as fa:
        for name, seq in open_reads(src):
            fa.write(f">{name}\n{seq}\n")
        reads_fa = fa.name
    hits_tsv = reads_fa + ".hits"
    try:
        run_diamond(reads_fa, hits_tsv)
        hits = collections.Counter()                 # (sp,prod) -> #HSPs
        pid_sum = collections.defaultdict(float)
        reads = collections.defaultdict(set)         # (sp,prod) -> {read ids}
        with open(hits_tsv) as fh:
            for line in fh:
                qid, sid, pident, length, stitle = line.rstrip("\n").split("\t")
                # stitle = "{acc}_{ftype}{i} {species} | {product}"
                _, rest = stitle.split(" ", 1)
                species, product = rest.split(" | ", 1)
                key = (species, product)
                hits[key] += 1
                pid_sum[key] += float(pident)
                reads[key].add(qid)
    finally:
        os.unlink(reads_fa)
        if os.path.exists(hits_tsv):
            os.unlink(hits_tsv)

    rows = []
    for key, h in hits.items():
        species, product = key
        rows.append({
            "pool": pid, "species": species, "product": product,
            "reads": len(reads[key]), "hits": h,
            "mean_pid": round(pid_sum[key] / h, 1),
            "is_rdrp": is_rdrp(product),
        })
    rows.sort(key=lambda r: r["reads"], reverse=True)
    return rows


def main():
    args = sys.argv[1:]
    if args == ["--all"]:
        sources = list_pools()
    elif args:
        sources = args
    else:
        sources = [POC_POOL]

    cols = ["pool", "species", "product", "reads", "hits", "mean_pid", "is_rdrp"]
    all_rows = []
    for src in sources:
        pid = pool_id(src)
        rows = annotate(pid, src)
        all_rows.extend(rows)
        print(f"\n# {pid}: {sum(r['reads'] for r in rows)} read-protein assignments, "
              f"{len(rows)} distinct proteins")
        print("\t".join(cols))
        for r in rows:
            print("\t".join(str(r[c]) for c in cols))

        rdrp = [r for r in rows if r["is_rdrp"]]
        if rdrp:
            print(f"\nRdRp present: YES -- "
                  + "; ".join(f"{r['species']} {r['product']} ({r['reads']} reads, "
                              f"{r['mean_pid']}% id)" for r in rdrp))
        else:
            print("\nRdRp present: NO")

    with open(OUT, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in all_rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"\nWrote {OUT} ({len(all_rows)} rows across {len(sources)} pool(s))")


if __name__ == "__main__":
    main()
