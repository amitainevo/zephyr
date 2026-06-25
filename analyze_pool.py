#!/usr/bin/env python3
"""Classify Zephyr respiratory-virus reads and measure genome coverage.

Maps ONT long reads (gzipped FASTA) against the curated panel.fasta with
minimap2 (via the mappy binding). For each read we keep the single best primary
hit (highest matching-base count). Per panel species we then report:
  reads      - number of reads assigned
  mean_pid   - mean alignment %identity (matching bases / block length)
  breadth%   - fraction of the reference genome covered by >=1 read
  mean_depth - average per-base depth over the reference
  mean_mapq  - mean minimap2 mapping quality (0-60; 60 = uniquely mapped,
               low = read also matches other references -> ambiguous)
  confidence - High/Medium/Low call combining the signals above (see below)

Confidence rule (transparent, beginner-readable):
  - is the virus really present?  -> read count + breadth of genome covered
  - is the assignment unambiguous? -> mean_mapq (minimap2's own confidence)
  HIGH   : reads >= 10  AND breadth >= 40%  AND mean_mapq >= 10
  MEDIUM : reads >= 5   AND breadth >= 10%   (some real signal, but partial)
  LOW    : otherwise (few reads / sliver of genome / ambiguous mapping)
Low mean_pid does NOT lower the call by itself: a divergent strain can still be
a confident hit (high breadth+reads), it just means the species label is
approximate (the exact subtype differs from the reference genome).

Usage:
  analyze_pool.py POOL_URL_OR_PATH [POOL_URL_OR_PATH ...]   # -> summary.tsv
  analyze_pool.py --all                                     # all pools from page
"""
import collections
import gzip
import os
import re
import sys
import tempfile
import urllib.request

import mappy

PANEL_FASTA = "panel.fasta"
PANEL_MAP = "panel_map.tsv"
BASE = "https://data.securebio.org/zephyr/respiratory-reads/"
INDEX_URL = "https://data.securebio.org/zephyr/"
UA = {"User-Agent": "Mozilla/5.0"}


def load_map():
    m = {}
    with open(PANEL_MAP) as f:
        for line in f:
            acc, sp = line.rstrip("\n").split("\t")
            m[acc] = sp
    return m


def union_len(intervals):
    """Total length covered by a set of [start,end) intervals (merged)."""
    cov = 0
    cur_s = cur_e = None
    for s, e in sorted(intervals):
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                cov += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        cov += cur_e - cur_s
    return cov


def open_reads(src):
    """Yield (name, seq) from a local path or URL to a gzipped FASTA."""
    if src.startswith("http"):
        tmp = tempfile.NamedTemporaryFile(suffix=".fasta.gz", delete=False)
        req = urllib.request.Request(src, headers=UA)
        with urllib.request.urlopen(req, timeout=300) as r:
            tmp.write(r.read())
        tmp.close()
        path, cleanup = tmp.name, True
    else:
        path, cleanup = src, False
    try:
        with gzip.open(path, "rt") as fh:
            name, chunks = None, []
            for line in fh:
                if line.startswith(">"):
                    if name is not None:
                        yield name, "".join(chunks)
                    name, chunks = line[1:].split()[0], []
                else:
                    chunks.append(line.strip())
            if name is not None:
                yield name, "".join(chunks)
    finally:
        if cleanup:
            os.unlink(path)


def analyze(aligner, ref_len, acc2sp, pool_id, src):
    reads = collections.Counter()      # acc -> #reads
    idsum = collections.defaultdict(float)
    mapqsum = collections.defaultdict(float)
    ivals = collections.defaultdict(list)
    total = 0
    for _, seq in open_reads(src):
        total += 1
        best = None
        for h in aligner.map(seq):
            if h.is_primary and (best is None or h.mlen > best.mlen):
                best = h
        if best is not None:
            reads[best.ctg] += 1
            idsum[best.ctg] += 100.0 * best.mlen / best.blen
            mapqsum[best.ctg] += best.mapq
            ivals[best.ctg].append((best.r_st, best.r_en))

    # aggregate per-accession stats into per-species rows
    sp_reads = collections.Counter()
    sp_idsum = collections.defaultdict(float)
    sp_mapqsum = collections.defaultdict(float)
    sp_cov = collections.defaultdict(int)     # union-covered bases
    sp_aln = collections.defaultdict(int)     # summed aligned bases (for depth)
    sp_len = collections.defaultdict(int)     # total reference length
    seen_len = set()
    for acc in reads:
        sp = acc2sp[acc]
        sp_reads[sp] += reads[acc]
        sp_idsum[sp] += idsum[acc]
        sp_mapqsum[sp] += mapqsum[acc]
        sp_cov[sp] += union_len(ivals[acc])
        sp_aln[sp] += sum(e - s for s, e in ivals[acc])
    # reference length per species = sum of its accessions' lengths (covered ones)
    for acc, L in ref_len.items():
        sp = acc2sp.get(acc)
        if sp in sp_reads and acc not in seen_len:
            sp_len[sp] += L
            seen_len.add(acc)

    rows = []
    for sp in sp_reads:
        n = sp_reads[sp]
        L = sp_len[sp] or 1
        breadth = 100.0 * sp_cov[sp] / L
        mapq = sp_mapqsum[sp] / n
        rows.append({
            "pool": pool_id,
            "species": sp,
            "reads": n,
            "mean_pid": round(sp_idsum[sp] / n, 1),
            "breadth_pct": round(breadth, 1),
            "mean_depth": round(sp_aln[sp] / L, 2),
            "mean_mapq": round(mapq, 1),
            "confidence": confidence(n, breadth, mapq),
        })
    rows.sort(key=lambda r: r["reads"], reverse=True)
    return rows, total


def confidence(reads, breadth_pct, mean_mapq):
    """Combine abundance (reads), genome completeness (breadth) and assignment
    uniqueness (minimap2 MAPQ) into a single High/Medium/Low call."""
    if reads >= 10 and breadth_pct >= 40 and mean_mapq >= 10:
        return "High"
    if reads >= 5 and breadth_pct >= 10:
        return "Medium"
    return "Low"


def list_pools():
    req = urllib.request.Request(INDEX_URL, headers=UA)
    with urllib.request.urlopen(req, timeout=120) as r:
        html = r.read().decode("utf-8", "replace")
    hrefs = re.findall(r'href="(respiratory-reads/[^"]+\.respiratory\.fasta\.gz)"', html)
    return [INDEX_URL + h for h in dict.fromkeys(hrefs)]


def pool_id(src):
    base = os.path.basename(src)
    return base.replace(".respiratory.fasta.gz", "")


def main():
    args = sys.argv[1:]
    if not args:
        print(__doc__)
        sys.exit(1)
    sources = list_pools() if args == ["--all"] else args

    acc2sp = load_map()
    aligner = mappy.Aligner(PANEL_FASTA, preset="map-ont")
    if not aligner:
        sys.exit("failed to load/index panel.fasta")
    ref_len = {name: len(aligner.seq(name)) for name in aligner.seq_names}

    cols = ["pool", "species", "reads", "mean_pid", "breadth_pct",
            "mean_depth", "mean_mapq", "confidence"]
    all_rows = []
    for src in sources:
        pid = pool_id(src)
        rows, total = analyze(aligner, ref_len, acc2sp, pid, src)
        assigned = sum(r["reads"] for r in rows)
        print(f"\n# {pid}  ({total} reads, {assigned} assigned to panel)")
        print("\t".join(cols))
        for r in rows:
            print("\t".join(str(r[c]) for c in cols))
        all_rows.extend(rows)

    with open("summary.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in all_rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"\nWrote summary.tsv ({len(all_rows)} rows across {len(sources)} pools)")


if __name__ == "__main__":
    main()
