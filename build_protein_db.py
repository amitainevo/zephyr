#!/usr/bin/env python3
"""Build a labelled viral PROTEIN database from the same panel used for nucleotide
classification, for DIAMOND blastx annotation of reads.

For each accession in build_panel.PANEL we fetch the GenBank record (with features)
from NCBI and extract every CDS and mat_peptide translation. Mature peptides matter
because they split a viral polyprotein into its individual proteins -- so the RNA-
dependent RNA polymerase (RdRp) appears as its own labelled entry (picornavirus 3D,
coronavirus nsp12) instead of being buried inside a single "polyprotein" CDS.

Output:
  viral_proteins.faa            FASTA, one entry per CDS/mat_peptide
                                header: >{acc}_{ftype}{i} {species} | {product}
  viral_proteins.dmnd           DIAMOND database (via `diamond makedb`)

The {product} text is what we later grep for RdRp; the {species} comes from the same
panel_map labels so protein calls line up with the nucleotide summary.
"""
import subprocess
import time
import urllib.request

from Bio import SeqIO

from build_panel import PANEL

EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=nuccore&id={acc}&rettype=gbwithparts&retmode=text")
FAA = "viral_proteins.faa"
DB = "viral_proteins"
# feature types that carry a protein product worth annotating
WANT = ("CDS", "mat_peptide")
# Precursor polyprotein CDS that are fully covered by their own mat_peptides. When a
# record annotates mature peptides we drop these precursors so reads map to the
# individual mature proteins (e.g. picornavirus 3D RdRp) instead of one giant
# "polyprotein" entry that would otherwise swallow every hit.
import re
PRECURSOR_RE = re.compile(r"polyprotein|replicase polyprotein|orf1a", re.I)


def fetch_gb(acc):
    with urllib.request.urlopen(EFETCH.format(acc=acc), timeout=120) as r:
        import io
        return SeqIO.read(io.StringIO(r.read().decode()), "genbank")


def translation_of(feature, record):
    """Return the amino-acid string for a CDS/mat_peptide feature."""
    aa = feature.qualifiers.get("translation", [None])[0]
    if aa:
        return aa.rstrip("*")
    # mat_peptides usually lack /translation -> translate the spliced nucleotide span
    nt = feature.extract(record).seq
    return str(nt.translate(to_stop=False)).rstrip("*")


def main():
    records, n_prot, rdrp = [], 0, 0
    for acc, sp in PANEL.items():
        try:
            rec = fetch_gb(acc)
        except Exception as e:
            print(f"  !! failed {acc}: {e}")
            time.sleep(0.4)
            continue
        has_matpep = any(f.type == "mat_peptide" for f in rec.features)
        i = 0
        for feat in rec.features:
            if feat.type not in WANT:
                continue
            product = feat.qualifiers.get("product", ["unknown"])[0]
            if feat.type == "CDS" and has_matpep and PRECURSOR_RE.search(product):
                continue                       # drop precursor; mat_peptides cover it
            try:
                aa = translation_of(feat, rec)
            except Exception:
                continue
            if len(aa) < 20:        # skip tiny/degenerate peptides
                continue
            i += 1
            n_prot += 1
            if any(k in product.lower() for k in
                   ("rna-directed rna pol", "rna-dependent rna pol", "rdrp")):
                rdrp += 1
            records.append(f">{acc}_{feat.type[:3]}{i} {sp} | {product}\n{aa}")
        print(f"  {acc:>14}  {sp:<22} {i} proteins")
        time.sleep(0.4)            # be polite to NCBI

    with open(FAA, "w") as f:
        f.write("\n".join(records) + "\n")
    print(f"\nWrote {FAA}: {n_prot} proteins; "
          f"{rdrp} explicitly labelled RNA-dependent RNA polymerase (RdRp)")

    subprocess.run(["diamond", "makedb", "--in", FAA, "-d", DB], check=True)
    print(f"Built DIAMOND db {DB}.dmnd")


if __name__ == "__main__":
    main()
