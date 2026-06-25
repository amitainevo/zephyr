#!/usr/bin/env python3
"""Build a curated respiratory-virus reference panel (panel.fasta) from NCBI RefSeq.

Fetches each accession's FASTA via NCBI E-utilities and concatenates them. The
accession -> species map is written to panel_map.tsv so the analysis step can
group references (e.g. the 8 influenza segments) into a single species label.
"""
import time
import urllib.request

EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=nuccore&id={acc}&rettype=fasta&retmode=text")

# accession -> human-readable species label
PANEL = {
    # --- non-segmented, one genome each ---
    "NC_045512.2": "SARS-CoV-2",
    "NC_038235.1": "RSV-A",
    "NC_001781.1": "RSV-B",
    "NC_039199.1": "Human metapneumovirus",
    "NC_003461.1": "Parainfluenza-1",
    "NC_003443.1": "Parainfluenza-2",
    "NC_001796.2": "Parainfluenza-3",
    "NC_021928.1": "Parainfluenza-4",
    "NC_002645.1": "hCoV-229E",
    "NC_006213.1": "hCoV-OC43",
    "NC_005831.2": "hCoV-NL63",
    "NC_006577.2": "hCoV-HKU1",
    "NC_038311.1": "Rhinovirus-A",
    "NC_038312.1": "Rhinovirus-B",
    "NC_009996.1": "Rhinovirus-C",
    "NC_038308.1": "Enterovirus-D68",
    "NC_011203.1": "Adenovirus-B",
    "NC_001405.1": "Adenovirus-C",
    # --- Influenza A (PR8) 8 segments -> all labelled "Influenza-A" ---
    "NC_007373.1": "Influenza-A", "NC_007372.1": "Influenza-A",
    "NC_007371.1": "Influenza-A", "NC_007366.1": "Influenza-A",
    "NC_007369.1": "Influenza-A", "NC_007368.1": "Influenza-A",
    "NC_007367.1": "Influenza-A", "NC_007370.1": "Influenza-A",
    # --- Influenza B 8 segments -> all labelled "Influenza-B" ---
    "NC_002204.1": "Influenza-B", "NC_002205.1": "Influenza-B",
    "NC_002206.1": "Influenza-B", "NC_002207.1": "Influenza-B",
    "NC_002208.1": "Influenza-B", "NC_002209.1": "Influenza-B",
    "NC_002210.1": "Influenza-B", "NC_002211.1": "Influenza-B",
}


def fetch(acc):
    with urllib.request.urlopen(EFETCH.format(acc=acc), timeout=60) as r:
        return r.read().decode()


def main():
    records, ok = [], 0
    for acc, sp in PANEL.items():
        try:
            fa = fetch(acc)
            if fa.startswith(">"):
                records.append(fa.strip())
                ok += 1
                print(f"  fetched {acc:>14}  {sp}")
            else:
                print(f"  !! unexpected response for {acc}")
        except Exception as e:
            print(f"  !! failed {acc}: {e}")
        time.sleep(0.4)  # be polite to NCBI

    with open("panel.fasta", "w") as f:
        f.write("\n".join(records) + "\n")
    with open("panel_map.tsv", "w") as f:
        for acc, sp in PANEL.items():
            f.write(f"{acc}\t{sp}\n")
    print(f"\nWrote panel.fasta ({ok}/{len(PANEL)} accessions) and panel_map.tsv")


if __name__ == "__main__":
    main()
