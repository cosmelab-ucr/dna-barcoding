#!/usr/bin/env python3
"""Fetch the two saved NCBI BLAST answers the tests read (instructor only; needs internet).

    hpc/run-in-container.sh python3 tests/data/fetch_blast_examples.py

blast_example.xml   answer for read CD4F_E09_071 of the fall 2026 reads (Folmer primers), as
                    written by the QC step to results_fall_2026/qc/passed_sequences.fasta
blast_no_hits.xml   answer for a random 300-base sequence (random.seed(2026)), which has no match

Same search as the species step: blastn, nt, megablast, 5 hits.
"""

import random
import sys
import time
from pathlib import Path

from Bio import SeqIO
from Bio.Blast import NCBIWWW

ROOT = Path(__file__).resolve().parent.parent.parent
OUT = Path(__file__).resolve().parent
READ_ID = "CD4F_E09_071"

NCBIWWW.tool = "ENTM201L-dna-barcoding"


def fetch(sequence, out):
    handle = NCBIWWW.qblast("blastn", "nt", sequence, hitlist_size=5, megablast=True)
    out.write_text(handle.read())
    print(f"saved {out}")


def main():
    passed = ROOT / "results_fall_2026" / "qc" / "passed_sequences.fasta"
    reads = {r.id: str(r.seq) for r in SeqIO.parse(str(passed), "fasta")}
    if READ_ID not in reads:
        sys.exit(f"{READ_ID} not in {passed}; run the QC step on data/fall_2026 first")
    fetch(reads[READ_ID], OUT / "blast_example.xml")
    time.sleep(10)  # NCBI: do not contact the server more often than once every 10 seconds
    random.seed(2026)
    fetch("".join(random.choice("ACGT") for _ in range(300)), OUT / "blast_no_hits.xml")


if __name__ == "__main__":
    main()
