#!/usr/bin/env python3
"""List every difference between the Lab 9 baseline and the current class-read results
(validation for SC-003, not a course step). Run after ./run-analysis.sh qc ... tree:

    hpc/run-in-container.sh python3 specs/001-lab10-fall2026-analysis/validation/compare_lab9.py
"""

import json
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[3]
BASE = Path(__file__).resolve().parent / "lab9-baseline"
NEW = ROOT / "results"


def fasta(path):
    return {r.id: (r.description, str(r.seq).upper()) for r in SeqIO.parse(str(path), "fasta")}


print("## QC per read: status and length")
base_qc = {}
for line in (BASE / "qc_status.tsv").read_text().splitlines()[1:]:
    read, status, length, trimmed = line.split("\t")
    base_qc[read] = (status, int(trimmed))
new_qc = {r["file"]: r for r in json.loads((NEW / "qc" / "qc_results.json").read_text())}
assert set(base_qc) == set(new_qc), "different read sets"
for read in sorted(base_qc):
    b_status, b_len = base_qc[read]
    r = new_qc[read]
    if b_status != r["qc_status"]:
        print(f"  {read}: status {b_status} -> {r['qc_status']}")
    if r["qc_status"] == "PASS":
        change = r["trimmed_length"] - b_len
        print(f"  {read}: length {b_len} -> {r['trimmed_length']} ({change:+d}); primer "
              f"{r.get('primer_status')} cut {r.get('primer_cut')} mismatches {r.get('primer_mismatches')}")

print("\n## Passed reads: is the new sequence the old one with the end cut?")
b_pass, n_pass = fasta(BASE / "passed_sequences.fasta"), fasta(NEW / "qc" / "passed_sequences.fasta")
print(f"  ids identical: {set(b_pass) == set(n_pass)}")
for rid in sorted(set(b_pass) | set(n_pass)):
    if rid not in b_pass or rid not in n_pass:
        print(f"  {rid}: only in {'baseline' if rid in b_pass else 'new'}")
        continue
    old, new = b_pass[rid][1], n_pass[rid][1]
    if old == new:
        print(f"  {rid}: same sequence")
    elif old.startswith(new):
        print(f"  {rid}: new = old minus last {len(old) - len(new)} bases")
    else:
        print(f"  {rid}: CHANGED otherwise (old {len(old)}, new {len(new)})")

print("\n## Consensus per sample")
b_con, n_con = fasta(BASE / "consensus_sequences.fasta"), fasta(NEW / "consensus" / "consensus_sequences.fasta")
for s in sorted(set(b_con) | set(n_con)):
    if s not in n_con:
        print(f"  {s}: in baseline only ({b_con[s][0]})")
        continue
    if s not in b_con:
        print(f"  {s}: new only: {n_con[s][0]}, {len(n_con[s][1])} bases")
        continue
    old, new = b_con[s][1], n_con[s][1]
    codes = sum(c not in "ACGT" for c in new)
    rel = ("same" if old == new else "new inside old" if new in old else "old inside new" if old in new
           else "reverse complement inside" if new in str(Seq(old).reverse_complement()) else "differs")
    print(f"  {s}: baseline '{b_con[s][0]}' {len(old)} bases -> '{n_con[s][0]}' {len(new)} bases; "
          f"{rel}; IUPAC codes in new: {codes}")
    if rel == "differs":
        # count positions that differ after a global alignment
        from Bio import Align
        aligner = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-1,
                                        open_gap_score=-2, extend_gap_score=-1)
        aln = aligner.align(old, new)[0]
        a, b = aln[0], aln[1]
        diffs = [(x, y) for x, y in zip(a, b) if x != y]
        ends = len(a) - len(a.strip("-")) + len(b) - len(b.strip("-"))
        inner = [(x, y) for x, y in zip(a.strip("-"), b) if x != y and x != "-" and y != "-"]
        kinds = {}
        for x, y in diffs:
            k = "gap" if "-" in (x, y) else "IUPAC" if y not in "ACGT" else "base"
            kinds[k] = kinds.get(k, 0) + 1
        print(f"      aligned differences: {kinds}")
        for i, (x, y) in enumerate(zip(a, b)):
            if x != y and "-" not in (x, y) and y in "ACGT":
                print(f"      base at column {i} of {len(a)}: Lab 9 {x}, now {y}; "
                      f"context Lab 9 {a[max(0, i - 8):i + 9]} now {b[max(0, i - 8):i + 9]}")

print("\n## Alignment")
b_aln, n_aln = fasta(BASE / "aligned_sequences.fasta"), fasta(NEW / "alignment" / "aligned_sequences.fasta")
print(f"  sequences {len(b_aln)} -> {len(n_aln)}; length "
      f"{len(next(iter(b_aln.values()))[1])} -> {len(next(iter(n_aln.values()))[1])}")
print(f"  only in baseline: {sorted(set(b_aln) - set(n_aln))}; only in new: {sorted(set(n_aln) - set(b_aln))}")

print("\n## Tree (new step)")
tree = (NEW / "tree" / "tree.treefile").read_text()
print(f"  tree.treefile written, {tree.count(':')} branches; report: {(NEW / 'tree' / 'tree_report.html').is_file()}")
