#!/usr/bin/env python3
"""Make tests/data/tree_example.fasta (instructor only; the file is committed).

Eight reference sequences (two of each of four genera) and two of last year's class samples
(SMP02 merged, SMP03 single read), aligned with MAFFT as in step 4. Run after
./run-analysis.sh consensus, from the repository root, in the course image:
    hpc/run-in-container.sh python3 tests/data/make_tree_example.py
"""

import subprocess
import tempfile
from pathlib import Path

from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[2]
REFS = ["Aedes_aegypti_MN299002.1", "Aedes_aegypti_MK300221.1"]
GENERA = ("Culex", "Psorophora", "Anopheles")
SAMPLES = ("SMP02", "SMP03")

refs = list(SeqIO.parse(ROOT / "data/reference_sequences/socal_mosquitoes.fasta", "fasta"))
chosen = [r for r in refs if r.id in REFS]
for genus in GENERA:
    picked = [r for r in refs if r.id.startswith(genus + "_")][:2]
    assert len(picked) == 2, f"fewer than two {genus} references"
    chosen += picked
cons = {r.id: r for r in SeqIO.parse(ROOT / "results/consensus/consensus_sequences.fasta", "fasta")}
chosen += [cons[s] for s in SAMPLES]

with tempfile.TemporaryDirectory() as tmp:
    unaligned = Path(tmp) / "in.fasta"
    SeqIO.write(chosen, unaligned, "fasta")
    out = subprocess.run(["mafft", "--auto", "--quiet", str(unaligned)], capture_output=True, text=True, check=True)
(ROOT / "tests/data/tree_example.fasta").write_text(out.stdout)
print("\n".join(f"{r.id} {r.description}" for r in chosen))
