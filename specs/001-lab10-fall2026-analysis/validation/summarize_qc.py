#!/usr/bin/env python3
"""Summarize a QC run: pass/fail and primer status per primer set (validation, not a course step).

    hpc/run-in-container.sh python3 specs/001-lab10-fall2026-analysis/validation/summarize_qc.py results_fall_2026
"""

import json
import sys
from collections import Counter
from pathlib import Path

results_dir = Path(sys.argv[1])
reads = json.loads((results_dir / "qc" / "qc_results.json").read_text())
samples = json.loads((results_dir / "qc" / "qc_samples.json").read_text())

print(f"reads {len(reads)}, samples {len(samples)}, "
      f"passed {sum(r['qc_status'] == 'PASS' for r in reads)}")
counts = Counter((r.get("primer_set"), r["qc_status"], r.get("primer_status")) for r in reads)
for (primer_set, status, primer), n in sorted(counts.items(), key=str):
    print(f"  {primer_set or 'none':7} {status:5} {primer:22} {n}")
print("passed reads: file, length after cut, mismatches, cut at")
for r in reads:
    if r["qc_status"] == "PASS":
        print(f"  {r['file']:28} {r['trimmed_length']:4} {str(r.get('primer_mismatches')):5} "
              f"{r.get('primer_cut')}")
