#!/usr/bin/env python3
"""For reads without a primer hit: the best anchor match with up to 5 mismatches, and the read
bases from 640 on, with their quality (validation only).

    hpc/run-in-container.sh python3 specs/001-lab10-fall2026-analysis/validation/read_ends.py results_fall_2026 data/fall_2026/primers.tsv
"""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "modules"))

from primers.primers import find_opposite_primer, load_primers, load_sample_sheet, parse_read_name  # noqa: E402

results_dir, sheet_path = Path(sys.argv[1]), Path(sys.argv[2])
primers = load_primers(ROOT / "data" / "primer_sequences.tsv")
reads = json.loads((results_dir / "qc" / "qc_results.json").read_text())
sheet = load_sample_sheet(sheet_path, [r["file"] for r in reads], primers)
for r in reads:
    if r["qc_status"] != "PASS" or r["primer_status"] == "found":
        continue
    sample, direction = parse_read_name(r["file"])
    hit = find_opposite_primer(r["sequence"], primers[sheet[sample]], direction, max_mismatches=5)
    q = r["quality_scores"][640:700]
    print(f"{r['file']:28} {sheet[sample]:6} len={r['length']} best={tuple(hit[1:]) if hit else None} "
          f"meanQ640+={round(sum(q) / len(q)) if q else None}")
    print(f"   {r['sequence'][640:720]}")
