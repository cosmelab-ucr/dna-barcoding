#!/usr/bin/env python3
"""Where is the opposite primer in each passed read? Best match with up to 12 mismatches
(validation only; the QC step allows PRIMER_MAX_MISMATCHES).

    hpc/run-in-container.sh python3 specs/001-lab10-fall2026-analysis/validation/primer_diagnostic.py results_fall_2026 data/fall_2026/primers.tsv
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

print("file  set  read_length  trim(start,end)  best_position  mismatches  quality_at_primer")
for r in reads:
    if r["qc_status"] != "PASS":
        continue
    sample, direction = parse_read_name(r["file"])
    pair = primers[sheet[sample]]
    hit = find_opposite_primer(r["sequence"], pair, direction, max_mismatches=12)
    q = ""
    if hit:
        qs = r["quality_scores"][hit.position:hit.position + 26]
        q = round(sum(qs) / len(qs), 1)
    print(r["file"], sheet[sample], r["length"], (r["trim_start"], r["trim_end"]),
          hit.position if hit else None, hit.mismatches if hit else None, q)
