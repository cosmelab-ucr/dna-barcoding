#!/usr/bin/env python3
"""Print the read bases where the opposite primer is expected, under the primer (validation only).

    hpc/run-in-container.sh python3 specs/001-lab10-fall2026-analysis/validation/primer_sites.py results_fall_2026 data/fall_2026/primers.tsv READ ...
"""

import json
import sys
from pathlib import Path

from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "modules"))

from primers.primers import find_opposite_primer, load_primers, load_sample_sheet, parse_read_name  # noqa: E402

results_dir, sheet_path, names = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:]
primers = load_primers(ROOT / "data" / "primer_sequences.tsv")
reads = {r["file"]: r for r in json.loads((results_dir / "qc" / "qc_results.json").read_text())}
sheet = load_sample_sheet(sheet_path, list(reads), primers)
for name in names:
    r = reads[name]
    sample, direction = parse_read_name(name)
    pair = primers[sheet[sample]]
    target = str(Seq(pair["R" if direction == "F" else "F"].sequence).reverse_complement())
    hit = find_opposite_primer(r["sequence"], pair, direction, max_mismatches=12)
    p = hit.position
    site = r["sequence"][p:p + len(target)]
    marks = "".join(" " if a == b or b not in "ACGT" else "^" for a, b in zip(site, target))
    print(f"{name} {sheet[sample]} at {p}, {hit.mismatches} mismatches")
    print(f"  read   {r['sequence'][p - 10:p]} {site} {r['sequence'][p + len(target):p + len(target) + 10]}")
    print(f"  primer {' ' * 10} {target}")
    print(f"         {' ' * 10} {marks}")
    print(f"  qual   {r['quality_scores'][p:p + len(target)]}")
