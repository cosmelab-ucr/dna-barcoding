#!/usr/bin/env python3
"""
Primers: find where a read reaches the opposite PCR primer, and which primer set each sample used.

Each read is sequenced from one PCR primer. Near its far end it reads into the other
("opposite") primer, which is copied DNA from the primer, not from the mosquito. QC cuts each
read just before that primer.

Vendored from the 2025 course repository (cosmelab/dna-barcoding-analysis, commit 652ab10),
data/reference_sequences/trim_references_to_barcode.py, function degenerate_match and its IUPAC
table. Changes from that source:
  - returns the best hit (fewest mismatches, then leftmost) and its mismatch count, instead of
    the first hit within the limit;
  - the mismatch limit is the named setting PRIMER_MAX_MISMATCHES;
  - reads are matched on the primer's 3' end only (PRIMER_ANCHOR), see SETTINGS;
  - adds the primer file, the sample sheet and read-name parsing used by this course.
"""

import re
from pathlib import Path
from typing import NamedTuple, Optional

from Bio.Seq import Seq

# ============================================================================
# SETTINGS
# ============================================================================
# A read meets the opposite primer from the primer's 3' end. Where the PCR product ends, the
# read runs off its template and the last bases are miscalled (in the fall 2026 forward reads,
# a run of A's starts about 15 bases into the primer). So only the primer's last PRIMER_ANCHOR
# bases, the part read first, are matched. The primer is part of the PCR product, so these bases
# differ from the primer only by sequencing errors.
PRIMER_ANCHOR = 15
# Most mismatches allowed in those bases: 10% of 15, rounded down. 10% is cutadapt's default
# maximum error rate for finding a primer or adapter in a read
# (https://cutadapt.readthedocs.io/en/stable/guide.html#error-tolerance).
# The 2025 course code allowed 3 mismatches over the whole primer in GenBank references.
PRIMER_MAX_MISMATCHES = 1

# IUPAC codes: the bases each code stands for (2025 source table).
IUPAC = {
    "W": "AT", "R": "AG", "Y": "CT", "S": "CG",
    "K": "GT", "M": "AC", "B": "CGT", "D": "AGT",
    "H": "ACT", "V": "ACG", "N": "ACGT",
}
VALID_PRIMER_LETTERS = set("ACGT") | set(IUPAC)

OPPOSITE = {"F": "R", "R": "F"}


class Primer(NamedTuple):
    name: str
    sequence: str


class PrimerHit(NamedTuple):
    name: str          # name of the opposite primer that was found
    position: int      # 0-based start of the primer in the read; keep read[:position]
    mismatches: int


class SampleSheetError(ValueError):
    """The sample sheet does not fit the reads or the primer file."""


def degenerate_match(primer, seq, max_mismatches=PRIMER_MAX_MISMATCHES):
    """Best place for primer in seq: (position, mismatches), or None if none is close enough.

    IUPAC codes in the primer match any of their bases. Best = fewest mismatches, then leftmost.
    """
    primer = primer.upper()
    seq = seq.upper()
    best = None
    primer_len = len(primer)
    for i in range(len(seq) - primer_len + 1):
        mismatches = 0
        for j, p_base in enumerate(primer):
            s_base = seq[i + j]
            if p_base in IUPAC:
                if s_base not in IUPAC[p_base]:
                    mismatches += 1
            elif p_base != s_base:
                mismatches += 1
            if mismatches > max_mismatches:
                break
        if mismatches <= max_mismatches and (best is None or mismatches < best[1]):
            best = (i, mismatches)
            if mismatches == 0:
                break
    return best


def load_primers(path):
    """Read the primer file: {primer_set: {"F": Primer, "R": Primer}}."""
    path = Path(path)
    primers = {}
    header = None
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split("\t")
        if header is None:
            header = fields
            continue
        row = dict(zip(header, fields))
        sequence = row["sequence"].strip().upper()
        if not sequence or set(sequence) - VALID_PRIMER_LETTERS:
            raise ValueError(f"{path}: primer {row['name']} has letters that are not DNA codes")
        primers.setdefault(row["primer_set"], {})[row["direction"]] = Primer(row["name"], sequence)
    for name, pair in primers.items():
        if set(pair) != {"F", "R"}:
            raise ValueError(f"{path}: primer set {name} needs one F and one R primer")
    return primers


def parse_read_name(name):
    """(sample, direction) from a read name such as SMP01F_E02_008.ab1, or None."""
    stem = name[:-4] if name.endswith(".ab1") else name
    match = re.match(r"(.+?)([FR])(_|$)", stem)
    if not match:
        return None
    return match.group(1), match.group(2)


def load_sample_sheet(path, read_names, primers):
    """{sample: primer_set} from the sample sheet, or None when the read set has no sheet.

    Stops with SampleSheetError when a read's sample is not in the sheet, a primer set is not in
    the primer file, or a sample is listed twice.
    """
    if path is None or not Path(path).is_file():
        return None
    path = Path(path)
    sheet = {}
    header = None
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        fields = [f.strip() for f in line.split("\t")]
        if header is None:
            header = fields
            continue
        row = dict(zip(header, fields))
        sample, primer_set = row.get("sample"), row.get("primer_set")
        if sample in sheet:
            raise SampleSheetError(f"Sample {sample} is listed twice in {path}.")
        if primer_set not in primers:
            raise SampleSheetError(
                f"Sample {sample} in {path} has primer set '{primer_set}', which is not in the "
                f"primer file (sets: {', '.join(sorted(primers))})."
            )
        sheet[sample] = primer_set
    for name in read_names:
        parsed = parse_read_name(name)
        if parsed is None or parsed[0] not in sheet:
            raise SampleSheetError(f"Read {name} has no sample listed in {path}.")
    return sheet


def find_opposite_primer(seq, primer_set, direction, max_mismatches=PRIMER_MAX_MISMATCHES):
    """Where a read reaches the opposite primer, as a PrimerHit, or None if it is not found.

    primer_set is {"F": Primer, "R": Primer}; direction is the read's own primer ("F" or "R").
    The read meets the opposite primer as its reverse complement, 3' end first; only the first
    PRIMER_ANCHOR bases of that reverse complement are matched.
    """
    opposite = primer_set[OPPOSITE[direction]]
    target = str(Seq(opposite.sequence).reverse_complement())[:PRIMER_ANCHOR]
    hit = degenerate_match(target, seq, max_mismatches)
    if hit is None:
        return None
    return PrimerHit(opposite.name, hit[0], hit[1])
