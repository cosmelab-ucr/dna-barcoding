# Data Model: Lab 10 analysis of the fall 2026 class reads

## Read set

| Field | Class reads (Lab 9) | Fall 2026 (Lab 10) |
|---|---|---|
| Reads folder | `data/class_reads/` (30 `.ab1`) | `data/fall_2026/` (74 `.ab1`) |
| Sample sheet | `data/class_reads/primers.tsv` | `data/fall_2026/primers.tsv` |
| Results folder | `results/` | `results_fall_2026/` |
| Zip | `dna-barcoding-results.zip` | `dna-barcoding-results-fall2026.zip` |
| Trace examples | `data/trace_examples.tsv` | none |

Rule: a step reads inputs only from its own results folder (spec FR-022).

## Sample sheet (`primers.tsv`)

Tab-separated; `#` lines are comments and must include the source. Columns: `sample`,
`primer_set`. `sample` is the code before `F`/`R` in the read file name; `primer_set` is a
`primer_set` value of the primer file.

Rules:
- No sheet for the read set: QC runs with quality trimming only, sets `primer_set` to `none` for
  every read, and the report says that no sample sheet was found (spec FR-021).
- Sheet present and a read's sample code is not in it, or a `primer_set` is unknown: QC stops
  before analysis with a message naming the read file and the sheet.
- Sheet sample with no read files: kept as a sample with status `no reads found` (see below).

## Primer file (`data/primer_sequences.tsv`)

Columns: `primer_set`, `direction` (`F`/`R`), `name`, `sequence` (5'→3', IUPAC). Exactly one
`F` and one `R` per set. Comment lines cite each primer.

## Read (QC result, `qc_results.json` entry)

Existing fields plus: `primer_set`, `opposite_primer` (name), `primer_found` (bool),
`primer_status` (`found`, `low-quality end only`, `not found`, or `no sample sheet`),
`primer_mismatches` (int or null), `primer_cut` (position in the original read or null),
`final_length`. Passed reads are written to `passed_sequences.fasta` with the header in
[contracts/data-files.md](contracts/data-files.md), which carries the Q20 count, the primer set,
the primer status and the cut position so consensus needs only the FASTA.

## Sample (QC, sample level)

QC also writes `qc_samples.json`: one entry per sample in the sheet plus any sample seen only in
read files, with `sample`, `primer_set`, `reads` (file names) and `status` (`reads found` or
`no reads found`). The QC report lists the samples with no reads in their own section; the
sample count in the report is the number of entries (37 for fall 2026).

## Sample sequence (consensus result)

| Field | Values |
|---|---|
| `id` | sample code |
| `source` | `merged`, `single read (forward)`, `single read (reverse)` |
| `overlap`, `identity` | for pairs |
| `rejected_pair` | true when the identity check failed |
| `ambiguity_codes` | count of IUPAC codes written |
| `ends_from_primer` | `both`, `start`, `end`, `none` |

FASTA description carries `source`, and for merged pairs `identity`.

## Class tree

Tree file (`tree.treefile`, Newick), tree image(s), `tree_report.html`, IQ-TREE log; tips are
sample codes and reference names `Genus_species_Accession`.

## State flow

`.ab1` → QC (quality trim → primer cut) → `passed_sequences.fasta` → frame (report only) and
consensus (pair, identity check, IUPAC, single reads) → `consensus_sequences.fasta` → alignment
(+46 references) → `aligned_sequences.fasta` → tree; consensus → BLAST; all → zip.
