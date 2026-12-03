# Contract: data files

## `data/primer_sequences.tsv` (exists, 06f0ea2)

```
# comment lines with citations
primer_set	direction	name	sequence
hoque	F	AU-COI-F	TATTTTCWACAAATCATAARGATATTGGWAC
hoque	R	AU-COI-R	TAWACTTCWGGRTGWCCRAARAATCA
folmer	F	LCO1490	GGTCAACAAATCATAAAGATATTGG
folmer	R	HCO2198	TAAACTTCAGGGTGACCAAAAAATCA
```

Validation: each set has one F and one R; sequences only IUPAC letters.

## `data/<read set>/primers.tsv`

```
# comment lines: what the file is and its source
sample	primer_set
AU2	hoque
```

Validation: every `primer_set` exists in the primer file; every read's sample code is listed;
no duplicate samples. `data/class_reads/primers.tsv` lists SMP01-SMP15 as `hoque`, source: the
course instructor, 2026-12-02.

## `passed_sequences.fasta` header (QC → consensus)

`>{read_id} q20={int} primer_set={set|none} primer={found|low-quality_end_only|not_found|no_sample_sheet} trim_start={int} cut_end={int|none}`

- `q20`: bases at Q20 or more in the written read (single-read fallback).
- `primer`: the read's `primer_status` (data-model.md Read.primer_status) with spaces replaced by
  underscores, so consensus can report `low-quality end only` apart from `not found`.
- `trim_start`: bases removed from the start by the quality trim.
- `cut_end`: 1-based position in the original read of the last base kept before the opposite
  primer, or `none` when no primer was found and the end comes from the quality trim.
- Consensus reads these to report where each read was cut (FR-007) and which ends of the sample
  sequence come from a primer (FR-006); frame ignores the description.

## `consensus_sequences.fasta` header (consensus → align, blast)

`>{sample} {source}[ identity={x.x}%]` where source is `merged`, `single read (forward)` or
`single read (reverse)`; sequence may contain IUPAC codes R, Y, M, K, W, S.
