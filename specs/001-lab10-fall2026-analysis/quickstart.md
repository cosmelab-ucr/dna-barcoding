# Quickstart: validate Lab 10

## In the Codespace (what students do)

```bash
./run-analysis.sh            # last year's reads: 7 steps, results/ and dna-barcoding-results.zip
./lab10-analysis.sh          # this year's reads: results_fall_2026/ and the fall 2026 zip
./lab10-analysis.sh tree     # one step
python3 -m unittest discover -s tests -v
```

Expected: every report opens; `results_fall_2026/qc/qc_report.html` lists all 74 reads with a
primer column; the tree report shows every sample that reached alignment plus 46 references;
`./run-analysis.sh nonsense` exits 1 and lists the steps.

## On an HPC interactive node (instructor development)

```bash
hpc/pull-image.sh                                    # once, or when the image changes
hpc/run-in-container.sh ./lab10-analysis.sh all
hpc/run-in-container.sh python3 -m unittest discover -s tests -v
```

Expected: the first lines name the image and commit; result files match a Codespace run of the
same commit (BLAST hits may differ by date).

## Checks tied to the spec

| Check | Spec |
|---|---|
| 37 samples in fall 2026 QC report | SC-001 |
| CZ1 present as `single read (reverse)` (CZ1F fails QC) | FR-008 |
| Rejected pairs listed with identity | FR-009, SC-005 |
| Tree twice → identical `tree.treefile` | FR-012, SC-004 |
| `validation/lab9-comparison.md` explains every change from `validation/lab9-baseline/` | SC-003 |
| Class reads: same 12 of 30 reads pass QC; SMP02, SMP04, SMP06, SMP15 merge; SMP03, SMP10, SMP13, SMP14 continue as single reads | SC-003, FR-004, FR-008 |
| Fall 2026 sheet samples without reads shown as `no reads found` | Edge cases |
| Read set without a sample sheet runs with quality trimming only and says so | FR-021 |
| BLAST table shows identity and coverage per top match; saved XML test | FR-016 |
| HPC run prints image SHA-256 and commit | Constitution III, FR-017 |
