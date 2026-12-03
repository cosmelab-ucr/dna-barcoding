# Implementation Plan: Lab 10 analysis of the fall 2026 class reads

**Branch**: `lab10-analysis` | **Date**: 2026-12-02 | **Spec**: [spec.md](spec.md)

**Input**: Feature specification from `specs/001-lab10-fall2026-analysis/spec.md`

## Summary

Extend the existing Lab 9 pipeline instead of writing a new one. `run-analysis.sh` keeps its
commands and gains read-set settings with Lab 9 defaults, primer trimming, a single-read path,
an identity check and IUPAC codes in the consensus, and a tree step vendored from the 2025
course code. A thin `lab10-analysis.sh` sets the fall 2026 read set, sample sheet and results
folder and calls `run-analysis.sh`, so the steps exist once. Primer matching is vendored from the
2025 reference-trimming script and extended with the Folmer primers. Two instructor-only
scripts in `hpc/` pull the course image and run commands in it on an interactive HPC node.
Nothing in the image or the Codespace configuration changes.

## Technical Context

**Language/Version**: Python 3 and Bash, as in the course image
`ghcr.io/cosmelab/dna-barcoding-analysis:latest` (versions recorded in research.md R1)

**Primary Dependencies**: already in the image: Biopython (ABI parsing, `pairwise2`, BLAST
client), MAFFT, IQ-TREE, toytree/toyplot, matplotlib, rich (`container/Dockerfile` lines
104-134). No new dependency.

**Storage**: files only: `.ab1` reads, TSV sample sheets, FASTA, JSON, HTML reports, a zip.

**Testing**: `python3 -m unittest discover -s tests -v`, run inside the image (Codespace, or
`hpc/run-in-container.sh` on the HPC). The image has no pytest (tests/test_pipeline.py header).

**Target Platform**: GitHub Codespace (x86_64, the course image, repository at `/workspace`);
the same image under Apptainer 1.5.3 on a UCR HPC interactive node for development.

**Project Type**: command-line teaching pipeline (shell entry scripts calling Python modules
that write HTML reports).

**Performance Goals**: full run on the 74 fall 2026 reads under 30 minutes in a Codespace,
including online BLAST (SC-006); the tree step under 10 minutes on 2 CPUs.

**Constraints**: no image rebuild (`tests/test_container.py` pins the Dockerfile hash); no
host-side installs; reproducible tree (fixed seed and thread count); student-facing text plain
and without coding knowledge; Lab 9 command names kept.

**Scale/Scope**: 30 class reads (15 samples) and 74 fall 2026 reads (37 samples); 46 reference
sequences; about 85 sequences in the largest tree.

## Constitution Check

*GATE: Must pass before Phase 0 research. Re-check after Phase 1 design.*

| Principle | How this plan complies | Status |
|---|---|---|
| I. Students First | Same `./run-analysis.sh <step>` commands; `./lab10-analysis.sh <step>` uses the same step names; every analysis step writes an HTML report; zip packages them; plain error messages kept and extended | Pass |
| II. Codespace Keeps Working | Dockerfile and `.devcontainer/` untouched; all tools already in the image; `hpc/` scripts never called by the Codespace | Pass |
| III. One Image Everywhere | `hpc/run-in-container.sh` mounts the checkout at `/workspace` and runs from there, prints the image SHA-256 and commit; no HPC-only code in `modules/` | Pass |
| IV. Vendor, Patch and Cite | Primer matcher vendored from 2025 `trim_references_to_barcode.py`; tree step vendored from 2025 `build_tree.py`; HPC scripts adapted from aedes-haplotag; each new setting is a named constant with source or labeled program choice and is shown in its report (research R7b); primers and sample sheets are data files | Pass |
| V. Tested Before Merged | Tests written first for primer matching, consensus rules, single reads, read-set separation, tree step and species-name parsing; pipeline tests run on both read sets | Pass |
| Data and Privacy | Sample codes only; primer sheets per read set with sources; no student names | Pass |
| Workflow | Spec Kit in order; worktree branch `lab10-analysis`; Codex reviews after spec, plan, tasks and implement; Conventional Commits; push only on request | Pass |

Post-design re-check (after Phase 1): unchanged, all pass. No violations to justify.

## Project Structure

### Documentation (this feature)

```text
specs/001-lab10-fall2026-analysis/
├── plan.md
├── research.md
├── data-model.md
├── quickstart.md
├── contracts/
│   ├── entry-scripts.md
│   └── data-files.md
├── checklists/requirements.md
├── reviews/
└── tasks.md            # /speckit-tasks
```

### Source Code (repository root)

```text
run-analysis.sh                     # CHANGED: read-set settings (Lab 9 defaults), tree step, 7 steps
lab10-analysis.sh                   # NEW: sets fall 2026 read set, sheet, results folder; calls run-analysis.sh
hpc/pull-image.sh                   # NEW (instructor): pull course image, record its SHA-256 (adapted from aedes-haplotag)
hpc/run-in-container.sh             # NEW (instructor): run a command in the image at /workspace; print SHA-256 and commit
data/primer_sequences.tsv           # EXISTS: Hoque and Folmer primers with citations
data/fall_2026/primers.tsv          # EXISTS: primer set per 2026 sample
data/class_reads/primers.tsv        # NEW: Hoque for SMP01-SMP15, source: instructor 2026-12-02
modules/primers/primers.py          # NEW: load primer files; degenerate_match vendored from 2025, Folmer added
modules/quality_control/qc_chromatograms.py   # CHANGED: --sample-sheet/--primers; cut at opposite primer; report columns
modules/consensus/create_consensus.py         # CHANGED: overlap identity check, IUPAC codes, single reads, primer-end report
modules/alignment/align_sequences.py          # CHANGED: show all sequences; merged / single-read label
modules/identification/identify_species.py    # CHANGED: species name from current GenBank titles; coverage column; sample label; resumable search (R12)
modules/phylogeny/build_tree.py               # NEW: vendored 2025 build_tree.py, patched (seed, threads, 2025 text, step badge)
modules/show_welcome.py                       # CHANGED: step 6 tree, 7 steps; passes results folder and script name
modules/pipeline_ui.py                        # CHANGED: workflow with tree; completion names the results folder and 6 reports
README.md                                     # CHANGED: seven steps, Lab 10 script, HPC section
tests/test_primers.py                         # NEW
tests/test_consensus_rules.py                 # NEW
tests/test_species_names.py                   # NEW (fixture: tests/data/blast_example.xml, saved BLAST answer)
tests/test_blast_resume.py                    # NEW (stub in place of NCBI; FR-023, R12)
tests/test_clean.py, test_commands.py, test_pipeline.py   # CHANGED: tree allowed, 7 steps, both read sets;
                                                          # test_clean also skips specs/, .specify/, .claude/, .agents/
                                                          # (baseline 2026-12-02 in the image: 12 pass, 1 skip, 1 fail,
                                                          # the fail only from Spec Kit files naming the tree step)
.gitignore                                    # CHANGED: results_fall_2026/, Lab 10 zip, .apptainer/
```

**Structure Decision**: keep the existing layout (one entry script, one module folder per
step). The Lab 10 script is a wrapper that only sets four variables, so step logic is not
duplicated (spec FR-001). The new shared primer code lives in `modules/primers/` because QC and
consensus both use it.

## Validation against Lab 9 (SC-003)

`validation/lab9-baseline/` holds the class-read outputs of the unchanged code (commit
0dcb6b6): QC status per read, passed reads, consensus and alignment. After implementation,
the class reads are run again and `validation/lab9-comparison.md` lists, per sample, every
change in QC status, read length, inclusion and sequence, each with the rule that explains it
(primer cut, overlap identity check, IUPAC code, single-read continuation, tree). A change
with no rule fails the validation.

## Complexity Tracking

No constitution violations.
