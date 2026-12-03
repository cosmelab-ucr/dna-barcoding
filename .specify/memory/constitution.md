# DNA Barcoding (ENTM201L) Constitution

## Core Principles

### I. Students First

The pipeline is run by students with no coding experience.

- One command per read set runs the analysis, with one step name or `all`:
  `./run-analysis.sh` for last year's class reads and the Lab 10 script for this year's reads.
  Both have the same steps and call the same modules.
- Every analysis step writes an HTML report a student can open and read; the last step
  packages the results into a zip file.
- Error messages say, in plain words, what went wrong and what to do next.
- New options keep the existing commands working exactly as they did in Lab 9.

Rationale: class time is spent on the biology, not on debugging the tool.

### II. The Codespace Keeps Working

The GitHub Codespace students use MUST keep working exactly as it does now.

- The devcontainer image and the Dockerfile are unchanged unless the owner approves a
  rebuild; `tests/test_container.py` guards them.
- New code MUST run with the tools already in the image.
- The HPC is for the instructor's development and testing only. It needs its own scripts,
  kept in the repository: one that pulls the course image and one that runs a command inside
  it on an interactive node (no batch queue). They are adapted from the lab's existing pull
  and Apptainer scripts, and the Codespace never calls them.

Rationale: students build their Codespace from `main`; a broken image stops a class.

### III. One Image Everywhere

The analysis runs from the same container image on the Codespace and on the HPC.

- The HPC runs the published image through Apptainer; there are no HPC-only code paths in
  the analysis modules.
- The HPC run mounts the repository checkout at `/workspace`, as the Codespace does, so the
  code that runs is the checkout, not the copy built into the image. The run output records
  the image digest (the SHA-256 of the pulled image file) and the commit.
- An HPC run and a Codespace run of the same commit write the same result files; species
  identification depends on the live NCBI service and may differ between days.

Rationale: the instructor tests before class on the HPC, and that test means something
only if it runs the same code in the same image.

### IV. Vendor, Patch and Cite

Nothing is invented when an established method or existing code exists.

- Reuse existing code (the 2025 `dna-barcoding-analysis` repository, published tools) by
  copying it in and patching it, and record where it came from.
- Every numeric setting (quality cutoffs, window sizes, mismatch limits) is a named constant
  with its source, and the report shows it to the student. A value taken from the
  literature or another tool cites it; a value that is a program choice is labeled as one,
  with its reason.
- Primer sequences, primer sets per sample, and reference sequences come from data files
  with their sources, never from values typed into code.

Rationale: students are taught to cite; the tool they use must do the same.

### V. Tested Before Merged

- The `unittest` suite in `tests/` MUST pass before anything is merged to `main`.
- New behavior gets a test first, and the test fails before the code is written.
- Each analysis change is checked on both read sets: last year's `data/class_reads/` and
  this year's `data/fall_2026/`.

Rationale: a class of students hits every edge case at once.

## Data and Privacy

- Class reads are published under CC BY 4.0; reference sequences cite their GenBank records.
- Sample codes in file names are the only student-linked information in the repository.
  Lists that tie samples to student names or specimens stay out of the repository.
- Each read set carries its own sample sheet (such as `primers.tsv`) so the code never
  guesses which primers a sample used. A read set without a sourced sample sheet runs
  without primer trimming.

## Development Workflow

- Every change to the analysis code, the run scripts or the tests goes through Spec Kit in
  this order: constitution → specify → clarify → plan → checklist → tasks → analyze →
  implement → converge. Clarify and checklist are never skipped. Typo and wording fixes in
  documentation are the only exception.
- Work happens on a branch in a git worktree, never directly on `main`.
- An independent Codex second opinion reviews the spec and the code before merge.
- Commit messages follow Conventional Commits.
- Pushing to GitHub happens only when the owner asks for it.

## Governance

This constitution overrides other practices in this repository. Amendments are made with
`/speckit-constitution`, approved by the owner, and recorded with a version bump:
MAJOR for removing or redefining a principle, MINOR for adding one or expanding guidance,
PATCH for wording. Every spec, plan and review checks compliance with these principles.

**Version**: 1.1.0 | **Ratified**: 2026-12-02 | **Last Amended**: 2026-12-02
