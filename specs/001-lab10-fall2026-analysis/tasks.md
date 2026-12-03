---

description: "Task list for Lab 10 analysis of the fall 2026 class reads"
---

# Tasks: Lab 10 analysis of the fall 2026 class reads

**Input**: Design documents from `specs/001-lab10-fall2026-analysis/`

**Prerequisites**: plan.md, spec.md, research.md, data-model.md, contracts/, quickstart.md

**Tests**: Required. Constitution V (test first, the test fails before the code is written) and
spec FR-019. Every test runs inside the course image: in the Codespace, or on the HPC with
`hpc/run-in-container.sh python3 -m unittest discover -s tests -v`.

**Organization**: grouped by user story; Setup and Foundational phases are shared. Each task
names the requirements it serves. FR-018 (image and Codespace unchanged) is a constraint on
every task, guarded by the existing `tests/test_container.py`.

**Owner request 2026-12-02**: resumable species search (spec FR-023, research R12) added to T016 and T021.

**Reviews**: `reviews/20261202T212204Z-tasks-001-codex.json`,
`reviews/20261202T225804Z-tasks-001-r2-codex.json` and the analyze report of 2026-12-02 were
applied to this version.

## Format: `[ID] [P?] [Story] Description`

- **[P]**: can run in parallel (different files, no dependency on an unfinished task)
- **[Story]**: US1-US4 from spec.md

## Phase 1: Setup (Shared Infrastructure)

**Purpose**: instructor tooling, ignores, the class-read sample sheet, and the clean test

- [x] T001 [P] Write `tests/test_hpc_scripts.py` (fails first): copy `hpc/run-in-container.sh` into a temporary checkout with a stub `apptainer` on `PATH` that prints its arguments and exits with a chosen code, and a small fake `.apptainer/dna-barcoding-analysis.sif`; assert exit 1 with a plain message when the SIF or `.sif.sha256` is missing or the SHA-256 does not match; with a valid file it prints the SHA-256, image URL and commit, passes `--cleanenv --bind <checkout>:/workspace --pwd /workspace`, and returns the stub's exit code (FR-017, constitution III)
- [x] T002 Update `hpc/run-in-container.sh` until T001 passes; update `hpc/pull-image.sh` to write the SIF's SHA-256 and pull time to `.apptainer/dna-barcoding-analysis.sif.sha256` after its check (contracts/entry-scripts.md; research R11)
- [x] T003 [P] Add `results_fall_2026/` and `dna-barcoding-results-fall2026.zip` to `.gitignore` (`.apptainer/` is already there) (FR-022)
- [x] T004 [P] Create `data/class_reads/primers.tsv`: comment lines with what the file is and the source (the course instructor, 2026-12-02), header `sample	primer_set`, rows SMP01-SMP15 `hoque` (data-model.md Sample sheet.sample, Sample sheet.primer_set; FR-003, FR-021)
- [x] T005 Update `tests/test_clean.py`: skip `specs/`, `.specify/`, `.claude/`, `.agents/` and `hpc/`; remove `IQ-TREE|iqtree|\btrees?\b|phylogen` from the banned words (the tree step is now part of the course); keep the other 2025 words banned

**Checkpoint**: `tests/test_hpc_scripts.py` and `tests/test_clean.py` pass.

---

## Phase 2: Foundational (Blocking Prerequisites)

**Purpose**: shared primer code, the two entry scripts and the script name in every message

- [x] T006 [P] Write `tests/test_primers.py` (fails first): primer file loads two sets with one F and one R each; IUPAC matching (`W` matches A and T); best hit = fewest mismatches then leftmost; more than `PRIMER_MAX_MISMATCHES` mismatches = not found; cut excludes the primer; sample code from read file names (`CZ1R_EMPTYWELL_D05_041` → `CZ1`); sheet rules of data-model.md Sample sheet: absent sheet → every read `primer_set` none; unknown sample or unknown set → error naming the file and the sheet; duplicate sample → error (FR-003, FR-005, FR-021)
- [x] T007 Create `modules/primers/__init__.py` and `modules/primers/primers.py`: vendor `degenerate_match` and its IUPAC table from 2025 `data/reference_sequences/trim_references_to_barcode.py` (header comment with source path, commit 652ab10 and the patches); `PRIMER_MAX_MISMATCHES = 3` with its source; `load_primers(path)`; `load_sample_sheet(path, read_files)` (data-model.md Sample sheet.sample, Sample sheet.primer_set); `find_opposite_primer(seq, primer_set, direction)` returning position and mismatches (research R3; FR-003, FR-005)
- [x] T008 [P] Update `tests/test_commands.py` command checks (fail first): the fixture copy also leaves out `results_fall_2026`, `.apptainer`, `.worktrees` and `*.zip`, and each test creates only the prerequisite files it needs; the step list `qc | frame | consensus | align | blast | tree | zip` in `run-analysis.sh`; an unknown step lists the seven steps for both scripts; every missing-input message names the script that was run (`./lab10-analysis.sh tree` → run `./lab10-analysis.sh align` first), including the Python modules' messages; `./lab10-analysis.sh` writes only under `results_fall_2026/` and `dna-barcoding-results-fall2026.zip`; each zip contains `$OUTPUT_DIR/tree/` when present and its README.txt names the read set. Move the README-heading and report-badge checks out of `test_six_steps` into T028 (FR-001, FR-002, FR-015, FR-022; contracts/entry-scripts.md)
- [x] T009 [P] Update the class-read expectations in `tests/test_pipeline.py` (fail first, because T010 turns on single reads): 12 of 30 reads pass; consensus IDs = samples with at least one QC PASS read (SMP02, SMP03, SMP04, SMP06, SMP10, SMP13, SMP14, SMP15); IDs `^SMP\d{2}$` (research R4; FR-004, FR-008, FR-021)
- [x] T010 Update `run-analysis.sh`: settings `READS_DIR`, `SAMPLE_SHEET`, `OUTPUT_DIR`, `ZIP_FILE`, `SCRIPT_NAME` with Lab 9 defaults, exported so the modules see `SCRIPT_NAME`; steps `qc frame consensus align blast tree zip` (tree = `python3 modules/phylogeny/build_tree.py $OUTPUT_DIR/alignment/aligned_sequences.fasta $OUTPUT_DIR/tree/`, needs align); qc passes `--trace-examples` only for the class reads (the `--sample-sheet` and `--primers` options are added with the QC module in T018, so QC keeps running in between); consensus without `--pairs-only`; zip includes the tree folder and names the read set in README.txt; messages use `$SCRIPT_NAME` (research R6, R8; FR-001, FR-002, FR-015, FR-022)
- [x] T011 Create `lab10-analysis.sh` (executable): sets `READS_DIR=data/fall_2026`, `SAMPLE_SHEET=data/fall_2026/primers.tsv`, `OUTPUT_DIR=results_fall_2026`, `ZIP_FILE=dna-barcoding-results-fall2026.zip`, `SCRIPT_NAME=./lab10-analysis.sh`, then `exec ./run-analysis.sh "$@"`; no step logic (research R8; FR-001)
- [x] T012 Replace the hard-coded `./run-analysis.sh` in module messages with `SCRIPT_NAME` (read once from the environment in `modules/rich_utils.py`, default `./run-analysis.sh`; `identify_species.py` reads it itself): `modules/reading_frame/check_frame.py:239,248`, `modules/consensus/create_consensus.py:693`, `modules/identification/identify_species.py:431,593` (the BLAST retry message), `modules/alignment/align_sequences.py:523` (research R8; spec Edge Cases, NCBI outage)

**Checkpoint**: `tests/test_primers.py`, `tests/test_commands.py` and the class-read part of `tests/test_pipeline.py` pass; `./run-analysis.sh nonsense` and `./lab10-analysis.sh nonsense` exit 1 listing seven steps.

---

## Phase 3: User Story 1 - Students analyze the fall 2026 reads (Priority: P1) 🎯 MVP

**Goal**: `./lab10-analysis.sh` runs QC with primer trimming, consensus with the identity check, IUPAC codes and single reads, alignment and species identification on the 37 fall 2026 samples, in `results_fall_2026/`.

**Independent Test**: `./lab10-analysis.sh qc`, `consensus`, `align`; the QC report lists 37 samples with primer columns; CZ1 is a single-read sequence; nothing under `results/` is read or written.

### Tests for User Story 1 (write first, must fail)

- [x] T013 [P] [US1] Write `tests/test_qc_primers.py`: on a synthetic read (Biopython SeqRecord with `phred_quality`) the reverse complement of the opposite primer is cut after quality trimming, primer removed; a primer present only in the trimmed-away tail gives `low-quality end only` and no cut; the FASTA header of contracts/data-files.md including `primer=`; `qc_samples.json` has `no reads found` for a sheet sample with no files; with no sheet the report says so; the QC report shows `PRIMER_MAX_MISMATCHES` and its source (data-model.md Read.primer_set, Read.opposite_primer, Read.primer_found, Read.primer_status, Read.primer_mismatches, Read.primer_cut, Read.final_length, Sample.status; research R3, R7b; FR-005, FR-007, FR-021)
- [x] T014 [P] [US1] Write `tests/test_consensus_rules.py`: identity examples and the 95 % boundary of research R4 (N matches every base, a gap inside the overlap is a difference, overhangs excluded); `MIN_OVERLAP` and `MIN_IDENTITY` rejection with overlap and identity in the report; a rejected pair continues with the read with more Q20 bases, forward on a tie; IUPAC codes for all six base pairs and their count; primer-boundary clipping for zero, one and two cut ends; single reads forward and reverse (reverse complemented) labelled; the consensus report shows per read the primer set, primer status (from the header's `primer=`) and cut position, and shows both settings (data-model.md Sample sequence.source, Sample sequence.overlap, Sample sequence.identity, Sample sequence.rejected_pair, Sample sequence.ambiguity_codes, Sample sequence.ends_from_primer; FR-006, FR-007, FR-008, FR-009, FR-010, SC-005)
- [x] T015 [P] [US1] Write `tests/test_alignment_report.py`: an alignment of 25 sequences, one described `single read (reverse)`; the report shows the 25th sequence and the single-read label (FR-008, FR-014)
- [x] T016 [P] [US1] Save one real NCBI BLAST XML answer for one fall 2026 sample sequence to `tests/data/blast_example.xml` (run in the image with `hpc/run-in-container.sh`), and write `tests/test_species_names.py`: organism names exactly as in the hit titles, query coverage from the top HSP, identity, "no match" for an answer with no hits, the sample label shown (research R9; FR-016); and `tests/test_blast_resume.py` with a stub in place of `NCBIWWW.qblast` (answers with the saved XML or raises): one failure leaves the other samples answered and saved, the report and `blast_results.json` list the failed sample as "no answer from NCBI", exit 1 after the report; when the stub is called for a sample the previous sample's `.xml` and `.json` are already saved; a second run calls the stub only for the failed sample and not for a saved no-match answer; a changed sequence, a truncated XML and an XML whose checksum differs from its `.json` are searched again; `qblast.previous` is set at each submission and calls are spaced by `BLAST_SPACING`; the report shows the BLAST settings (research R12; FR-023, constitution IV)
- [x] T017 [US1] Add a fall 2026 class to `tests/test_pipeline.py` running `./lab10-analysis.sh` qc, frame, consensus, align: 74 reads in `results_fall_2026/qc/qc_results.json`; 37 samples in `qc_samples.json`; the expected sample set = samples with at least one QC PASS read in `qc_results.json`, and the consensus IDs equal that set; CZ1 `single read (reverse)` (CZ1F fails QC); `results/` untouched (SC-001, FR-008, FR-022)

### Implementation for User Story 1

- [x] T018 [US1] Update `modules/quality_control/qc_chromatograms.py` until T013 passes: `--sample-sheet` and `--primers` options, passed by `run-analysis.sh` (`--sample-sheet "$SAMPLE_SHEET" --primers data/primer_sequences.tsv`); after `trim_low_quality_ends`, cut at the opposite primer with `modules/primers`, and search the original read for the `low-quality end only` status; QC pass/fail unchanged; FASTA header of contracts/data-files.md; `qc_samples.json`; report columns primer set, primer status, mismatches, cut position; a "no sample sheet" notice; a "no reads found" section; settings table gains `PRIMER_MAX_MISMATCHES` (data-model.md Read.primer_set, Read.opposite_primer, Read.primer_found, Read.primer_status, Read.primer_mismatches, Read.primer_cut, Read.final_length, Sample.status; FR-004, FR-005, FR-007, FR-021) Done 2026-12-02; primer rule amended to the 3' anchor (research R3 amendment; tests in test_primers).
- [x] T019 [US1] Update `modules/consensus/create_consensus.py` until T014 passes: parse the QC header fields; `penalize_end_gaps=False`; remove the central-400-base shortcut (lines 167-180); overlap identity with IUPAC compatibility; `MIN_OVERLAP = 100` and `MIN_IDENTITY = 95` with their reasons; IUPAC consensus; primer-boundary clipping; rejected-pair fallback; single-read labels; report per sample (data-model.md Sample sequence.source, Sample sequence.overlap, Sample sequence.identity, Sample sequence.rejected_pair, Sample sequence.ambiguity_codes, Sample sequence.ends_from_primer) and per read (primer set, primer status, cut position), plus the settings (research R4, R5, R6; FR-006 to FR-010) Done 2026-12-02; test_consensus_rules `("NA","-A")` corrected to `("ANA","A-A")` (an overhang gap is outside the overlap by R4). Class pairs SMP02, 04, 06, 15 merge at 98.4-98.8%.
- [x] T020 [P] [US1] Update `modules/alignment/align_sequences.py` until T015 passes: show every sequence (remove the `MAX_DISPLAY_SEQS` cap, lines 27, 195-196); show `merged` / `single read` for each sample from its FASTA description (research R6, R10; FR-008, FR-014) Done 2026-12-02.
- [x] T021 [P] [US1] Update `modules/identification/identify_species.py` until T016 passes: species name from current titles with the 2025 fallback; keep `query_start`, `query_end` and query length; coverage column next to identity; sample label; "no match" row; resumable search: `<sample>.json` with the query SHA-256, settings and XML SHA-256 beside each XML, saved in the order of research R12, saved answers (including no-match) reused, failures recorded and the loop continued, `BLAST_SPACING`, `BLAST_ATTEMPTS`, `BLAST_RETRY_PAUSE`, `BLAST_TIME_LIMIT` with their reasons and shown in the report, `qblast.previous` and `NCBIWWW.tool` set, report written before the exit-1 message (research R9, R12; FR-008, FR-016, FR-023) Done 2026-12-02.

**Checkpoint**: T013-T017 pass in the image; `./lab10-analysis.sh blast` shows names, identity and coverage.

---

## Phase 4: User Story 2 - Class tree with the references (Priority: P1)

**Goal**: step 6 builds one reproducible, unrooted tree of all samples and the 46 references, with support values, image and report.

**Independent Test**: run the tree step twice on the same alignment: identical `tree.treefile`; report shows the settings, the support labels and the single-read samples.

- [x] T022 [P] [US2] Write `tests/test_tree.py` (fails first) on a small saved alignment `tests/data/tree_example.fasta` (about 8 sequences from `data/reference_sequences/socal_mosquitoes.fasta` plus two class samples, one described `merged` and one `single read (reverse)`): writes `tree.treefile`, an image and `tree_report.html`; two runs give the same tree file; support labels placed by node index (a tree with known distinct support values on known splits gets each value on its own split); the report shows `-m MFP -B 1000 -T 1 --seed 1`, says the tree has no root, and lists the single-read sample but not the merged one; class samples drawn as class samples (FR-008, FR-011, FR-012, SC-004)
- [x] T023 [US2] Add to `tests/test_pipeline.py` for both read sets (fails first): run the tree step; the tree tips equal the expected sample set (samples with at least one QC PASS read) plus the 46 references (SC-002)
- [x] T024 [US2] Vendor 2025 `modules/04_phylogeny/build_tree.py` to `modules/phylogeny/build_tree.py` until T022 and T023 pass, with a header naming the source, commit 652ab10 and the patches of research R7: IQ-TREE 3 options with seed and threads; output to `iqtree_run.log` (no undrained pipes); `node.support` labels indexed by `node.idx`; 2025-specific text removed (lines 524, 704-705, 742); "Step 6 of 7"; class samples coloured as class samples; read the aligned FASTA descriptions and list single-read samples; unrooted note; settings shown (FR-011, FR-012, FR-013)

**Checkpoint**: US2 tests pass; both trees open in their reports.

---

## Phase 5: User Story 3 - Lab 9 commands keep working (Priority: P1)

**Goal**: `./run-analysis.sh` on the class reads keeps its commands and steps 1-5, gains the tree, and every result change is explained. (Its test expectations were updated first, in T009.)

**Independent Test**: test suite plus the comparison with `validation/lab9-baseline/`.

- [x] T025 [US3] Run `./run-analysis.sh` qc to tree and write `specs/001-lab10-fall2026-analysis/validation/lab9-comparison.md`: per sample, the change in QC status, length, inclusion and sequence against `validation/lab9-baseline/`, each with the rule that explains it; no unexplained change (SC-003; plan "Validation against Lab 9")

**Checkpoint**: class-read tests pass; the comparison has no unexplained change.

---

## Phase 6: User Story 4 - Instructor develops and tests on the HPC (Priority: P2)

**Goal**: two commands on an interactive node pull the image and run anything in it, recording the image SHA-256 and commit. (The run script's behaviour was tested first, in T001.)

**Independent Test**: `hpc/pull-image.sh`, then `hpc/run-in-container.sh ./lab10-analysis.sh all`.

- [x] T026 [US4] Re-run `hpc/pull-image.sh` (writes the `.sha256` record); in a fresh checkout of the branch commit run `hpc/run-in-container.sh ./lab10-analysis.sh all`; save the sorted list of files under `results_fall_2026/` only to `specs/001-lab10-fall2026-analysis/validation/hpc-file-list.txt` (FR-017, SC-007)
- [x] T027 [US4] Check that both `hpc/` scripts' header comments name the aedes-haplotag source files and commit 9fc4213, say they are for the instructor only, and describe the interactive-node use and the image record (constitution II, IV; FR-017)

---

## Phase 7: Polish & Cross-Cutting Concerns

- [x] T028 Write the README and badge checks (fail first, until T029 and T030 are done): in `tests/test_commands.py` a `test_seven_steps` with "## 🧬 The Seven Steps", `total_steps: int = 7`, six "Step n of 7" badges, and the completion text of both scripts naming their own results folder (FR-002, FR-020)
- [x] T029 [P] Update `README.md`: "The Seven Steps", the tree step and how to read the tree, `./lab10-analysis.sh` with its results folder and zip, what to do when NCBI is down, an instructor HPC section, the mermaid diagram with the tree (FR-020)
- [x] T030 [P] Update the step badges to "Step n of 7": `modules/quality_control/qc_chromatograms.py:831`, `modules/reading_frame/check_frame.py:168`, `modules/consensus/create_consensus.py:273`, `modules/alignment/align_sequences.py:355`, `modules/identification/identify_species.py:191`; `modules/show_welcome.py` (step 6 "Phylogenetic Tree", `total_steps: int = 7`, `--complete` takes the results folder and script name) and `modules/pipeline_ui.py` (workflow with the tree; completion lists six reports under the given results folder) (research R8; FR-002)
- [x] T031 Run the full suite in the image: `hpc/run-in-container.sh python3 -m unittest discover -s tests -v`; all pass (FR-019, SC-008)
- [x] T032 Time `hpc/run-in-container.sh ./lab10-analysis.sh all` on the 2-CPU interactive node and record it in `validation/lab9-comparison.md` as an estimate (SC-006)
- [ ] T033 Instructor task (Codespace, after the branch is pushed on the owner's request): in a fresh Codespace of the same commit, on the default machine, time `./lab10-analysis.sh` including BLAST (must be under 30 minutes), record the machine shown by the Codespace, and compare the sorted list of files under `results_fall_2026/` with `validation/hpc-file-list.txt`; record both in `validation/codespace-check.md` (SC-006, SC-007)
- [x] T034 Codex code review of the branch (second-opinion skill, code mode); fix findings; record in `specs/001-lab10-fall2026-analysis/reviews/`
- [x] T035 Remove the Sync Impact Report comment from `.specify/memory/constitution.md` and commit in Conventional Commits units (no push until the owner asks)

---

## Dependencies & Execution Order

- Setup (T001-T005) → Foundational (T006-T012) → US1 (T013-T021) → US2 (T022-T024) → US3 (T025) → US4 (T026-T027) → Polish (T028-T035).
- Every implementation task runs after its failing test: T007 after T006; T010-T012 after T008 and T009; T018-T021 after T013-T017; T024 after T022-T023; T029-T030 after T028.
- US2 needs the alignment from US1; US3 needs US1 and US2; T026 needs the whole pipeline.

## Parallel Opportunities

- T001, T003, T004 (different files).
- T006, T008, T009 (different test files).
- T013, T014, T015, T016 (different test files); T020 with T021 (different modules).
- T029 with T030.

## Implementation Strategy

1. Setup and Foundational: the scripts and primer code are needed by every story.
2. US1 is the MVP: the class can run QC, consensus, alignment and BLAST on the fall 2026 reads.
3. US2 adds the tree, the new content of Lab 10.
4. US3 documents every change from Lab 9; US4 finishes the instructor tooling.
5. Polish: README, badges, full suite, timing, Codespace check, Codex review, commits.
- T022-T024 (done 2026-12-02): `build_tree.py` is the 2025 file copied unchanged, then edited only where it was wrong in the course image. Measured on the unchanged 2025 script: no support values drawn (toytree 3 guesses per tree whether internal numbers are support or names, so the file is now read with `internal_labels='support'`); a different tree on every run (random seed; `-T 2` with a seed still differs, `-T 1 --seed 1` is byte-identical, `validation/iqtree_repeat.sh`); the report printed `{model_info}` (missing f-string prefix). Codex review (`reviews/20261203T011355Z-tree-step-vs-2025-codex.json`) added: ultrafast bootstrap cut-off 95 instead of 70, zero support shown, sample names escaped, a fourth reference genus in the test alignment (Psorophora; there is no Culiseta reference), and pipeline checks that each run draws a new picture with support values. The 2025 tip colouring works unchanged: exactly the class samples are red on both read sets (checked in `tests/test_pipeline.py`).
- T034 (2026-12-02): Codex branch review `reviews/20261203T032024Z-branch-lab10-codex.json`, 6 findings, each fixed test-first: the merge rule now uses exact counts (`joins`; 94.96% no longer rounds up to pass); species names keep qualifiers as recorded (`Peucetia cf. viridans`, `Culex pipiens sensu lato`); the alignment report escapes labels; `hpc/run-in-container.sh` no longer `exec`s, so its EXIT trap deletes the run's tmp folders (63 were left from earlier runs); the alignment test checks every row of the picture; the README no longer promises a pass count in `qc_samples.json` (data-model.md defines its fields).
- T026/T032 (2026-12-02/03): nothing is in git history yet (that waits for the owner), so the "fresh checkout" was a fresh copy of the branch's tracked and new files (`git ls-files -co --exclude-standard`), no results, no image; `hpc/pull-image.sh` then `hpc/run-in-container.sh ./lab10-analysis.sh` on node r21 (2 CPUs): exit 0, 33 min, of which BLAST 29 min (`validation/lab9-comparison.md`). The copy was taken before the T028-T030 and T034 changes; those are covered by T031. `validation/hpc-file-list.txt`: 100 files, only under `results_fall_2026/`.
- T034 rounds 2-3 (2026-12-03): re-review `reviews/20261203T053135Z-branch-lab10-rereview-codex.json` found findings 1-5 fixed and finding 6 half-fixed (the alignment test read a separate render, not the report); the test now reads the report. Checking the new name rule against every saved fall 2026 title also found 'Culex pipiens genome assembly' (now 'Culex pipiens'), and the BLAST report now escapes each hit's name and accession; each with a test. Third pass `reviews/20261203T053435Z-branch-lab10-third-codex.json`: complete, no findings. `results_fall_2026/blast/blast_report.html` was rebuilt from the saved answers (no new searches).
- 2026-12-03, owner's choices: (1) the BLAST contact email NCBI asks for is read from `NCBI_EMAIL` and passed into the image by `hpc/run-in-container.sh`; it is not written in the repository, which is public (research R12 amended; tests `TestContact`, `test_passes_ncbi_email`). (2) T035: saved on branch `lab10-analysis` as five Conventional Commits; the Spec Kit installs `.claude/` and `.agents/` are left out. Full suite before saving: 108 tests, OK (1 skipped). (3) the branch is pushed for T033.
