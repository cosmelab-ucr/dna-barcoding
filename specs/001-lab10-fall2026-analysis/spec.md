# Feature Specification: Lab 10 analysis of the fall 2026 class reads

**Feature Branch**: `lab10-analysis`

**Created**: 2026-12-02

**Status**: Draft

**Input**: User description: "Lab 10 analysis of the fall 2026 class reads. The existing
pipeline (qc, frame, consensus, align, blast, zip) must run on this year's reads in
data/fall_2026/ as well as last year's data/class_reads/, without changing how the Lab 9
commands behave. Add a phylogenetic tree step (vendor and patch the 2025 tree code) that puts
every passing 2026 sample with the 46 reference sequences in one class tree. Improve trimming
using the PCR primers: each 2026 sample used either the Hoque mosquito primers or the Folmer
primers, listed per sample; keep the existing quality trimming, cut reads at the opposite
primer and trim the consensus to the region between the primers (vendor and patch the 2025
primer matcher, add Folmer). Samples with only a forward or only a reverse read must still be
analyzed, and wrongly paired reads must not be merged. Add scripts that pull the course image
on the UCR HPC and run the analysis inside it through the Slurm queue, reusing the lab's
existing pull and cache scripts, so the instructor can test exactly what students run. The
GitHub Codespace keeps working exactly as now. Everything runs inside the course image. Must
be ready and pushed before class on 2026-12-03."

## Clarifications

### Session 2026-12-02

- Q: Should last year's class reads also get primer trimming and the tree step, or stay exactly
  as in Lab 9? → A: They get both; the Lab 9 commands keep working, and the class reads'
  results change only by the new trimming, consensus rules and tree.
- Q: What is the HPC for? → A: Only for the instructor to develop and test the code on an
  interactive node, because the instructor's laptop is ARM; students run everything in the
  Codespace. The HPC scripts pull the course image with the lab's existing pull procedure and
  run commands inside it the way the Codespace does; no batch queue is needed.
- Q: How do students choose which reads are analyzed? → A: Two scripts. `run-analysis.sh`
  stays the script for last year's class reads, updated with the improved trimming and the
  tree step, so the instructor can first show last year's QC and tree; a separate Lab 10 script
  runs the same steps on the fall 2026 reads. Both call the same analysis modules, and each
  writes to its own results folder.
- Q: Where the forward and reverse reads disagree at one position, what base does the consensus
  use? → A: An IUPAC ambiguity code (for example A/G → R, C/T → Y), as sangeranalyseR's
  consensus does; recommended by the Codex review.
- Q: Which primers did last year's 15 class samples use? → A: All used the Hoque mosquito
  primers (AU-COI-F / AU-COI-R); source: the course instructor, 2026-12-02.

### Checklist review 2026-12-02

Resolutions of the requirements-quality checklist (Codex reviewer record
`reviews/20261202T205444Z-checklist-001-codex.json`):

- The Input paragraph's Slurm queue is superseded by the HPC clarification above; constitution
  1.1.0 says the same.
- The Lab 10 script also differs in its zip file name (FR-001).
- Reproducibility is promised within the same course image and fixed settings (FR-012).
- The 30-minute limit is measured on the default Codespace machine (SC-006).
- CZ1 example corrected after the plan review decoded its quality values: CZ1F fails QC
  (average 17), CZ1R_EMPTYWELL passes (average 38); CZ1 continues as a reverse single read under
  the unchanged QC rules (FR-004); the file label is shown as it is, not acted on.
- An NCBI outage keeps the Lab 9 behaviour and does not block the tree or the zip (Edge Cases).

### Owner request 2026-12-02 (during implementation)

- Q: One failed BLAST request makes the whole species step fail and a re-run sends every
  sample again. Can samples be searched one by one, each answer saved, the report built after,
  and only the failed samples sent again? → A: Yes (owner request; NCBI usage guidelines and
  Biopython 1.86 checked in research R12). Added as FR-023; the NCBI outage edge case updated.

## User Scenarios & Testing *(mandatory)*

### User Story 1 - Students analyze the fall 2026 reads in the Codespace (Priority: P1)

In Lab 10, after the instructor shows last year's results, a student opens the class Codespace,
runs the Lab 10 script on this year's reads, one step at a time or all at once, and opens a
report for each step: quality control, reading frame, consensus,
alignment, species identification, and the class tree. Every one of the 37 samples appears in
the reports, either with a result or with a plain reason why it has none.

**Why this priority**: this is the lab. Without it there is nothing to teach on 2026-12-03.

**Independent Test**: in a fresh Codespace, run the analysis on the fall 2026 reads and check
that each step writes its report and that every sample code in the sample sheet appears in the
quality report.

**Acceptance Scenarios**:

1. **Given** a fresh Codespace, **When** the student runs the Lab 10 script on the fall 2026
   reads, **Then** every step finishes and writes its report, in a results folder of its own
   with the same layout as Lab 9 plus a tree folder.
2. **Given** results from last year's reads in the Codespace, **When** the student runs the
   Lab 10 script, **Then** last year's results are left untouched and never used as input.
3. **Given** the fall 2026 reads, **When** the analysis runs, **Then** each read is trimmed with
   the primer set listed for its sample, and the quality report shows, for each read, the primer
   set used and whether the primer was found.
4. **Given** a sample with only one usable read (for example CZ1, whose forward read fails QC;
   its reverse read, labelled `EMPTYWELL` by the sequencing core, passes QC),
   **When** the consensus step runs, **Then** the sample still continues to alignment,
   identification and the tree, marked as a single-read sequence.
5. **Given** a forward and reverse read that do not agree (reads from different specimens),
   **When** the consensus step runs, **Then** they are not merged, the report says why, and the
   sample continues with its better read.

---

### User Story 2 - Class tree with the references (Priority: P1)

After alignment, the student runs the tree step and gets one tree that contains every passing
2026 sample and the 46 reference sequences, with support values, as an image and an HTML report
that explains how to read it.

**Why this priority**: the tree is the new content of Lab 10 and is how the class sees which
samples group with which species, including mislabeled tubes and failed controls.

**Independent Test**: run alignment then the tree step on the fall 2026 reads; check that the
tree contains every sample that reached alignment plus the 46 references, and that running it
twice gives the same tree and support values.

**Acceptance Scenarios**:

1. **Given** a finished alignment, **When** the tree step runs, **Then** it writes the tree
   file, a tree image, and an HTML report.
2. **Given** the same input, **When** the tree step runs twice, **Then** both runs give the same
   tree and support values.
3. **Given** samples of non-mosquito insects (Folmer primers), **When** the tree is drawn,
   **Then** they appear in the tree and are shown as class samples, not as an error.

---

### User Story 3 - Lab 9 commands keep working on last year's reads (Priority: P1)

A student or instructor who runs the Lab 9 commands on last year's class reads gets the same
command names, the same steps in the same order and the same report layout as before, now with
primer trimming, the new consensus rules and the tree step added.

**Why this priority**: the constitution requires that the Codespace and existing commands keep
working; the class reads are also the before/after check for every change.

**Independent Test**: run the test suite and the Lab 9 commands on the class reads before and
after the change; every command still works, and differences in results are explained by the
primer trimming, the consensus rules or the tree.

**Acceptance Scenarios**:

1. **Given** the current Codespace, **When** the analysis is run with no read-set choice,
   **Then** it analyzes last year's class reads with the Lab 9 command names and steps, plus the
   tree step.
2. **Given** an unknown step name, **When** either script is run, **Then** it stops with a
   plain message that lists the valid steps.

---

### User Story 4 - Instructor develops and tests on the HPC (Priority: P2)

The instructor's laptop cannot run the course image (ARM), so the code is developed and tested
on an interactive UCR HPC node. The instructor pulls the same course image the Codespace uses
with the lab's existing pull procedure, then runs the analysis or the test suite inside it,
with the repository mounted where the Codespace mounts it.

**Why this priority**: it is how the code is fixed and checked before class; it does not change
what students do.

**Independent Test**: on an interactive HPC node, run the pull script, then run the full
analysis and the test suite inside the image, and compare the list of result files with a
Codespace run of the same commit.

**Acceptance Scenarios**:

1. **Given** the HPC, **When** the instructor runs the pull script, **Then** the course image is
   saved as a container file, with its download cache and temporary files on /bigdata.
2. **Given** a pulled image, **When** the instructor runs a command through the run script,
   **Then** it runs inside the image with the repository checkout mounted at `/workspace`, and
   the output names the image and the commit.
3. **Given** the Codespace, **When** a student works, **Then** none of the HPC scripts are used
   or needed.

### Edge Cases

- A read whose opposite primer is not found (read stops before the primer, or too many
  mismatches): keep the quality-trimmed read and say so in the report.
- A primer found only inside the low-quality end: the quality trim decides; the report says the
  primer was not reached in good-quality sequence.
- Samples that were never sequenced (AM1, AM4 and SL5 in 2026) are not in the sample sheet and
  do not appear anywhere. A sample that is in the sheet but has no read files stays in the QC
  report as "no reads found", without stopping the run.
- A read file whose sample code is not in the sample sheet: the run stops before QC with a
  message naming the file and the sheet.
- A read that fails QC in both directions: the sample is listed in the QC report with the
  reason and does not continue.
- Positive controls (tube 1 of each set) that do not group with *Aedes aegypti*: shown as they
  are; the analysis does not correct labels.
- The online species search cannot reach NCBI, for some samples or all: the samples that got
  an answer keep it, the report is written with the others marked "no answer from NCBI", and
  the species step ends with its Lab 9 message (run blast again), which then sends only the
  samples without an answer (FR-023); the student can still run the tree and zip steps, which
  do not need it.
- Sample codes are used exactly as in the read file names (the sequencing core's "AU" label is
  the AM set, and stays AU).

## Requirements *(mandatory)*

### Functional Requirements

- **FR-001**: There MUST be two entry scripts with the same step names: `run-analysis.sh` for
  last year's class reads (`data/class_reads/`), and a Lab 10 script for this year's reads
  (`data/fall_2026/`). Both MUST call the same analysis modules; the Lab 10 script differs only
  in the read set, the sample sheet, the results folder and the zip file name it uses.
- **FR-002**: With no read set chosen, the analysis MUST run on the class reads with the Lab 9
  command names, steps and results folders, plus the tree step and its folder.
- **FR-003**: Each read set MUST have a sample sheet that gives the primer set of every sample;
  primer sequences MUST come from one primer file with their published sources.
- **FR-004**: The quality trimming and the QC pass/fail rules from Lab 9 MUST be kept, with the
  same documented settings.
- **FR-005**: After quality trimming, each read MUST be cut just before the reverse complement
  of the opposite primer of its sample's primer set, when that primer is found in the
  quality-trimmed read (allowing IUPAC codes and a documented number of mismatches); the primer
  itself is removed. A read does not contain its own sequencing primer, so its start is set by
  the quality trim.
- **FR-006**: Each sample sequence MUST span only the region between the two primers, primers
  excluded, wherever the reads reached a primer: for a pair, the forward read's cut at the
  reverse primer and the reverse read's cut at the forward primer become the two ends of the
  consensus; where a read did not reach its opposite primer, that end is the quality-trim end.
  The report MUST say, for each sample, which ends were set by a primer.
- **FR-007**: The QC and consensus reports MUST show, for each read, the primer set used, whether
  each primer was found, and where the sequence was cut.
- **FR-008**: A sample with only one passing read MUST continue through the pipeline as a
  single-read sequence, labeled as such in the reports.
- **FR-009**: The forward and reverse reads of a sample MUST be merged only when their overlap
  is at least a minimum length and their identity over that overlap is at least a threshold.
  Identity is counted over the overlapping columns only (overhanging ends excluded), with gaps
  counted as differences and ambiguity codes as matches when compatible. The minimum overlap and
  the threshold are named settings with their source. When a pair is rejected, the report MUST
  give the overlap and identity, and the sample MUST continue with the read that has more bases
  of quality 20 or higher after trimming (the forward read on a tie).
- **FR-010**: Where the forward and reverse reads of an accepted pair disagree at a position
  (two different A/C/G/T calls), the consensus MUST write the IUPAC ambiguity code for the two
  bases (A/G → R, C/T → Y, A/C → M, G/T → K, A/T → W, C/G → S), and the consensus report MUST
  give the number of ambiguity codes in each sample.
- **FR-011**: A tree step MUST build one tree from the alignment of all passing samples and the
  46 reference sequences, with support values, and write a tree file, a tree image, and an HTML
  report that explains how to read the tree.
- **FR-012**: The tree MUST be reproducible: the same alignment, run in the same course image
  with the fixed settings recorded in research.md (R7), gives the same tree and support values.
- **FR-013**: The tree step MUST reuse the 2025 course tree code, patched to remove values that
  were specific to the 2025 class.
- **FR-014**: The alignment report MUST show all sequences in the alignment, not only the first
  20.
- **FR-015**: The final zip MUST include the tree results and name the read set analyzed.
- **FR-016**: The species identification step MUST show, for each sample, the organism names of
  its top database matches exactly as named in the match records, with percent identity and
  coverage, for mosquitoes and non-mosquito insects alike; a sample with no match MUST be shown
  as "no match", not dropped. Name extraction MUST be tested against saved match records.
- **FR-017**: The HPC support MUST consist of two scripts, kept in the repository, for the
  instructor only: (a) one that pulls the course image used by the Codespace, adapted from the
  lab's existing pull procedure (aedes-haplotag `prefetch_images.sbatch` and `apptainer.sh`),
  with its cache and temporary files on /bigdata; and (b) one that runs a given command (by
  default the full analysis) inside that image with Apptainer, with the repository checkout
  mounted at `/workspace` and run from there, and that prints the image and the commit used.
- **FR-018**: The Codespace configuration and the course image MUST NOT change.
- **FR-019**: The test suite MUST cover both read sets, the new tree step, primer trimming and
  single-read samples, and MUST pass.
- **FR-020**: The README MUST explain how to choose the read set, the new tree step, and the HPC
  scripts.
- **FR-021**: Primer trimming and the tree step MUST apply to the class reads as well, using a
  sample sheet for the class reads that lists the Hoque primer set for all 15 samples and names
  its source. A read set without a sample sheet MUST run without primer trimming and say so in
  the QC report, as the constitution requires.
- **FR-022**: Each entry script MUST write to its own results folder and read its inputs only
  from that folder, so results from one read set are never used as input for the other.
- **FR-023**: The species identification step MUST search the samples one at a time and save
  each answer as soon as it arrives; one failed search MUST NOT stop the others; the report MUST
  be written for every sample, marking those without an answer; running the step again MUST
  reuse each saved answer whose sample sequence is unchanged and search only the others; the
  step MUST follow the NCBI usage guidelines on request spacing; it ends with the Lab 9 failure
  message when any sample has no answer.

### Key Entities

- **Read set**: a folder of Sanger read files from one class, with its own sample sheet.
- **Sample sheet**: one row per sample code with the primer set used.
- **Primer set**: a named forward and reverse primer pair (Hoque, Folmer) with sequences and
  citations.
- **Read**: one forward or reverse Sanger read of a sample, with quality values.
- **Sample sequence**: the consensus of a sample's two reads, or its single passing read.
- **Reference sequence**: one of the 46 published COI sequences used in alignment and the tree.
- **Class tree**: the tree of all sample sequences and references, with support values.

## Success Criteria *(mandatory)*

### Measurable Outcomes

- **SC-001**: All 37 fall 2026 samples appear in the QC report, each with a result or a stated
  reason.
- **SC-002**: Every 2026 sample with at least one passing read appears in the class tree.
- **SC-003**: Every Lab 9 command runs on the class reads without error, and every difference
  from the Lab 9 results is explained by primer trimming, the consensus rules or the tree.
- **SC-004**: Two runs of the tree step on the same alignment give the same tree and support
  values.
- **SC-005**: No sample sequence is made from two reads that the identity check rejected.
- **SC-006**: A full run on the fall 2026 reads in the Codespace finishes within one lab period
  (under 30 minutes, including the online species search), on the default Codespace machine
  (the devcontainer sets no machine requirement; GitHub's default is 2 cores and 8 GB).
- **SC-007**: On an interactive HPC node, the instructor needs two commands (pull, run) to run
  the full analysis or the test suite inside the image, and the analysis writes the same list of
  result files as a Codespace run of the same commit.
- **SC-008**: The full test suite passes in the course image.

## Assumptions

- Students run the analysis only in the GitHub Codespace, which already loads the course image;
  the HPC scripts are for the instructor's development and testing only, on an interactive node.
- Everything runs inside the published course image; nothing is installed on the host.
- The course image already contains the tools needed for the tree and the trimming, so it is not
  rebuilt.
- Sample codes and the primer set of each 2026 sample are as committed in
  `data/fall_2026/primers.tsv`; tube labels are not corrected by the analysis.
- The mismatch limit for primer matching and the identity threshold for pairing are set from the
  2025 course code and published sources, cited in the code and shown in the reports.
- The species search uses the online NCBI service, as in Lab 9.
- The work is merged and pushed before class on 2026-12-03, only when the owner asks.
