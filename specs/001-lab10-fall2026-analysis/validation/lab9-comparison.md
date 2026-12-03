# Lab 9 comparison: class reads before and after this feature (SC-003)

Baseline: `lab9-baseline/`, the outputs of the unchanged code (0dcb6b6) on `data/class_reads/`.
New: `./run-analysis.sh` qc to tree on the same reads, branch `lab10-analysis`, 2026-12-02, in the
course image (`hpc/run-in-container.sh`). The differences below were listed by
`compare_lab9.py` (run it to reproduce); each one is followed by the rule that explains it.

Result: **every difference is explained by a rule of this feature; none is unexplained.**

## 1. QC status (step 1)

No read changed status: the same 12 of 30 reads pass (`tests/test_pipeline.py`,
`test_class_read_outcome`). The pass/fail rule is unchanged.

## 2. Read length after QC (step 1)

| Read | Lab 9 | Now | Change | Rule |
|---|---|---|---|---|
| SMP02R_D01_009 | 684 | 633 | -51 | primer cut (found, 0 mismatches, cut at 659) |
| SMP04R_H01_001 | 691 | 647 | -44 | primer cut (found, 0 mismatches, cut at 660) |
| SMP06R_H03_017 | 757 | 641 | -116 | primer cut (found, 0 mismatches, cut at 656) |
| SMP10R_B01_013 | 728 | 640 | -88 | primer cut (found, 0 mismatches, cut at 655) |
| SMP14R_B02_014 | 690 | 645 | -45 | primer cut (found, 0 mismatches, cut at 654) |
| SMP15R_D02_010 | 713 | 643 | -70 | primer cut (found, 1 mismatch, cut at 657) |
| SMP02F, SMP03R, SMP04F, SMP06F, SMP13F, SMP15F | | | 0 | primer not found: the quality-trim end is kept (FR-006) |

Rule: research R3 as amended. The read is cut where the opposite primer's 3′ end begins: the first 15 bases
(`PRIMER_ANCHOR`) of its reverse complement, at most 1 mismatch (`PRIMER_MAX_MISMATCHES`).
Every changed read is the Lab 9 read with only its last bases removed ("new = old minus last
n bases" for all six); no base inside a read changed.

All six reverse reads had the forward-primer site; none of the six forward reads had the
reverse-primer site. The forward reads run off the end of the template within a few bases of
the primer and then read a poly-A tail, so the 15-base anchor is not complete (R3 amendment).
Those reads keep their Lab 9 end, as before.

## 3. Consensus (step 3)

| Sample | Lab 9 | Now | Rule |
|---|---|---|---|
| SMP02 | merged, 737 bases, "85.2% identity" | merged identity=98.6%, 691 bases, 2 IUPAC codes | R4, R5, primer clip |
| SMP04 | merged, 738 bases, "86.0%" | merged identity=98.4%, 698 bases, 1 IUPAC code | R4, R5, primer clip |
| SMP06 | merged, 819 bases, "77.4%" | merged identity=98.8%, 707 bases | R4, primer clip |
| SMP15 | merged, 763 bases, "83.2%" | merged identity=98.8%, 697 bases, 4 IUPAC codes | R4, R5, primer clip |
| SMP03 | no sequence | single read (reverse), 595 bases | R6 |
| SMP10 | no sequence | single read (reverse), 640 bases | R6 |
| SMP13 | no sequence | single read (forward), 687 bases | R6 |
| SMP14 | no sequence | single read (reverse), 645 bases | R6 |

- **Identity rose from 77-86% to 98-99%** with the same reads. Lab 9 divided the matches by
  every alignment column, including the ends where only one read has bases, so a long overhang
  lowered the number. Identity now counts only the overlap, the columns between the first and
  last where both reads have a base (R4). The reads did not change; the measure did.
- **Shorter merged sequences (-40 to -112 bases)**: the merged sequence is clipped at the primer
  boundaries (R5), so the run-off tail that Lab 9 kept is gone. In the comparison these show as
  gaps (50, 48, 114 and 72 columns).
- **IUPAC codes (2, 1, 0, 4)**: where the two reads disagree, Lab 9 took the forward read's base;
  the new code writes the IUPAC code for both bases (R5, owner's choice A). 4 of the compared
  columns are such codes.
- **Six other base differences**, each traced to a column:
  - SMP02 (3, columns 10, 13, 15) and SMP06 (2, columns 51, 58): at the start, where the Lab 9
    sequence begins with a run of T's (the reverse read's poly-A tail, reverse-complemented). The
    new sequence starts at the primer boundary; the comparison aligner pairs some removed T's
    with the first bases kept. Rule: primer clip (R5).
  - SMP15 (1, column 706 of 766): near the end of the overlap, where the reads disagree (the new
    sequence has W codes on both sides of it). The new merge aligns the two reads without a
    penalty for end gaps (R4), so the reads are paired differently there than in Lab 9.
- **Four new samples**: Lab 9 dropped a sample with only one passed read; it now continues as a
  single-read sequence labelled with its direction (R6, FR-009).

## 4. Alignment (step 4)

50 sequences → 54 (the four single-read samples, R6); aligned length 844 → 775 columns (the
primer clip removes the run-off tails that stretched the alignment). All 46 references are in
both.

## 5. Tree (step 6, new)

`results/tree/tree.treefile` and `tree_report.html` are new: 54 tips (46 references, 8 class
samples), IQ-TREE `-m MFP -B 1000 -T 1 --seed 1` (R7).

## 6. BLAST (step 5)

Not compared: BLAST asks NCBI over the internet, and the NCBI database changes, so its answers
are not a fixed baseline. The step's code changes (one search per sample, each answer saved,
re-run only what failed; research R12) are tested offline in `tests/test_blast_resume.py`.

## Time on the HPC (SC-006 estimate, T032)

Fresh copy of the branch files (tracked and new files only, no results), UCR HPC interactive node
r21 with 2 CPUs, 2026-12-02/03: `hpc/pull-image.sh` took 927 s; then
`hpc/run-in-container.sh ./lab10-analysis.sh` (all seven steps) took **1978 s (33 min)**, exit 0.

| Part | Time | Source |
|---|---|---|
| BLAST, 32 samples, no failures | 1735 s (29 min): about 54 s per search, as NCBI answered, plus the 10 s spacing NCBI asks for | `blast_results.json` `elapsed_time` |
| Tree (IQ-TREE, 78 sequences) | 109 s wall clock | `tree.iqtree` |
| QC, frame, consensus, alignment, zip | about 134 s | the rest |

Everything except BLAST takes about 4 minutes. BLAST time depends on how fast NCBI answers, so
the 30-minute target of SC-006 depends on NCBI on the day; in this run it was exceeded by about
3 minutes. The Codespace check (T033) measures it there.

Image: the SHA-256 recorded by `hpc/pull-image.sh` is that of the Apptainer image file, which is
rebuilt on every pull (its build-date label changes). Two pulls of the same `latest` tag on the
same day gave different file hashes (7192a400... and 5f32e241...) with the same base-image
digest. The record identifies the exact file a run used, not the registry image.
