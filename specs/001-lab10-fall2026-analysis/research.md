# Research: Lab 10 analysis of the fall 2026 class reads

Sources were read in the repository at 0dcb6b6, in the 2025 course repository
(`reference-repos/dna-barcoding-analysis` @ 652ab10), in `reference-repos/sangeranalyseR`,
`reference-repos/tracy`, and in aedes-haplotag @ 9fc4213.

## R1. Runtime: tools and versions in the course image

- Decision: use only what the image has. Versions recorded inside the image on 2026-12-02 with
  `hpc/run-in-container.sh` (image base digest `sha256:5330b40bf6e0abfc1a0c966dd02434778259eb4ba479a5ccb5536e86c38908b6`): Python 3.10.19,
  Biopython 1.86, toytree 3.0.10, matplotlib 3.10.8, IQ-TREE 3.0.1 (`/opt/conda/bin/iqtree`,
  also `iqtree3`; no `iqtree2`), MAFFT v7.526, `blastn` present. The tree step calls `iqtree`.
- Assumption: this release is validated with IQ-TREE 3.0.1. The image tag is `latest`; if a
  later pull reports another IQ-TREE version (`iqtree --version`), the tree step's tests and the
  two-run reproducibility check are repeated before class.
- Rationale: constitution II; `tests/test_container.py` pins the Dockerfile.
- Alternatives: rebuilding the image (rejected: forbidden and not needed; `container/Dockerfile`
  lines 104-134 list biopython, mafft, iqtree, toytree, rich).

## R2. Quality trimming and QC pass/fail

- Decision: keep the Lab 9 sliding window (Q20, window 10) and pass/fail rules unchanged.
- Rationale: same as sangeranalyseR's sliding-window method defaults (cutoff 20, window 10;
  `sangeranalyseR/R/MethodSangerRead.R:83-84`); constitution requires Lab 9 settings kept
  (spec FR-004).
- Alternatives: Mott trimming (sangeranalyseR default M1, Biopython `_abi_trim`) — rejected for
  this release to keep Lab 9 results comparable; can be a later feature.

## R3. Primer matching

- Decision: vendor `degenerate_match(primer, seq, max_mismatches=3)` with its IUPAC table from
  2025 `data/reference_sequences/trim_references_to_barcode.py` into `modules/primers/primers.py`;
  load primers from `data/primer_sequences.tsv` (Hoque and Folmer) and the primer set of each
  sample from the read set's `primers.tsv`. Search the quality-trimmed read for the reverse
  complement of the opposite primer; cut just before it (primer removed). Setting
  `PRIMER_MAX_MISMATCHES = 3`, source: the 2025 script's default (superseded by the amendment below).
- Rationale: vendor and patch (constitution IV); none of sangeranalyseR, Tracy or Biopython trims
  primers (research agent report), so the course's own matcher is the only existing code.
- Patches: Folmer primers from the data file instead of hard-coded Hoque; search returns the
  best (fewest mismatches, then leftmost) hit instead of the first hit; cut excludes the primer
  (2025 kept primers, lines 54-57).
- A read does not contain its own sequencing primer (it starts downstream of it), so only the
  opposite primer is searched.
- The cut uses only the quality-trimmed read. A second search with the same matcher on the
  original read tells the report whether the primer was in the discarded low-quality tail:
  `primer_status` is `found`, `low-quality end only` (spec Edge Cases) or `not found`.
- Amended during implementation (T018, 2026-12-02), after a run on the fall 2026 reads: the
  whole-primer rule (3 mismatches over 25-31 bases) found the primer in 10 of 56 passed reads.
  `validation/primer_sites.py` shows why: forward reads match the first 15 bases of the primer
  site exactly at base 658 (the Folmer barcode length), then run off the template into
  miscalled A's, often with high Phred values, so neither more mismatches nor masking low-quality
  bases fixes it. The primer is part of the PCR product, so the read differs from it only by
  sequencing errors. New rule: match only the primer's 3' end, the first `PRIMER_ANCHOR = 15`
  bases of its reverse complement as read, with at most `PRIMER_MAX_MISMATCHES = 1` (10 % of 15,
  rounded down; 10 % is cutadapt's default maximum error rate,
  https://cutadapt.readthedocs.io/en/stable/guide.html#error-tolerance). Result: 24 of 56 passed
  reads found, every cut at base 654-662; `validation/read_ends.py` shows the other forward reads
  turn into A's within 5-10 bases of the primer site, so they stay `not found` and keep their
  quality-trim end (FR-006).

## R4. Pairing and the identity check

- Decision: keep `pairwise2.align.globalms(f, r, 2, -1, -2, -1)` (existing) with the patch
  `penalize_end_gaps=False`, so overhanging read ends are not forced to align (overlap
  alignment). Align the complete reads after QC trimming and primer cutting: remove the
  existing shortcut that replaces both reads with their central 400 bases when either has more
  than 5 % N (`create_consensus.py:167-180`), because it checks and merges only the fragments and
  drops the rest of the sequence. The reads are at most about 700 bases, so full alignment is
  fast.
- Identity is computed over the overlap only: columns from the first to the last column where
  both reads have a base. Every column in that range counts. A column with a gap in one read
  is a difference; two bases match when their IUPAC base sets share a base (spec FR-009), so
  `N` (any base) matches every base (A vs R = match, A vs G = difference, R vs Y = difference,
  N vs C = match, N vs gap = difference). Examples for the tests: `ACGT`/`ACGT` = 100 %;
  `ACGT`/`ACGA` = 75 %; `ACRT`/`ACGT` = 100 %; `ACNT`/`ACGT` = 100 %; `AC-T` (gap inside
  overlap) = 75 %; threshold boundary: 100 overlap columns with 94 equal bases, 1 `N`/base and
  5 differences = 95 % (merged), with 6 differences = 94 % (rejected).
- Merge only if overlap ≥ `MIN_OVERLAP = 100` bp and identity ≥ `MIN_IDENTITY = 95` %. Both are
  labeled program choices: 100 bp is the existing minimum read length in the QC trim
  (`qc_chromatograms.py:283`); 95 % is far above sequencing error for two good Sanger reads of
  one amplicon and below the identity of different mosquito species.
- Class-read check (baseline run in the image, 2026-12-02): 12 of 30 reads pass the unchanged
  QC; SMP02, SMP04, SMP06 and SMP15 have both reads, SMP03, SMP10, SMP13 and SMP14 have one.
  Acceptance: those 4 pairs still merge; those 4 single-read samples now continue; QC pass/fail
  is unchanged (FR-004).
- Fallback when rejected: the read with more Q20 bases after trimming, forward on a tie. QC
  writes the count into each FASTA header (`q20=<n>`), so consensus needs no second input.
- Alternatives: the current identity over the whole alignment including overhangs
  (`create_consensus.py:195-198`) — rejected, it penalises unequal lengths and uses literal
  equality, so `R` vs `A` would count as a difference.

## R5. Consensus mismatch rule

- Decision: IUPAC code for two different A/C/G/T calls (owner decision, clarify session).
- Sources: DECIPHER `ConsensusSequence` used by sangeranalyseR writes the IUPAC code when two
  reads disagree (sangeranalyseR `R/UtilitiesFunc.R:122,560`, `R/Constructors.R:36,86-87`;
  https://rdrr.io/bioc/DECIPHER/man/ConsensusSequence.html). Tracy offers the same with
  `--iupac` (`tracy/src/consensus.h:96-172`). Phrap and Geneious's "highest quality" mode pick
  the higher-quality base instead (https://codoncode.com/support/phrap.doc.html); recorded as
  the alternative.
- Where one read has a base and the other a gap inside the overlap, keep the base (existing
  behavior); outside the overlap, the one read that covers it gives the base, except beyond a
  primer boundary (below).
- Primer boundaries in a merged pair (spec FR-006): the forward read is cut before the reverse
  primer at its 3' end, and the reverse read, once reverse-complemented, is cut after the
  forward primer at its 5' end. When the forward read's end is set by a primer
  (`cut_end` ≠ `none`), the consensus ends at the forward read's last aligned column; when the
  reverse read's end is set by a primer, the consensus starts at the reverse read's first
  aligned column. Bases of the other read beyond that column are dropped. With no primer
  boundary the consensus spans both reads, as now. Tests: zero, one (either side) and two
  boundaries; `ends_from_primer` reports `none`, `start`, `end` or `both`.

## R6. Single-read samples

- Decision: drop `--pairs-only` from `run-analysis.sh`; the consensus module already writes
  forward-only and reverse-complemented reverse-only reads (`create_consensus.py:753-780`).
  Label them `single read (forward|reverse)` in the FASTA description and report.
- The label follows the sample downstream (spec FR-008, "in the reports"): the consensus FASTA
  description carries it; the alignment report (`align_sequences.py:98-106` keeps only the ID
  today) and the species report (`identify_species.py:451-475` passes only ID and sequence)
  read the description of each sample and show `merged` or `single read` next to the sample;
  the tree report lists the single-read samples. References keep their own descriptions.

## R7. Tree step

- Decision: vendor 2025 `modules/04_phylogeny/build_tree.py` (840 lines) to
  `modules/phylogeny/build_tree.py`. Input `results/alignment/aligned_sequences.fasta`, output
  `results/tree/`. Patches: the image has IQ-TREE 3.0.1, so use the IQ-TREE 2/3 option names
  `-m MFP -B 1000 -T 1 --seed 1` in place of the 2025 `-bb 1000 -nt AUTO` with no seed (2025
  lines 66-72, 103-109); a fixed seed with one thread makes the tree file byte-identical on a rerun (measured 2026-12-02 with `validation/iqtree_repeat.sh`: with `-T 2` the last digits of branch lengths differ between runs)
  (http://www.iqtree.org/doc/Command-Reference); IQ-TREE's screen output goes to a log file
  (`results/tree/iqtree_run.log`) instead of the two pipes the 2025 Rich path opens and never
  reads while it waits (2025 lines 64-84), which can block IQ-TREE once a pipe fills; remove
  2025-specific text ("~79 bootstrap values for ~98
  nodes" line 742, "Step 4 of 5" line 524, links to scripts not in this repo lines 704-705); step
  badge "Step 6 of 7"; class samples labelled "class sample" whether mosquito or not; reference
  genus colours kept; support labels read from `node.support` (toytree 3 moves numeric
  internal labels from `node.name` to `node.support`, image
  `toytree/io/src/newick.py:477-480`; 2025 lines 352-369 read `node.name`), checked by a test
  that each support value lands on its split: labels are built as a list indexed by `node.idx`
  (the order toytree's drawing uses), not in `traverse()` order as 2025 lines 352-369 and 422
  do (https://eaton-lab.org/toytree/traversal/).
- Rooting: the tree is inferred and shown unrooted, with no outgroup, as the 2025 code draws it
  (radial layout, 2025 lines 389-407, 631); the report says the tree has no root.
- Rationale: vendor and patch; reproducibility (spec FR-012).
- Alternatives: R ape/ggtree (in the image but unused by the course code) — rejected.

## R7b. Settings shown in the reports (constitution IV)

- The QC report shows `PRIMER_ANCHOR` and `PRIMER_MAX_MISMATCHES` with their source (R3) next to
  the existing QC settings table (`settings_line_numbers`, `qc_chromatograms.py:37`); the
  consensus report shows `MIN_OVERLAP` and `MIN_IDENTITY` with their reasons; the tree report
  shows the IQ-TREE options (`-m MFP -B 1000 -T 1 --seed 1`) and what each does. Tests check that
  each setting's value appears in its report.

- Amendment (2026-12-02, during T024): toytree 3 guesses, tree by tree, whether the numbers on
  internal nodes are support values or node names. On the 8-sequence test tree it guessed support;
  on both class trees it guessed names, so `node.support` was empty and no value was drawn. The
  tree file is now read with `toytree.tree(path, internal_labels="support")`. The report reads
  ultrafast bootstrap with IQ-TREE's cut-off (95 or more; the 2025 text said 70, which is the
  classic bootstrap rule: https://iqtree.github.io/doc/Frequently-Asked-Questions) and no longer
  says the tree has a root. The 2025 tip colouring (any name that is not Genus_species_Accession
  is a class sample) is kept: it marks exactly the class samples on both read sets.

## R8. Two entry scripts without duplicated steps

- Decision: `run-analysis.sh` reads four settings with Lab 9 defaults: `READS_DIR`
  (`data/class_reads`), `SAMPLE_SHEET` (`$READS_DIR/primers.tsv`), `OUTPUT_DIR` (`results`),
  `ZIP_FILE` (`dna-barcoding-results.zip`). `lab10-analysis.sh` sets them to `data/fall_2026`,
  `data/fall_2026/primers.tsv`, `results_fall_2026`, `dna-barcoding-results-fall2026.zip` and
  `exec`s `run-analysis.sh "$@"`. Messages that name the command use the name of the script
  the student typed (`SCRIPT_NAME`).
- The completion screen and workflow come from `modules/pipeline_ui.py`, which hard-codes
  `results/` and lists five reports (`pipeline_ui.py:94-116, 266-274`). Patch it to take the
  results folder and the script name from `show_welcome.py --complete`, add the tree step to
  the workflow, and list the tree report; tests check both scripts' completion text.
- Rationale: owner chose two scripts; one copy of the step logic (software practice; Codex
  maintenance concern).

## R9. Species names from BLAST

- Decision: parse the organism from current NCBI hit titles (`Genus species ...`, no `gi|`
  prefix) and keep the 2025 fallback. Add query coverage: each hit keeps the top HSP's
  `query_start`, `query_end` and the query length; coverage = (query_end − query_start + 1) /
  query length × 100, shown next to identity for each top match. Existing hit records have
  identity and alignment length but no query span (`identify_species.py:74-85`) and the table
  shows identity and E-value only. Tests read a saved BLAST XML answer
  (`tests/data/blast_example.xml`) so they need no internet; a sample with no hits shows
  "no match".

## R12. Species search that resumes (FR-023)

- Today: `identify_species.py` already searches one sample at a time and saves each XML
  answer (`identify_species.py:58-110`), but any failure exits 1 for the step and a re-run
  searches every sample again.
- Sources checked (research agent, 2026-12-02; Biopython lines re-checked in the course image):
  - NCBI BLAST developer usage guidelines
    (https://blast.ncbi.nlm.nih.gov/doc/blast-help/developerinfo.html): "Do not contact the
    server more often than once every 10 seconds"; "Do not poll for any single RID more often
    than once a minute"; "Use the URL parameter email and tool"; searches over 100 in 24 h per
    user go to a slower queue.
  - Biopython 1.86 `Bio/Blast/NCBIWWW.py` in the image: `tool = "biopython"`, `email = None`
    (37-38); the first poll waits 20 s, then 60 s (258-271); the spacing is held in
    `qblast.previous` (299), so it covers one process only; after 600 s it only warns (273-274),
    there is no time limit; submission errors raise `ValueError`, network errors `urllib` errors.
  - The BLAST XML holds the query name and length but not the query sequence (Biopython parser
    reads query-ID, query-def, query-len), so a saved answer cannot show by itself which
    sequence it answered.
- Decision:
  - Each answer is saved as `<sample>.xml` with `<sample>.json` beside it, holding the SHA-256
    of the exact query sequence, the search settings and the SHA-256 of the XML file itself.
    Saving order: delete the old `.json`, write the XML to a temporary file, check that
    `NCBIXML.read` parses it and its query length equals the sequence length, rename it to
    `<sample>.xml`, then write the `.json` (also via a temporary file). A stop at any point
    leaves either no `.json` or a `.json` whose XML checksum does not match, so the sample is
    searched again.
  - A re-run reuses a saved answer, including a "no match" answer, when the `.json` exists, the
    XML's SHA-256 equals the one recorded, the query SHA-256 and settings equal the current
    ones, and the XML parses with the right query length; every other sample is searched. Saved
    answers of samples that no longer exist are not shown.
  - Spacing of every contact with NCBI: before each submission the step waits until
    `BLAST_SPACING = 10` s (NCBI guideline) have passed since its last contact, and it sets
    `NCBIWWW.qblast.previous` to the submission time, so Biopython's own wait (20 s before the
    first status check, 60 s after, measured from `qblast.previous`, `NCBIWWW.py:258-271`)
    applies from the first check of every search; Biopython updates `qblast.previous` at each
    check, and the step uses it as its last contact. A fresh process otherwise starts with
    `qblast.previous = 0` and would check at once.
  - Retry and time settings (named in the file, shown in the report's settings box,
    constitution IV): `BLAST_ATTEMPTS = 2` (program choice: one retry covers a brief network or
    NCBI error without doubling the class's load on NCBI), `BLAST_RETRY_PAUSE = 30` s (program
    choice: longer than the NCBI spacing rule, gives a brief error time to clear),
    `BLAST_TIME_LIMIT = 600` s per attempt (Biopython's own warning point, `NCBIWWW.py:273-274`;
    Biopython has no limit; the limit uses `signal.alarm`, Linux main thread, as in the
    Codespace and the image). Biopython's
    `NCBIWWW.tool` is set to `ENTM201L-dna-barcoding`. Amended 2026-12-03 (owner's choice): the
    contact email NCBI asks for is read from the `NCBI_EMAIL` environment variable and sent as
    `NCBIWWW.email` when set; it is not written in the repository, which is public. Unset, no
    email is sent. `hpc/run-in-container.sh` passes `NCBI_EMAIL` into the image (`--cleanenv`
    drops the host environment otherwise).
  - A failed sample is recorded and the loop continues. The report and `blast_results.json`
    list every sample: answer (new or reused), "no match", or "no answer from NCBI" with the
    reason. If any sample has no answer the step prints how many and the Lab 9 message (run
    blast again; only those samples are sent) and exits 1, after writing the report.
- Rationale: owner request; keeps the Lab 9 stop so the step is never reported complete with
  missing answers; follows the NCBI spacing rule; a changed consensus sequence is searched again.
- Alternatives: `blastn -remote` (BLAST+) uses the same NCBI service and is not in the image
  (FR-018) — rejected. Pre-running BLAST for the class (the guidelines suggest off-peak hours
  over 50 searches) — left to the instructor; not part of the student command.
- Tests (no internet): `qblast` replaced by a stub that answers with the saved
  `tests/data/blast_example.xml`, a saved no-hit answer, or raises; check that a failure leaves
  the other samples answered, the report lists the failed sample, exit is 1; when the stub is
  called for the second sample, the first sample's `.xml` and `.json` are already saved; a
  second run calls the stub only for the failed sample (a saved no-match answer is not sent
  again); a changed sequence, a truncated XML and an XML whose checksum differs from its
  `.json` are searched again; with `BLAST_SPACING` set small, the stub sees
  `qblast.previous` set to the submission time and calls spaced by at least `BLAST_SPACING`;
  the report shows the BLAST settings.

## R10. Alignment report

- Decision: show all sequences (remove the 20-sequence cap, `align_sequences.py:27,195`).

## R11. HPC development scripts

- Decision: `hpc/pull-image.sh` adapted from aedes-haplotag `workflow/scripts/apptainer.sh`
  (`aht_apptainer_env`) and `prefetch_images.sbatch` lines 60-63 (pull `--disable-cache` to a
  temporary file, check, move); `hpc/run-in-container.sh` from the same helper and
  `run_workflow.sbatch` line 94 (`--cleanenv`, explicit binds), with the checkout bound at
  `/workspace` (`.devcontainer/devcontainer.json:4`). Image and temporary files under
  `.apptainer/` in the checkout on /bigdata (ignored by git). Interactive node, no Slurm header.
- Image identity in every run: the SIF's label `org.opencontainers.image.base.digest` is the
  base image's digest, not this image's, so it does not identify the course image. The pull
  script writes the SHA-256 of the pulled SIF and the pull time to
  `.apptainer/dna-barcoding-analysis.sif.sha256`; the run script prints that SHA-256 and the
  commit before every command and refuses to run if the file is missing or does not match the
  SIF (checked with `sha256sum -c`).
