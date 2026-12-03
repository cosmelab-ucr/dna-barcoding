<div align="center">

# 🧬 DNA Barcoding Analysis

### From Sanger Reads to a Species Name, One Step at a Time

![Course](https://img.shields.io/badge/course-ENTM201L-bd93f9?style=flat-square&labelColor=282a36)
![Lab](https://img.shields.io/badge/lab-9_and_10-ff79c6?style=flat-square&labelColor=282a36)
![Codespaces](https://img.shields.io/badge/Codespaces-ready-50fa7b?style=flat-square&labelColor=282a36)
![License](https://img.shields.io/badge/license-MIT-8be9fd?style=flat-square&labelColor=282a36)

[Open the Codespace](#-open-the-codespace) · [View Your Reports](#-view-your-reports) · [Terminal Basics](#-terminal-basics) · [The Steps](#-the-seven-steps) · [Lab 10](#-lab-10-the-fall-2026-reads) · [Your Container](#-the-container-you-work-in)

</div>

---

## 🎯 Overview

This repository analyzes class Sanger reads (`.ab1` files) of the COI barcode, from the raw trace to a species name and a tree. You run every step yourself in a GitHub Codespace, with one short command per step, and each step writes an HTML report you can open and read.

There are two sets of reads, each with its own command and results folder:

| Read set | Command | Results folder |
|----------|---------|----------------|
| Last year's class reads (`data/class_reads/`, mosquitoes, Lab 9) | `./run-analysis.sh` | `results/` |
| This fall's class reads (`data/fall_2026/`, mosquitoes and other insects, Lab 10) | `./lab10-analysis.sh` | `results_fall_2026/` |

Both commands run the same seven steps; see [Lab 10](#-lab-10-the-fall-2026-reads).

```
Institution       University of California, Riverside
Course            ENTM201L, Molecular Biology Laboratory
Users             No coding experience needed
Where it runs     GitHub Codespaces (nothing to install)
Instructor        Luciano Veiga Cosme, Department of Entomology
```

| Step | Command | What you learn | Reading |
|------|---------|----------------|---------|
| 1 | `./run-analysis.sh qc` | Is the trace good enough? | Reading a Sanger trace |
| 2 | `./run-analysis.sh frame` | Does the read code for a protein? | Reading a Sanger trace |
| 3 | `./run-analysis.sh consensus` | Forward and reverse into one sequence | Lining up sequences |
| 4 | `./run-analysis.sh align` | Your sequences next to known species | Lining up sequences |
| 5 | `./run-analysis.sh blast` | Which species is it? | Lining up sequences |
| 6 | `./run-analysis.sh tree` | Which known species does each sample group with? | Reading a tree |
| 7 | `./run-analysis.sh zip` | Take all your results home in one file | |
| | `git log --oneline` | Where every change is recorded | Analysis you can repeat |
| | `container/Dockerfile` | The computer your analysis runs on | Analysis you can repeat |

---

## 🚀 Open the Codespace

**Fastest:** open https://codespaces.new/cosmelab-ucr/dna-barcoding and click **Create codespace**.

**Step by step:**

1. Go to the repository page on GitHub
2. Look for the green **"<> Code"** button near the top right of the page
3. Click it to open a dropdown menu
4. You'll see two tabs, **"Local"** and **"Codespaces"**: click **"Codespaces"**
5. Click the green **"Create codespace on main"** button
6. Wait while GitHub opens your environment (you'll see a loading screen)
7. When ready, you'll see VS Code in your browser with a terminal at the bottom

```
┌─────────────────────────────────────────────────────────────┐
│  [Repository Name]                                          │
│                                                             │
│  ┌──────────────────────────────────────┐                   │
│  │  <> Code ▼  │  (green button)        │   ← CLICK HERE    │
│  └──────────────────────────────────────┘                   │
│                                                             │
│  ┌──────────────────────────────────────┐                   │
│  │  Local    │  Codespaces              │   ← SELECT TAB    │
│  ├──────────────────────────────────────┤                   │
│  │                                      │                   │
│  │  ┌────────────────────────────────┐  │                   │
│  │  │ + Create codespace on main     │  │   ← CLICK THIS    │
│  │  └────────────────────────────────┘  │                   │
│  │                                      │                   │
│  └──────────────────────────────────────┘                   │
└─────────────────────────────────────────────────────────────┘
```

> [!TIP]
> **Stopping and coming back.** Closing the browser tab does not stop the Codespace; by default it stops by itself after 30 minutes without use. To stop it now, go to github.com/codespaces, click **...** next to it and choose **Stop codespace**. Click its name there to open it again, with all your files. By default GitHub deletes a Codespace that has been stopped and unused for 30 days, so download your results with step 7. Source: [GitHub Docs, the codespace lifecycle](https://docs.github.com/en/codespaces/about-codespaces/understanding-the-codespace-lifecycle).

---

## 🔎 View Your Reports

Each step writes an HTML report. Clicking it in the file list shows its code, not the page. To see it as a web page:

1. Open a second terminal: click the **+** at the top right of the terminal panel
2. In the new terminal, type:

```bash
python3 -m http.server 8000 -d results
```

   For the Lab 10 reads, serve their folder instead: `python3 -m http.server 8000 -d results_fall_2026`

3. A message appears at the bottom right: click **Open in Browser**. If you miss it, open the **PORTS** tab next to the terminal and click the globe icon on port 8000
4. A new browser tab lists the result folders. Click a folder, then its `.html` report
5. After the next step, refresh that browser tab to see the new report

> [!NOTE]
> Leave that second terminal running and type the steps in the first one. **Ctrl+C** in the second terminal stops the report server.

---

## 💻 Terminal Basics

The **terminal** is the panel at the bottom of the Codespace. You type a command, press **Enter**, and the computer answers with text. The line where you type is the **prompt**.

| Command | What it does | Try it |
|---------|--------------|--------|
| `pwd` | Print the folder you are in ("print working directory") | `pwd` |
| `ls` | List what is in this folder | `ls` |
| `ls data` | List what is in another folder | `ls data/class_reads` |
| `cd folder` | Move into a folder | `cd data` |
| `cd ..` | Move up one folder | `cd ..` |
| `./script.sh` | Run a script in this folder (`./` means "here") | `./run-analysis.sh qc` |

**Paths:** `results/qc/qc_report.html` means the file `qc_report.html` inside the folder `qc` inside the folder `results`. Every command in this guide is run from the repository folder, the one you are in when the Codespace opens. If you get lost, `cd /workspace` takes you back.

**Shortcuts that save typing:**

| Key | What it does |
|-----|--------------|
| **Tab** | Completes a file or folder name. Type `./run` and press Tab. |
| **↑** (up arrow) | Brings back your last command, so you can run it again |
| **Ctrl+C** | Stops a command that is running |
| **Ctrl+L** | Clears the screen |

**Reading errors:** `No such file or directory` means the name is misspelled or you are in a different folder; run `pwd` and `ls` to check. Names are case sensitive: `Results` is not `results`.

> [!CAUTION]
> **There is no recycle bin.** A file deleted in the terminal is gone. Nothing in the steps deletes your files.

---

## 🧬 The Seven Steps

Run the steps in order. Each step reads what the step before it wrote, and prints its banner, a summary and the path of its report. To run all seven in a row, type `./run-analysis.sh` with no step name. The commands below use `./run-analysis.sh` (last year's reads, `results/`); for this fall's reads type `./lab10-analysis.sh` instead, and the results go to `results_fall_2026/`.

```mermaid
flowchart LR
    A[".ab1 reads"] --> B["1 QC"] --> C["2 FRAME"] --> D["3 CONSENSUS"] --> E["4 ALIGN"]
    E --> F["5 BLAST"] --> G["species name"]
    E --> T["6 TREE"] --> R["closest known species"]
    F --> H["7 ZIP"]
    T --> H
    classDef reads fill:#44475a,stroke:#f8f8f2,color:#f8f8f2
    classDef step fill:#bd93f9,stroke:#282a36,color:#282a36
    classDef name fill:#50fa7b,stroke:#282a36,color:#282a36
    classDef zip fill:#8be9fd,stroke:#282a36,color:#282a36
    class A reads
    class B,C,D,E,F,T step
    class G,R name
    class H zip
```

If you run a step too early, it tells you which step to run first, for example: `Run ./run-analysis.sh qc first.`

<details>
<summary><strong>Step 1: Quality Control</strong> <code>./run-analysis.sh qc</code></summary>

<br>

**What it does:**
- Reads every `.ab1` file in `data/class_reads/`
- Scores every base with its Phred quality value
- Trims the low quality ends of each read (shaded grey on the trace)
- Passes or fails each read with this program's settings: a read fails if its average quality is below 20, or if fewer than 80% of its bases have quality 20 or more. The report shows the line of `modules/quality_control/qc_chromatograms.py` that holds each setting.
- Cuts each passed read where the other PCR primer begins, when the read reaches it: the primer is not part of the specimen's DNA. Each read set's `primers.tsv` says which primer pair each sample used (`data/primer_sequences.tsv` holds the sequences). The program looks for the first 15 bases of the primer's binding site with at most 1 mismatch; when it is not found, the read keeps its quality-trimmed end. The report shows, for each read, whether the primer was found and where the read was cut.
- Shows a **Trace problems** page: real examples from the class reads of what a bad trace looks like

**Output:** `results/qc/`
- `qc_report.html`: the quality report with every trace and the primer of each read
- `passed_sequences.fasta`: the trimmed reads that passed
- `qc_samples.json`: each sample, its primer pair and its read files (or that none were found)

**Why it matters:** a species name is only as good as the read it came from.

</details>

<details>
<summary><strong>Step 2: Reading Frame and Stop Codons</strong> <code>./run-analysis.sh frame</code></summary>

<br>

**What it does:**
- Turns each reverse read around (reverse complement) so every read runs the same way
- Translates each passing read in its three reading frames with the invertebrate mitochondrial code (table 5), where TAA and TAG are stop codons
- Finds the frame with no stop codon, and flags a read that has a stop codon in every frame

**Output:** `results/frame/`
- `frame_report.html`: the bases in groups of three with the amino acid under each, stops in red
- `frame_results.json`: the best frame and the stop positions of each read

**Why it matters:** COI codes for a protein, so a real COI read has one open frame. A stop in every frame points to a read error or a NUMT (a nuclear copy of the mitochondrial gene).

</details>

<details>
<summary><strong>Step 3: Consensus Sequences</strong> <code>./run-analysis.sh consensus</code></summary>

<br>

**What it does:**
- Pairs the forward (F) and reverse (R) read of each sample
- Reverse complements the R read and aligns it to the F read
- Merges the two reads only if they overlap by at least 100 bases and agree at 95% or more of the overlap. Where they differ, it writes the IUPAC code for both bases (for example `R` for A or G), so the disagreement stays visible
- A sample with only one good read, or whose two reads do not agree, keeps one read, labelled `single read (forward)` or `single read (reverse)`

**Output:** `results/consensus/`
- `consensus_sequences.fasta`: one sequence per sample (named as in the read files, such as `SMP02` or `AU2`), with how it was made: `merged identity=98.6%` or `single read (reverse)`
- `consensus_report.html`: the two reads lined up, base by base, with the overlap and identity of each pair

**Why it matters:** two reads of the same DNA from opposite ends check each other. A single read has no such check, so treat its species name with more care.

</details>

<details>
<summary><strong>Step 4: Alignment</strong> <code>./run-analysis.sh align</code></summary>

<br>

**What it does:**
- Adds your consensus sequences to the reference sequences in `data/reference_sequences/socal_mosquitoes.fasta`
- Aligns them all with MAFFT; MAFFT's own messages show while it works

**Output:** `results/alignment/`
- `aligned_sequences.fasta`: every sequence with gaps added so the columns line up
- `alignment_report.html`: a colored view of the alignment

**Why it matters:** lined up next to known species, your sequences show where they match and where they differ.

</details>

<details>
<summary><strong>Step 5: Species Identification (BLAST)</strong> <code>./run-analysis.sh blast</code></summary>

<br>

**What it does:**
- Sends each consensus sequence to NCBI BLAST, which searches GenBank, one sample at a time, about 10 seconds apart as NCBI asks
- Saves each answer as soon as it arrives. If NCBI does not answer for a sample, the others still run; type the command again and it searches only the samples that have no answer, reusing the saved ones
- Lists the top 5 hits for each sample in BLAST's own order, with the species name, percent identity, how much of your sequence the hit covers (coverage) and E-value

**Output:** `results/blast/`
- `blast_report.html`: the hits for every sample
- one `.xml` file per sample: the BLAST answer as NCBI sent it, and a `.json` file recording what was searched
- `blast_results.json`: every sample's hits in one file

**Why it matters:** BLAST ranks hits by score, so read every hit, not only the first, and check identity and coverage together before naming a species.

</details>

<details>
<summary><strong>Step 6: Phylogenetic Tree</strong> <code>./run-analysis.sh tree</code></summary>

<br>

**What it does:**
- Builds a maximum likelihood tree from the step 4 alignment (your samples and the reference mosquitoes) with IQ-TREE, which first picks the model of DNA change that fits best
- Measures support for each group with 1000 ultrafast bootstrap replicates
- Draws the tree in three layouts, your samples in red, references coloured by genus

**Output:** `results/tree/`
- `tree_report.html`: the tree pictures, the settings and what each means, and which samples come from a single read
- `tree.treefile`: the tree in Newick format (opens in FigTree)
- `tree.png`, `tree_rectangular.svg` / `.pdf` and the other layouts: the pictures

**How to read the tree:**
- A sample that groups with one reference species, with high support, is probably that species
- Support values are on the branches; with ultrafast bootstrap, trust a group at 95 or more
- The tree has no root: it shows which sequences group together, not which lineage is older
- A sample far from every reference (a long branch on its own) may not be a mosquito: compare with its BLAST result

**Why it matters:** BLAST compares your sequence with GenBank one hit at a time; the tree shows all your samples and the known species together.

</details>

<details>
<summary><strong>Step 7: Download Your Results</strong> <code>./run-analysis.sh zip</code></summary>

<br>

**What it does:**
- Packs the whole `results/` folder and a short `README.txt` into one file, `dna-barcoding-results.zip` (for Lab 10: `results_fall_2026/` into `dna-barcoding-results-fall2026.zip`)
- `README.txt` lists every report and what it shows

**To download:** in the file list on the left, right-click the zip file and choose **Download**. Unzip it on your computer and double click any report: it opens in your browser, without internet.

**Why it matters:** your results stay with you after the Codespace is gone.

</details>

### 📋 Command Reference

| Command | Reads | Writes |
|---------|-------|--------|
| `./run-analysis.sh qc` | `data/class_reads/*.ab1` | `results/qc/` |
| `./run-analysis.sh frame` | `results/qc/passed_sequences.fasta` | `results/frame/` |
| `./run-analysis.sh consensus` | `results/qc/passed_sequences.fasta` | `results/consensus/` |
| `./run-analysis.sh align` | `results/consensus/consensus_sequences.fasta` | `results/alignment/` |
| `./run-analysis.sh blast` | `results/consensus/consensus_sequences.fasta` | `results/blast/` |
| `./run-analysis.sh tree` | `results/alignment/aligned_sequences.fasta` | `results/tree/` |
| `./run-analysis.sh zip` | `results/` | `dna-barcoding-results.zip` |
| `./run-analysis.sh` | all of the above | all of the above |

`./lab10-analysis.sh` takes the same step names, reads `data/fall_2026/` and writes `results_fall_2026/` and `dna-barcoding-results-fall2026.zip`.

---

## 🦟 Lab 10: the Fall 2026 Reads

This fall's class reads are in `data/fall_2026/`: 74 reads, a forward and a reverse read for each of 37 samples. Some samples are mosquitoes, amplified with the Hoque primers (AU-COI-F and AU-COI-R); the others are different insects, amplified with the Folmer primers (LCO1490 and HCO2198). `data/fall_2026/primers.tsv` says which pair each sample used, and step 1 cuts each read at its own pair's primer.

Run the steps in order, one command each:

| Step | Command | What it does | Results |
|------|---------|--------------|---------|
| 1 | `./lab10-analysis.sh qc` | Checks each trace and cuts off the primers | `results_fall_2026/qc/` |
| 2 | `./lab10-analysis.sh frame` | Checks the reading frame and stop codons | `results_fall_2026/frame/` |
| 3 | `./lab10-analysis.sh consensus` | Joins forward and reverse into one sequence | `results_fall_2026/consensus/` |
| 4 | `./lab10-analysis.sh align` | Lines up your sequences with known species | `results_fall_2026/alignment/` |
| 5 | `./lab10-analysis.sh blast` | Finds the closest species at NCBI | `results_fall_2026/blast/` |
| 6 | `./lab10-analysis.sh tree` | Builds the tree | `results_fall_2026/tree/` |
| 7 | `./lab10-analysis.sh zip` | Packs all results into one file | `dna-barcoding-results-fall2026.zip` |

`./lab10-analysis.sh` with no step name runs all seven in a row.

Your results go to `results_fall_2026/`, so last year's results in `results/` stay as they are.

The reference sequences in the tree are all mosquitoes. A sample that is not a mosquito will not group with any of them: use its BLAST result, and its long branch in the tree, to see what it is closest to.

---

## 📜 Every Change Is Recorded

This repository started from the 2025 version of this analysis. Every change since then is a **commit**: a saved snapshot with a message saying what changed and why. To see them, newest first:

```bash
git log --oneline
```

Each line is one commit: a short ID and its message. To see what one commit changed, use its ID:

```bash
git show 3d41693 --stat
```

Press **q** to leave the list.

---

## 📦 The Container You Work In

A **container** is a packaged computer: the operating system, the programs and their versions, ready to run the same way for everyone. An **image** is the saved, ready made copy of that computer that a container starts from; your Codespace starts from one.

1. Open `.devcontainer/devcontainer.json`. The `"image"` line names the image your Codespace uses: `ghcr.io/cosmelab/dna-barcoding-analysis:latest`.
2. Open `container/Dockerfile`, the recipe that image was made from:
   - line 1 (`FROM`): the base system it starts from
   - lines 104 to 109: the sequence tools installed with micromamba: MAFFT (step 4), IQ-TREE (step 6) and BLAST (step 5)
   - lines 124 to 128: toytree, which draws the tree (step 6), and Rich, which colours the terminal
   - lines 131 to 139: the Python packages, including Biopython (steps 1 to 3)
   - line 181 (`WORKDIR`): the folder you work in, `/workspace`
3. Ask the container which versions it has:

```bash
mafft --version
iqtree --version
python3 -c "import Bio; print(Bio.__version__)"
```

The same recipe gives the same tools, so the same reads give the same results.

---

## 📂 Repository Structure

```
dna-barcoding/
├── run-analysis.sh              # one command per step (last year's reads)
├── lab10-analysis.sh            # the same steps on this fall's reads
├── data/
│   ├── class_reads/             # last year's .ab1 reads (SMP01F_..., SMP01R_...) and primers.tsv
│   ├── fall_2026/               # this fall's .ab1 reads and primers.tsv
│   ├── primer_sequences.tsv     # the Hoque and Folmer primer sequences
│   ├── reference_sequences/     # known mosquito COI sequences (see its README)
│   └── trace_examples.tsv       # the trace problems shown in step 1
├── modules/                     # the Python programs behind each step
│   ├── quality_control/
│   ├── primers/                 # reads primers.tsv and finds the primer in a read
│   ├── reading_frame/
│   ├── consensus/
│   ├── alignment/
│   ├── identification/
│   ├── phylogeny/               # step 6, the tree
│   └── styles/                  # report colors
├── container/Dockerfile         # how the image was made
├── .devcontainer/               # which image the Codespace uses
├── hpc/                         # instructor only: run the image on the UCR HPC
├── tests/                       # checks that each step works
├── specs/                       # the plan and checks behind each change
├── results/                     # created when you run ./run-analysis.sh
├── results_fall_2026/           # created when you run ./lab10-analysis.sh
└── dna-barcoding-results.zip    # created by step 7, to download
```

---

## 🛠️ What's Included

### 🔬 Bioinformatics Tools

- **Biopython**: reads the `.ab1` traces, translates, pairs and aligns reads
- **MAFFT**: multiple sequence alignment
- **BLAST**: species identification against NCBI GenBank
- **IQ-TREE**: maximum likelihood tree with model selection and ultrafast bootstrap
- **toytree**: draws the tree

### 🎨 Interactive HTML Reports

- Quality control report with a trace viewer, the primer of each read and the trace problems page
- Reading frame report with codons and stop codons
- Consensus report (F and R reads lined up)
- Alignment report (colored by how many sequences share each base)
- BLAST report (top hits for each sample)
- Tree report (the tree in three layouts, with support values)

### 🦟 Reference Dataset

- 46 COI sequences of 34 mosquito organisms in 7 genera
- From Hoque et al. 2022 (Tables 2 and 3), downloaded from GenBank
- How the file was made and its limits: `data/reference_sequences/README.md`

---

## 🎓 Learning Outcomes

After the seven steps, you will be able to:

- **Read a Sanger trace** and say why a read passed or failed
- **Explain why the primer is cut** from a read
- **Find the reading frame** of a COI read and explain a stop codon
- **Explain a consensus sequence** and why F and R reads matter
- **Read an alignment** of your sequences with known species
- **Weigh BLAST hits** by percent identity and coverage before naming a species
- **Read a tree**: which known species a sample groups with, and how well supported that group is
- **Find the record** of every change, and the computer the analysis ran on
- **Use the terminal** with confidence

---

## 🩺 Troubleshooting

<details>
<summary><strong>Analysis Issues</strong></summary>

<br>

**`Run ./run-analysis.sh qc first.`**
- The step needs the output of an earlier step. Run the step it names, then try again.

**`Unknown step`**
- Check the spelling: the steps are `qc`, `frame`, `consensus`, `align`, `blast`, `tree` and `zip`.

**No sequences pass QC**
- Open `results/qc/qc_report.html` and read the fail reason of each read.

**A read is flagged in step 2**
- Every frame has a stop codon. Look at its trace in step 1: a read error near the stop is the usual cause.

**`NCBI BLAST did not answer`**
- NCBI is busy or down for some samples; the report marks them "no answer from NCBI". Run the same command again (`./run-analysis.sh blast` or `./lab10-analysis.sh blast`): it searches only those samples and reuses every saved answer.
- If NCBI stays down, wait and try later. Steps 6 and 7 do not need BLAST, so you can run them meanwhile.

**The tree step takes a few minutes**
- IQ-TREE tests many models and runs 1000 bootstrap replicates. Wait for `Step 6 complete`.

**BLAST returns no hits**
- The sequence may be contamination or very poor quality. Check its trace in step 1 and its frame in step 2.

</details>

<details>
<summary><strong>Codespace Issues</strong></summary>

<br>

**I can't see my results**
- Click the 🔄 refresh icon in the Explorer panel.

**A command does not stop**
- Press **Ctrl+C**.

**I am in the wrong folder**
- `cd /workspace` takes you back to the repository folder.

**The report shows code, not a page**
- Open it through the report server: see [View Your Reports](#-view-your-reports).

</details>

---

## 🧑‍🏫 For the Instructor: Running on the UCR HPC

Students use the Codespace. To develop and test on the HPC, on an interactive node (2 CPU, 16 GB; no Slurm), from the repository folder:

```bash
hpc/pull-image.sh                                          # once: pulls the Codespace image
hpc/run-in-container.sh ./lab10-analysis.sh                # any command, inside the image
hpc/run-in-container.sh python3 -m unittest discover -s tests -v
NCBI_EMAIL=you@ucr.edu hpc/run-in-container.sh ./lab10-analysis.sh   # BLAST tells NCBI who to contact
```

`hpc/pull-image.sh` records the image's SHA-256 in `.apptainer/dna-barcoding-analysis.sif.sha256`; `hpc/run-in-container.sh` checks the image against it and prints it with the commit on every run. Both scripts are adapted from aedes-haplotag (commit 9fc4213); their header comments name the source files.

---

## 📚 Citation

**Reference sequences and the Hoque primers:**
> Hoque MM, Valentine MJ, Kelly PJ, et al. Modification of the Folmer primers for the cytochrome c oxidase gene facilitates identification of mosquitoes. *Parasites Vectors*. 2022;15:437. [doi:10.1186/s13071-022-05494-2](https://doi.org/10.1186/s13071-022-05494-2)

**The Folmer primers:**
> Folmer O, Black M, Hoeh W, Lutz R, Vrijenhoek R. DNA primers for amplification of mitochondrial cytochrome c oxidase subunit I from diverse metazoan invertebrates. *Molecular Marine Biology and Biotechnology*. 1994;3:294-299.

**The tree (IQ-TREE, ModelFinder, ultrafast bootstrap):**
> Minh BQ, Schmidt HA, Chernomor O, et al. IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. *Mol Biol Evol*. 2020;37:1530-1534. [doi:10.1093/molbev/msaa015](https://doi.org/10.1093/molbev/msaa015)
>
> Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS. ModelFinder: fast model selection for accurate phylogenetic estimates. *Nat Methods*. 2017;14:587-589. [doi:10.1038/nmeth.4285](https://doi.org/10.1038/nmeth.4285)
>
> Hoang DT, Chernomor O, von Haeseler A, Minh BQ, Vinh LS. UFBoot2: improving the ultrafast bootstrap approximation. *Mol Biol Evol*. 2018;35:518-522. [doi:10.1093/molbev/msx281](https://doi.org/10.1093/molbev/msx281)

---

## 📜 License

![MIT License](https://img.shields.io/badge/code-MIT-50fa7b?style=flat-square&labelColor=282a36)
![CC BY 4.0](https://img.shields.io/badge/docs-CC_BY_4.0-8be9fd?style=flat-square&labelColor=282a36)

- **Code:** MIT License
- **Educational Materials:** Creative Commons Attribution 4.0 (CC BY 4.0)
- **Class reads** (`data/class_reads/` and `data/fall_2026/`, Sanger reads from the ENTM201L class): CC BY 4.0
- **Reference Data:** See individual citations

---

## 🙏 Acknowledgments

- UC Riverside Department of Entomology
- ENTM201L students, whose reads this analysis uses
- Hoque et al. 2022 for the Southern California mosquito COI sequences
- Open source developers: Biopython, MAFFT, BLAST, IQ-TREE, toytree and Rich teams

---

<div align="center">

**Instructor**: Luciano Veiga Cosme | Department of Entomology | UC Riverside

![UCR Entomology](https://img.shields.io/badge/UCR-Entomology-FFB81C?style=flat-square&labelColor=282a36)

</div>
