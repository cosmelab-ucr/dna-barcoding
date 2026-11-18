<div align="center">

# 🧬 DNA Barcoding Analysis

### From Sanger Reads to a Species Name, One Step at a Time

![Course](https://img.shields.io/badge/course-ENTM201L-bd93f9?style=flat-square&labelColor=282a36)
![Lab](https://img.shields.io/badge/lab-9_and_10-ff79c6?style=flat-square&labelColor=282a36)
![Codespaces](https://img.shields.io/badge/Codespaces-ready-50fa7b?style=flat-square&labelColor=282a36)
![License](https://img.shields.io/badge/license-MIT-8be9fd?style=flat-square&labelColor=282a36)

[Open the Codespace](#-open-the-codespace) · [View Your Reports](#-view-your-reports) · [Terminal Basics](#-terminal-basics) · [The Steps](#-the-five-steps) · [Your Container](#-the-container-you-work-in)

</div>

---

## 🎯 Overview

This repository analyzes the class Sanger reads (`.ab1` files) of the mosquito COI barcode, from the raw trace to a species name. You run every step yourself in a GitHub Codespace, with one short command per step, and each step writes an HTML report you can open and read.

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
| 6 | `./run-analysis.sh zip` | Take all your results home in one file | |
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

> [!WARNING]
> **"404 This is not the web page you are looking for"** means GitHub does not see your access yet. Check that you are signed in with the account you gave the instructor, accept the invitation in your email or at github.com/notifications, or ask the instructor to check that you were added.

> [!TIP]
> **Stopping and coming back.** Closing the browser tab does not stop the Codespace; it stops by itself after 30 minutes without use. To stop it now, go to github.com/codespaces, click **...** next to it and choose **Stop codespace**. Click its name there to open it again, with all your files. GitHub deletes a Codespace that has not been used for 30 days, so download your results with step 6.

---

## 🔎 View Your Reports

Each step writes an HTML report. Clicking it in the file list shows its code, not the page. To see it as a web page:

1. Open a second terminal: click the **+** at the top right of the terminal panel
2. In the new terminal, type:

```bash
python3 -m http.server 8000 -d results
```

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

## 🧬 The Five Steps

Run the steps in order. Each step reads what the step before it wrote, and prints its banner, a summary and the path of its report. To run all six in a row, type `./run-analysis.sh` with no step name.

```mermaid
flowchart LR
    A[".ab1 reads"] --> B["1 QC"] --> C["2 FRAME"] --> D["3 CONSENSUS"] --> E["4 ALIGN"] --> F["5 BLAST"] --> G["species name"]
    F --> H["6 ZIP"]
    classDef reads fill:#44475a,stroke:#f8f8f2,color:#f8f8f2
    classDef step fill:#bd93f9,stroke:#282a36,color:#282a36
    classDef name fill:#50fa7b,stroke:#282a36,color:#282a36
    classDef zip fill:#8be9fd,stroke:#282a36,color:#282a36
    class A reads
    class B,C,D,E,F step
    class G name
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
- Shows a **Trace problems** page: real examples from the class reads of what a bad trace looks like

**Output:** `results/qc/`
- `qc_report.html`: the quality report with every trace
- `passed_sequences.fasta`: the trimmed reads that passed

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
- Writes one consensus sequence per sample that has both reads; where the two reads differ, the forward base is kept

**Output:** `results/consensus/`
- `consensus_sequences.fasta`: one sequence per sample, named `SMP01`, `SMP02` and so on
- `consensus_report.html`: the two reads lined up, base by base

**Why it matters:** two reads of the same DNA from opposite ends check each other.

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
- Sends each consensus sequence to NCBI BLAST, which searches GenBank
- Lists the top 5 hits for each sample in BLAST's own order, with percent identity and E-value
- If NCBI does not answer, it says so in one sentence and builds the report from the saved results in `data/blast_saved/`

**Output:** `results/blast/`
- `blast_report.html`: the hits for every sample
- one `.xml` file per sample: the BLAST answer as NCBI sent it

**Why it matters:** BLAST ranks hits by score, so read every hit, not only the first, before naming a species.

</details>

<details>
<summary><strong>Step 6: Download Your Results</strong> <code>./run-analysis.sh zip</code></summary>

<br>

**What it does:**
- Packs the whole `results/` folder and a short `README.txt` into one file, `dna-barcoding-results.zip`
- `README.txt` lists every report and what it shows

**To download:** in the file list on the left, right-click `dna-barcoding-results.zip` and choose **Download**. Unzip it on your computer and double click any report: it opens in your browser, without internet.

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
| `./run-analysis.sh zip` | `results/` | `dna-barcoding-results.zip` |
| `./run-analysis.sh` | all of the above | all of the above |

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
   - lines 104 to 109: the sequence tools installed with micromamba, including MAFFT (step 4) and BLAST (step 5)
   - lines 131 to 139: the Python packages, including Biopython (steps 1 to 3)
   - line 181 (`WORKDIR`): the folder you work in, `/workspace`
3. Ask the container which versions it has:

```bash
mafft --version
python3 -c "import Bio; print(Bio.__version__)"
```

The same recipe gives the same tools, so the same reads give the same results.

---

## 📂 Repository Structure

```
dna-barcoding/
├── run-analysis.sh              # one command per step
├── data/
│   ├── class_reads/             # the class .ab1 reads (SMP01F_..., SMP01R_...)
│   ├── reference_sequences/     # known mosquito COI sequences (see its README)
│   ├── trace_examples.tsv       # the trace problems shown in step 1
│   └── blast_saved/             # saved BLAST answers, used if NCBI does not answer
├── modules/                     # the Python programs behind each step
│   ├── quality_control/
│   ├── reading_frame/
│   ├── consensus/
│   ├── alignment/
│   ├── identification/
│   └── styles/                  # report colors
├── container/Dockerfile         # how the image was made
├── .devcontainer/               # which image the Codespace uses
├── tests/                       # checks that each step works
├── results/                     # created when you run a step
└── dna-barcoding-results.zip    # created by step 6, to download
```

---

## 🛠️ What's Included

### 🔬 Bioinformatics Tools

- **Biopython**: reads the `.ab1` traces, translates, pairs and aligns reads
- **MAFFT**: multiple sequence alignment
- **BLAST**: species identification against NCBI GenBank

### 🎨 Interactive HTML Reports

- Quality control report with a trace viewer and the trace problems page
- Reading frame report with codons and stop codons
- Consensus report (F and R reads lined up)
- Alignment report (colored by how many sequences share each base)
- BLAST report (top hits for each sample)

### 🦟 Reference Dataset

- 46 COI sequences of 34 mosquito organisms in 7 genera
- From Hoque et al. 2022 (Tables 2 and 3), downloaded from GenBank
- How the file was made and its limits: `data/reference_sequences/README.md`

---

## 🎓 Learning Outcomes

After the five steps, you will be able to:

- **Read a Sanger trace** and say why a read passed or failed
- **Find the reading frame** of a COI read and explain a stop codon
- **Explain a consensus sequence** and why F and R reads matter
- **Read an alignment** of your sequences with known species
- **Weigh BLAST hits** by percent identity before naming a species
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
- Check the spelling: the steps are `qc`, `frame`, `consensus`, `align` and `blast`.

**No sequences pass QC**
- Open `results/qc/qc_report.html` and read the fail reason of each read.

**A read is flagged in step 2**
- Every frame has a stop codon. Look at its trace in step 1: a read error near the stop is the usual cause.

**`NCBI BLAST did not answer`**
- The report uses the saved results in `data/blast_saved/` instead. Run `./run-analysis.sh blast` again later to ask NCBI directly.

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

## 📚 Citation

**Reference sequences:**
> Hoque MM, Valentine MJ, Kelly PJ, et al. Modification of the Folmer primers for the cytochrome c oxidase gene facilitates identification of mosquitoes. *Parasites Vectors*. 2022;15:437. [doi:10.1186/s13071-022-05494-2](https://doi.org/10.1186/s13071-022-05494-2)

---

## 📜 License

![MIT License](https://img.shields.io/badge/code-MIT-50fa7b?style=flat-square&labelColor=282a36)
![CC BY 4.0](https://img.shields.io/badge/docs-CC_BY_4.0-8be9fd?style=flat-square&labelColor=282a36)

- **Code:** MIT License
- **Educational Materials:** Creative Commons Attribution 4.0 (CC BY 4.0)
- **Reference Data:** See individual citations

---

## 🙏 Acknowledgments

- UC Riverside Department of Entomology
- ENTM201L students, whose reads this analysis uses
- Hoque et al. 2022 for the Southern California mosquito COI sequences
- Open source developers: Biopython, MAFFT, BLAST and Rich teams

---

<div align="center">

**Instructor**: Luciano Veiga Cosme | Department of Entomology | UC Riverside

![UCR Entomology](https://img.shields.io/badge/UCR-Entomology-FFB81C?style=flat-square&labelColor=282a36)

</div>
