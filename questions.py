#!/usr/bin/env python3
"""
Questions - DNA Barcoding Analysis

Asks questions about the five steps (qc, frame, consensus, align, blast),
one at a time, and shows the explanation after each answer.

- Choice questions say whether your answer matched.
- Questions about your own results are open: look in your report and
  compare with the explanation. Your numbers are your own.
- Writes no file.
"""

import sys
from pathlib import Path
from typing import Dict, List, Optional

try:
    from rich import box
    from rich.console import Console
    from rich.panel import Panel
    from rich.prompt import Prompt

    RICH_AVAILABLE = True
except ImportError:
    RICH_AVAILABLE = False

# Initialize console
console = Console() if RICH_AVAILABLE else None


# ============================================================================
# QUESTIONS, grouped by step. A question with "options" is a choice question
# ("correct" is the 1-based number of the right option). A question without
# "options" is open: it depends on your own results, so the explanation says
# where in the report to look.
# ============================================================================
STEPS = [
    {
        "title": "STEP 1 of 5: Quality Control",
        "report": "results/qc/qc_report.html",
        "command": "./run-analysis.sh qc",
        "questions": [
            {
                "text": "In this program, when does a read FAIL quality control?",
                "options": [
                    "Its average quality is below 20, or fewer than 80% of its bases reach quality 20",
                    "Its file name does not contain F or R",
                    "It is shorter than the reference sequence",
                ],
                "correct": 1,
                "explanation": (
                    "These are this program's settings (qc_chromatograms.py): a read fails if its "
                    "average quality is below 20, or if fewer than 80% of its bases reach quality 20. "
                    "Quality 20 means about 1 chance in 100 that a base call is wrong."
                ),
            },
            {
                "text": "Why are the ends of a read trimmed before it is used?",
                "options": [
                    "The ends of a Sanger read have the lowest quality, so their base calls are the least reliable",
                    "The ends always contain the primer, which must be removed",
                    "Short sequences run faster in BLAST",
                ],
                "correct": 1,
                "explanation": (
                    "Quality falls at the start and the end of a Sanger read. This program trims "
                    "the ends with a sliding window of 10 bases, so low quality ends do not "
                    "carry errors into the later steps."
                ),
            },
            {
                "text": "How many reads PASSED quality control?",
                "explanation": (
                    "This depends on your own data. Open the report and look at the summary at the "
                    "top and at the list of reads that passed. Reads that failed are listed with "
                    "the reason."
                ),
            },
            {
                "text": "How many samples had BOTH the forward (F) and the reverse (R) read pass?",
                "explanation": (
                    "This depends on your own data. In the report, find the samples that appear "
                    "with both an F and an R read in the passed list. Only these samples can go on "
                    "to the consensus step."
                ),
            },
            {
                "text": "Why is it useful to have both a forward and a reverse read of the same sample?",
                "explanation": (
                    "The two reads start from opposite ends, so each one is most reliable where the "
                    "other is weakest. Where they overlap, every base is read twice, and a base "
                    "that is different in the two reads shows where an error may be."
                ),
            },
        ],
    },
    {
        "title": "STEP 2 of 5: Reading Frame and Stop Codons",
        "report": "results/frame/frame_report.html",
        "command": "./run-analysis.sh frame",
        "questions": [
            {
                "text": "A COI read comes from a protein coding gene. What should you see when you translate it?",
                "options": [
                    "One of the three frames reads through with no stop codon",
                    "A stop codon in every frame, spread evenly",
                    "No amino acids at all, because COI is not translated",
                ],
                "correct": 1,
                "explanation": (
                    "COI codes for a protein, so a good read has one frame that reads through with "
                    "no stop codon. This program translates with the invertebrate mitochondrial "
                    "code (NCBI table 5), where only TAA and TAG are stop codons and TGA codes for "
                    "tryptophan. The report marks stops in red."
                ),
            },
            {
                "text": "A read has a stop codon in every frame. What may this mean?",
                "options": [
                    "A read error (for example a missing or extra base), or a NUMT",
                    "The sample is a mosquito",
                    "The read passed quality control, so it is always correct",
                ],
                "correct": 1,
                "explanation": (
                    "A stop codon in every frame may be a read error that shifts the frame, or a "
                    "NUMT: a nuclear copy of the mitochondrial gene, which can collect changes "
                    "that the working mitochondrial copy does not. Look at the reads flagged in "
                    "the report before you trust them."
                ),
            },
            {
                "text": "Which frame had no stop codon for your reads? Do all your reads agree?",
                "explanation": (
                    "This depends on your own data. The report shows each read in threes with the "
                    "amino acids under it. Reads that are on the same strand and cover the same "
                    "gene region should use a matching frame."
                ),
            },
        ],
    },
    {
        "title": "STEP 3 of 5: Consensus",
        "report": "results/consensus/consensus_report.html",
        "command": "./run-analysis.sh consensus",
        "questions": [
            {
                "text": "Why is the reverse read turned into its reverse complement before it is combined with the forward read?",
                "options": [
                    "The reverse read is read from the other strand, so it must be flipped to run the same way as the forward read",
                    "To make the reverse read shorter",
                    "To change the species it matches",
                ],
                "correct": 1,
                "explanation": (
                    "The reverse primer reads the opposite strand, backwards. The reverse "
                    "complement puts it on the same strand and in the same direction as the "
                    "forward read, so the two reads can be lined up and combined into one "
                    "consensus sequence."
                ),
            },
            {
                "text": "How many consensus sequences were made?",
                "explanation": (
                    "This depends on your own data. Open the report and count the consensus "
                    "sequences. Each one is made from one sample with a forward and a reverse "
                    "read that passed, so it should match your answer about pairs in step 1."
                ),
            },
        ],
    },
    {
        "title": "STEP 4 of 5: Alignment",
        "report": "results/alignment/alignment_report.html",
        "command": "./run-analysis.sh align",
        "questions": [
            {
                "text": "What does a multiple sequence alignment do?",
                "options": [
                    "It puts the matching positions of different sequences in the same column, using gaps where bases are missing",
                    "It joins all the sequences end to end into one long sequence",
                    "It removes every position where the sequences differ",
                ],
                "correct": 1,
                "explanation": (
                    "An alignment lines up the positions that descend from the same position in a "
                    "common ancestor, so you can compare them column by column. A gap (-) marks a "
                    "place where one sequence has a base that another does not."
                ),
            },
            {
                "text": "Look at the alignment. Where do your sequences differ, and where are they identical?",
                "explanation": (
                    "This depends on your own data. In the report, find columns where all "
                    "sequences have the same base and columns where they differ. Sequences from "
                    "the same species should differ in few columns; more differences point to "
                    "different species."
                ),
            },
        ],
    },
    {
        "title": "STEP 5 of 5: BLAST Identification",
        "report": "results/blast/blast_report.html",
        "command": "./run-analysis.sh blast",
        "questions": [
            {
                "text": "What does the percent identity of a BLAST hit tell you?",
                "options": [
                    "How many of the aligned bases are the same in your sequence and the database sequence",
                    "How confident BLAST is that the database label is correct",
                    "How many sequences are in the database",
                ],
                "correct": 1,
                "explanation": (
                    "Percent identity is the share of aligned bases that are the same in your "
                    "sequence and the hit. It says how similar the two sequences are, not whether "
                    "the label on the database sequence is correct. Also look at how much of your "
                    "sequence is covered by the alignment."
                ),
            },
            {
                "text": "For one of your consensus sequences: what is the species of the top BLAST hit, and its percent identity?",
                "explanation": (
                    "This depends on your own data. Find the sample in the report and read the "
                    "top hit and its percent identity. Look at the next hits too: if several "
                    "species match about equally well, the barcode alone does not decide."
                ),
            },
            {
                "text": "How confident are you in the identifications?",
                "explanation": (
                    "Use what the report shows: the percent identity, the coverage, and whether "
                    "the top hits agree on one species. A hit is only as good as the database "
                    "behind it, so say what would make you more or less sure."
                ),
            },
        ],
    },
]


def print_header():
    """Print welcome header."""
    if RICH_AVAILABLE:
        console.print()
        console.print(
            Panel.fit(
                "[bold cyan]DNA BARCODING QUESTIONS[/]\n"
                "[dim]Interactive Learning Experience[/]",
                border_style="cyan",
                box=box.DOUBLE,
            )
        )
        console.print()
        console.print(
            "[green]This is a LEARNING tool![/] "
            "After each answer you see the explanation."
        )
        console.print(
            "Questions about your own results are open: look in your report. "
            "Nothing is saved.\n"
        )
        console.print("[dim]Tip: Keep your HTML reports open in a browser tab.[/]\n")
    else:
        print("\n" + "=" * 60)
        print("DNA BARCODING QUESTIONS")
        print("Interactive Learning Experience")
        print("=" * 60)
        print("\nAfter each answer you see the explanation. Nothing is saved.")
        print()


def print_section(title: str, subtitle: str = ""):
    """Print section header."""
    if RICH_AVAILABLE:
        console.print()
        console.rule(f"[bold yellow]{title}[/]")
        if subtitle:
            console.print(f"[dim]{subtitle}[/]")
        console.print()
    else:
        print("\n" + "=" * 60)
        print(title)
        if subtitle:
            print(subtitle)
        print("=" * 60 + "\n")


def print_result(matched: Optional[bool], explanation: str):
    """Show whether the answer matched, then the explanation."""
    if matched is True:
        label = "[bold green]Correct![/]"
        plain = "Correct!"
    elif matched is False:
        label = "[bold red]Not quite.[/]"
        plain = "Not quite."
    else:
        label = "[bold cyan]Compare with your report.[/]"
        plain = "Compare with your report."

    if RICH_AVAILABLE:
        console.print(label)
        console.print(
            Panel(
                explanation,
                title="[yellow]Explanation[/]",
                border_style="yellow",
            )
        )
    else:
        print(plain)
        print(f"Explanation: {explanation}\n")


def ask_open_question(question: str) -> str:
    """Ask an open question (no fixed answer)."""
    if RICH_AVAILABLE:
        console.print(f"[bold]{question}[/]")
        return Prompt.ask("[cyan]Your answer[/]")
    print(question)
    return input("Your answer: ").strip()


def ask_multiple_choice(question: str, options: List[str]) -> int:
    """Ask a multiple choice question. Returns the 1-based number chosen."""
    if RICH_AVAILABLE:
        console.print(f"[bold]{question}[/]\n")
        for i, opt in enumerate(options, 1):
            console.print(f"  [cyan]{i}.[/] {opt}")

        while True:
            choice = Prompt.ask("\n[cyan]Enter number[/]")
            if choice.strip().isdigit() and 1 <= int(choice) <= len(options):
                return int(choice)
            console.print(f"[red]Please enter a number from 1 to {len(options)}[/]")
    else:
        print(f"{question}\n")
        for i, opt in enumerate(options, 1):
            print(f"  {i}. {opt}")

        while True:
            choice = input("\nEnter number: ").strip()
            if choice.isdigit() and 1 <= int(choice) <= len(options):
                return int(choice)
            print(f"Please enter a number from 1 to {len(options)}")


def note_missing_report(step: Dict):
    """Tell the student which command makes the report, if it is not there yet."""
    if Path(step["report"]).exists():
        return
    message = f"{step['report']} not found yet. Run: {step['command']}"
    if RICH_AVAILABLE:
        console.print(f"[yellow]{message}[/]")
    else:
        print(message)


def run_questions():
    """Run the questions."""
    print_header()

    if RICH_AVAILABLE:
        Prompt.ask("[dim]Press Enter to begin[/]")
    else:
        input("Press Enter to begin...")

    for step in STEPS:
        print_section(step["title"], f"Open: {step['report']}")
        note_missing_report(step)

        for q in step["questions"]:
            if "options" in q:
                choice = ask_multiple_choice(q["text"], q["options"])
                print_result(choice == q["correct"], q["explanation"])
            else:
                ask_open_question(q["text"])
                print_result(None, q["explanation"])
            print()

    if RICH_AVAILABLE:
        console.print()
        console.print(
            Panel.fit(
                "[bold green]Questions complete![/]\n\n"
                "[dim]Nothing was saved. Look at your reports again if an "
                "explanation did not match what you saw.[/]",
                border_style="green",
                box=box.DOUBLE,
            )
        )
    else:
        print("\n" + "=" * 60)
        print("Questions complete!")
        print("=" * 60)
        print("\nNothing was saved.")

    print()


def main():
    """Main entry point."""
    try:
        run_questions()
    except KeyboardInterrupt:
        if RICH_AVAILABLE:
            console.print("\n[yellow]Cancelled.[/]")
        else:
            print("\nCancelled.")
        sys.exit(1)


if __name__ == "__main__":
    main()
