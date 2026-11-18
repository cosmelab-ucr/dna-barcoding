#!/usr/bin/env python3
"""
Interactive Assignment - DNA Barcoding Analysis

A LEARNING-focused assignment that validates your understanding.
Your numbers are your own: compare them with your reports.

Features:
- Questions asked in the terminal, one at a time
- An explanation after each answer
- Beautiful Rich terminal UI
"""

import sys
from pathlib import Path
from typing import List, Optional

try:
    from rich.console import Console
    from rich.panel import Panel
    from rich.prompt import Prompt, IntPrompt
    from rich import box

    RICH_AVAILABLE = True
except ImportError:
    RICH_AVAILABLE = False

# Initialize console
console = Console() if RICH_AVAILABLE else None


def print_header():
    """Print beautiful welcome header."""
    if RICH_AVAILABLE:
        console.print()
        console.print(
            Panel.fit(
                "[bold cyan]DNA BARCODING ASSIGNMENT[/]\n"
                "[dim]Interactive Learning Experience[/]",
                border_style="cyan",
                box=box.DOUBLE,
            )
        )
        console.print()
        console.print(
            "[green]This is a LEARNING tool![/] After each answer you see the explanation."
        )
        console.print(
            "Your numbers are your own: [bold]compare them with your reports[/].\n"
        )
        console.print("[dim]Tip: Keep your HTML reports open in a browser tab.[/]\n")
    else:
        print("\n" + "=" * 60)
        print("DNA BARCODING ASSIGNMENT")
        print("Interactive Learning Experience")
        print("=" * 60)
        print("\nThis is a LEARNING tool! After each answer you see the explanation.")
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


def print_explanation(explanation: str, correct: Optional[bool] = None):
    """Print the explanation shown after an answer."""
    if RICH_AVAILABLE:
        if correct is True:
            console.print("[bold green]Correct![/]")
        elif correct is False:
            console.print("[bold red]Not quite.[/]")
        else:
            console.print("[bold]Compare with your report.[/]")
        console.print(
            Panel(explanation, title="[yellow]Explanation[/]", border_style="yellow")
        )
    else:
        if correct is True:
            print("Correct!")
        elif correct is False:
            print("Not quite.")
        else:
            print("Compare with your report.")
        print(f"Explanation: {explanation}\n")


def ask_validated_question(question: str, explanation: str) -> str:
    """Ask a question about your own report, then show the explanation."""
    if RICH_AVAILABLE:
        console.print(f"[bold]{question}[/]")
        answer = Prompt.ask("[cyan]Your answer[/]")
    else:
        print(question)
        answer = input("Your answer: ").strip()
    print_explanation(explanation)
    return answer


def ask_open_question(question: str, hint: str = "", explanation: str = "") -> str:
    """Ask open-ended question (no validation)."""
    if RICH_AVAILABLE:
        console.print(f"[bold]{question}[/]")
        if hint:
            console.print(f"[dim]Hint: {hint}[/]")
        answer = Prompt.ask("[cyan]Your answer[/]")
    else:
        print(question)
        if hint:
            print(f"Hint: {hint}")
        answer = input("Your answer: ").strip()
    if explanation:
        print_explanation(explanation)
    return answer


def ask_multiple_choice(
    question: str, options: List[str], explanation: str, correct: Optional[int] = None
) -> str:
    """Ask multiple choice question."""
    if RICH_AVAILABLE:
        console.print(f"[bold]{question}[/]\n")
        for i, opt in enumerate(options, 1):
            console.print(f"  [cyan]{i}.[/] {opt}")

        while True:
            try:
                choice = IntPrompt.ask("\n[cyan]Enter number[/]")
                if 1 <= choice <= len(options):
                    print_explanation(
                        explanation, None if correct is None else choice == correct
                    )
                    return options[choice - 1]
                console.print(f"[red]Please enter 1-{len(options)}[/]")
            except Exception:
                console.print("[red]Please enter a number[/]")
    else:
        print(f"{question}\n")
        for i, opt in enumerate(options, 1):
            print(f"  {i}. {opt}")

        while True:
            try:
                choice = int(input("\nEnter number: "))
                if 1 <= choice <= len(options):
                    print_explanation(
                        explanation, None if correct is None else choice == correct
                    )
                    return options[choice - 1]
            except ValueError:
                pass
            print(f"Please enter 1-{len(options)}")


def check_analysis_complete() -> bool:
    """Check if analysis has been run."""
    results_dir = Path("results")
    required = [
        results_dir / "qc" / "qc_report.html",
        results_dir / "frame" / "frame_report.html",
        results_dir / "consensus" / "consensus_report.html",
        results_dir / "alignment" / "alignment_report.html",
        results_dir / "blast" / "blast_report.html",
    ]

    missing = [f for f in required if not f.exists()]

    if missing:
        if RICH_AVAILABLE:
            console.print("[bold red]Analysis not complete![/]")
            console.print("\nMissing files:")
            for f in missing:
                console.print(f"  [red]x[/] {f}")
            console.print("\n[yellow]Run ./run-analysis.sh first![/]")
        else:
            print("Analysis not complete!")
            for f in missing:
                print(f"  Missing: {f}")
            print("\nRun ./run-analysis.sh first!")
        return False

    return True


def run_assignment():
    """Run the interactive assignment."""
    answers = {"metadata": {"version": "2.0", "learning_mode": True}}

    print_header()

    if not check_analysis_complete():
        sys.exit(1)

    if RICH_AVAILABLE:
        Prompt.ask("[dim]Press Enter to begin[/]")
    else:
        input("Press Enter to begin...")

    # ========================================================================
    # SECTION 1: Quality Control
    # ========================================================================
    print_section("PART 1: Quality Control", "Open: results/qc/qc_report.html")

    # Q1a: Sequences passed (validated)
    answer = ask_validated_question(
        "How many sequences PASSED quality control?",
        "This depends on your own data. Open the report and look at the summary at the "
        "top and at the list of reads that passed. A read fails if its average quality "
        "is below 20, or if fewer than 80% of its bases have quality 20 or more. Reads "
        "that failed are listed with the reason.",
    )
    answers["q1a_sequences_passed"] = answer

    print()

    # Q1b: Pairs passed (validated)
    answer = ask_validated_question(
        "How many samples had BOTH forward AND reverse reads pass?",
        "This depends on your own data. In the report, find the samples that appear "
        "with both an F and an R read in the passed list. Only these samples can go on "
        "to the consensus step.",
    )
    answers["q1b_pairs_passed"] = answer

    print()

    # Q1c: Why F+R important (open)
    answers["q1c_explanation"] = ask_open_question(
        "Why is it important to have both forward and reverse reads?",
        "Think about coverage, accuracy, and error correction",
        "The two reads start from opposite ends, so each one is most reliable where the "
        "other is weakest. Where they overlap, every base is read twice, and a base "
        "that is different in the two reads shows where an error may be.",
    )

    # ========================================================================
    # SECTION 2: Reading Frame
    # ========================================================================
    print_section("PART 2: Reading Frame", "Open: results/frame/frame_report.html")

    answers["q_frame_stop"] = ask_multiple_choice(
        "A COI read comes from a protein coding gene. What should you see when you translate it?",
        [
            "One of the three frames reads through with no stop codon",
            "A stop codon in every frame, spread evenly",
            "No amino acids at all, because COI is not translated",
        ],
        "COI codes for a protein, so a good read has one frame that reads through with "
        "no stop codon. This program translates with the invertebrate mitochondrial "
        "code (NCBI table 5), where only TAA and TAG are stop codons and TGA codes for "
        "tryptophan.",
        correct=1,
    )

    print()

    answers["q_frame_every"] = ask_multiple_choice(
        "A read has a stop codon in every frame. What may this mean?",
        [
            "A read error (for example a missing or extra base), or a NUMT",
            "The sample is a mosquito",
            "The read passed quality control, so it is always correct",
        ],
        "A stop codon in every frame may be a read error that shifts the frame, or a "
        "NUMT: a nuclear copy of the mitochondrial gene, which can collect changes "
        "that the working mitochondrial copy does not. Look at the reads flagged in "
        "the report before you trust them.",
        correct=1,
    )

    # ========================================================================
    # SECTION 2: Species Identification
    # ========================================================================
    print_section(
        "PART 3: Species Identification", "Open: results/blast/blast_report.html"
    )

    # Number of samples (validated)
    answer = ask_validated_question(
        "How many consensus sequences have BLAST results?",
        "This depends on your own data. Open the report and count the consensus "
        "sequences. Each one is made from one sample with a forward and a reverse "
        "read that passed, so it should match your answer about pairs in part 1.",
    )
    answers["num_samples"] = answer

    # Collect species table
    answers["species_table"] = []

    try:
        n = int(answer)
        if RICH_AVAILABLE:
            console.print(f"\n[dim]Enter details for each of the {n} samples:[/]\n")
        else:
            print(f"\nEnter details for each of the {n} samples:\n")

        for i in range(n):
            if RICH_AVAILABLE:
                console.rule(f"[dim]Sample {i + 1} of {n}[/]")
            else:
                print(f"--- Sample {i + 1} of {n} ---")

            sample = ask_open_question(
                "Sample name:",
                explanation="Use the sample name as it is written in the report.",
            )
            species = ask_open_question(
                "Top BLAST hit species:",
                "Format: Genus species (e.g., Aedes albopictus)",
                "Find the sample in the report and read the top hit. Look at the next "
                "hits too: if several species match about equally well, the barcode "
                "alone does not decide.",
            )
            percent = ask_open_question(
                "Percent identity:",
                "Just the number (e.g., 99.5)",
                "Percent identity is the share of aligned bases that are the same in "
                "your sequence and the hit. It says how similar the two sequences are, "
                "not whether the label on the database sequence is correct.",
            )

            answers["species_table"].append(
                {"sample": sample, "species": species, "percent_identity": percent}
            )
            print()
    except ValueError:
        pass

    # ========================================================================
    # SECTION 4: Interpretation
    # ========================================================================
    print_section("PART 4: Final Questions")

    # Q3a: All species
    answers["q3a_species_list"] = ask_open_question(
        "List ALL unique species identified by the class:",
        "Comma-separated: Species1, Species2",
        "Use the top hits in your BLAST report. List each species once, even if "
        "several samples gave the same species.",
    )

    print()

    # Q3b: Confidence
    answers["q3b_confidence"] = ask_multiple_choice(
        "How confident are you in these identifications?",
        [
            "Very confident (>99% identity)",
            "Confident (97-99% identity)",
            "Somewhat confident (95-97% identity)",
            "Not confident (<95% identity)",
        ],
        "Use what the report shows: the percent identity, the alignment length, and whether "
        "the top hits agree on one species. A hit is only as good as the database "
        "behind it, so say what would make you more or less sure.",
    )

    if RICH_AVAILABLE:
        console.print()
        console.print(
            Panel.fit(
                "[bold green]Assignment Complete![/]",
                border_style="green",
                box=box.DOUBLE,
            )
        )
    else:
        print("\n" + "=" * 60)
        print("Assignment Complete!")
        print("=" * 60)

    print()


def main():
    """Main entry point."""
    try:
        run_assignment()
    except KeyboardInterrupt:
        if RICH_AVAILABLE:
            console.print("\n[yellow]Cancelled. Answers not saved.[/]")
        else:
            print("\nCancelled. Answers not saved.")
        sys.exit(1)


if __name__ == "__main__":
    main()
