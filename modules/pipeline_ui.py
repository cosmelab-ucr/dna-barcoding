#!/usr/bin/env python3
"""
Pipeline UI - Beautiful terminal output using Rich

Provides consistent, colorful terminal output for all pipeline steps.
Uses Rich library for panels, progress bars, and styled text.
"""

import os
import re

SCRIPT_NAME = os.environ.get("SCRIPT_NAME", "./run-analysis.sh")

try:
    from rich.console import Console
    from rich.table import Table
    from rich.progress import (
        Progress,
        SpinnerColumn,
        TextColumn,
        BarColumn,
        TaskProgressColumn,
    )
    from rich.box import ROUNDED

    RICH_AVAILABLE = True
except ImportError:
    RICH_AVAILABLE = False

# Create console instance with force_terminal=True
# This ensures colors work even when output is piped through tee
console = Console(force_terminal=True) if RICH_AVAILABLE else None

# Dracula theme colors
COLORS = {
    "purple": "#bd93f9",
    "cyan": "#8be9fd",
    "green": "#50fa7b",
    "orange": "#ffb86c",
    "pink": "#ff79c6",
    "yellow": "#f1fa8c",
    "red": "#ff5555",
    "white": "#f8f8f2",
    "gray": "#6272a4",
    "bg": "#282a36",
}


# ============================================================================
# ASCII Art Banners
# ============================================================================

MAIN_BANNER = """
[bold purple]╔══════════════════════════════════════════════════════════════════════════════╗[/]
[bold purple]║[/]                                                                              [bold purple]║[/]
[bold purple]║[/]      [bold cyan]██████╗ ███╗   ██╗ █████╗     ██████╗  █████╗ ██████╗  ██████╗ ██████╗[/]  [bold purple]║[/]
[bold purple]║[/]      [bold cyan]██╔══██╗████╗  ██║██╔══██╗    ██╔══██╗██╔══██╗██╔══██╗██╔════╝██╔═══██╗[/] [bold purple]║[/]
[bold purple]║[/]      [bold cyan]██║  ██║██╔██╗ ██║███████║    ██████╔╝███████║██████╔╝██║     ██║   ██║[/] [bold purple]║[/]
[bold purple]║[/]      [bold cyan]██║  ██║██║╚██╗██║██╔══██║    ██╔══██╗██╔══██║██╔══██╗██║     ██║   ██║[/] [bold purple]║[/]
[bold purple]║[/]      [bold cyan]██████╔╝██║ ╚████║██║  ██║    ██████╔╝██║  ██║██║  ██║╚██████╗╚██████╔╝[/] [bold purple]║[/]
[bold purple]║[/]      [bold cyan]╚═════╝ ╚═╝  ╚═══╝╚═╝  ╚═╝    ╚═════╝ ╚═╝  ╚═╝╚═╝  ╚═╝ ╚═════╝ ╚═════╝[/]  [bold purple]║[/]
[bold purple]║[/]                                                                              [bold purple]║[/]
[bold purple]║[/]                     [bold white]DNA Barcoding Analysis Pipeline[/]                          [bold purple]║[/]
[bold purple]║[/]                                                                              [bold purple]║[/]
[bold purple]║[/]                🦟 [bold magenta]Cosme Lab[/] • [dim]Fall 2026 • UCR Dept. of Entomology[/]            [bold purple]║[/]
[bold purple]║[/]                                                                              [bold purple]║[/]
[bold purple]╚══════════════════════════════════════════════════════════════════════════════╝[/]
"""


WORKFLOW_DIAGRAM = """
[bold cyan]┌──────────────────────────────────────────────────────────────────────────────┐[/]
[bold cyan]│[/]                         [bold white]ANALYSIS WORKFLOW[/]                                    [bold cyan]│[/]
[bold cyan]├──────────────────────────────────────────────────────────────────────────────┤[/]
[bold cyan]│[/]                                                                              [bold cyan]│[/]
[bold cyan]│[/]   [dim].ab1 FILES[/]        [bold green]STEP 1[/]         [bold green]STEP 2[/]          [bold green]STEP 3[/]         [bold green]STEP 4[/]     [bold cyan]│[/]
[bold cyan]│[/]  [dim]┌──────────┐[/]    [cyan]┌──────────┐[/]   [cyan]┌──────────┐[/]   [cyan]┌──────────┐[/]   [cyan]┌──────────┐[/]   [bold cyan]│[/]
[bold cyan]│[/]  [dim]│ ████████ │[/]    [cyan]│    QC    │[/]   [cyan]│  FRAME   │[/]   [cyan]│ CONSENSUS│[/]   [cyan]│  ALIGN   │[/]   [bold cyan]│[/]
[bold cyan]│[/]  [dim]│ ████████ │[/][white]───▶[/][cyan]│  FILTER  │[/][white]──▶[/][cyan]│ codons   │[/][white]──▶[/][cyan]│   F + R  │[/][white]──▶[/][cyan]│  MAFFT   │[/]   [bold cyan]│[/]
[bold cyan]│[/]  [dim]│ ████████ │[/]    [cyan]│  Phred   │[/]   [cyan]│  stops   │[/]   [cyan]│  merge   │[/]   [cyan]│          │[/]   [bold cyan]│[/]
[bold cyan]│[/]  [dim]└──────────┘[/]    [cyan]└──────────┘[/]   [cyan]└──────────┘[/]   [cyan]└──────────┘[/]   [cyan]└──────────┘[/]   [bold cyan]│[/]
[bold cyan]│[/]  [dim]Chromatograms[/]   [dim]Quality Ctrl[/]   [dim]Stop codons[/]    [dim]Combine reads[/]  [dim]Multi-align[/]    [bold cyan]│[/]
[bold cyan]│[/]                                                                    [white]│[/]         [bold cyan]│[/]
[bold cyan]│[/]              [white]┌─────────────────┬───────────────────────────────────┘[/]         [bold cyan]│[/]
[bold cyan]│[/]              [white]│                 │[/]                                             [bold cyan]│[/]
[bold cyan]│[/]              [white]▼                 ▼[/]                                             [bold cyan]│[/]
[bold cyan]│[/]        [cyan]┌──────────┐[/]      [cyan]┌──────────┐[/]                                        [bold cyan]│[/]
[bold cyan]│[/]        [cyan]│  BLAST   │[/]      [cyan]│   TREE   │[/]                                        [bold cyan]│[/]
[bold cyan]│[/]        [cyan]│   NCBI   │[/]      [cyan]│ IQ-TREE  │[/]                                        [bold cyan]│[/]
[bold cyan]│[/]        [cyan]│ database │[/]      [cyan]│ + refs   │[/]                                        [bold cyan]│[/]
[bold cyan]│[/]        [cyan]└──────────┘[/]      [cyan]└──────────┘[/]                                        [bold cyan]│[/]
[bold cyan]│[/]          [bold green]STEP 5[/]            [bold green]STEP 6[/]                                            [bold cyan]│[/]
[bold cyan]│[/]        [dim]Species ID[/]        [dim]Relationships[/]                                       [bold cyan]│[/]
[bold cyan]│[/]                                                                              [bold cyan]│[/]
[bold cyan]└──────────────────────────────────────────────────────────────────────────────┘[/]
"""


COMPLETION_BANNER = """
[bold green]╔══════════════════════════════════════════════════════════════════════════════╗[/]
[bold green]║[/]                                                                              [bold green]║[/]
[bold green]║[/]                        [bold white]✓ ANALYSIS COMPLETE! ✓[/]                                [bold green]║[/]
[bold green]║[/]                                                                              [bold green]║[/]
[bold green]╠══════════════════════════════════════════════════════════════════════════════╣[/]
[bold green]║[/]                                                                              [bold green]║[/]
{RESULTS_LINE}
[bold green]║[/]                                                                              [bold green]║[/]
[bold green]║[/]   [bold cyan]📊 qc/[/]             Quality control report                                  [bold green]║[/]
[bold green]║[/]   [bold cyan]🔤 frame/[/]          Reading frame and stop codons                           [bold green]║[/]
[bold green]║[/]   [bold cyan]🧬 consensus/[/]      Consensus sequences                                     [bold green]║[/]
[bold green]║[/]   [bold cyan]📐 alignment/[/]      Sequence alignment                                      [bold green]║[/]
[bold green]║[/]   [bold cyan]🦟 blast/[/]          Species identification                                  [bold green]║[/]
[bold green]║[/]   [bold cyan]🌳 tree/[/]           Tree of your samples and the known species              [bold green]║[/]
[bold green]║[/]                                                                              [bold green]║[/]
[bold green]║[/]   [bold white]Open the HTML reports in your browser to explore![/]                          [bold green]║[/]
[bold green]║[/]                                                                              [bold green]║[/]
[bold green]╠══════════════════════════════════════════════════════════════════════════════╣[/]
[bold green]║[/]                                                                              [bold green]║[/]
[bold green]║[/]                      🦟 [bold magenta]Cosme Lab[/] • [dim]DNA Barcoding Pipeline[/]                   [bold green]║[/]
[bold green]║[/]                           [dim]Fall 2026 • UCR Dept. of Entomology[/]                [bold green]║[/]
[bold green]║[/]                                                                              [bold green]║[/]
[bold green]╚══════════════════════════════════════════════════════════════════════════════╝[/]
"""


# ============================================================================
# Step-specific banners
# ============================================================================

STEP_BANNERS = {
    1: """
[bold green]┌─────────────────────────────────────────────────────────────┐[/]
[bold green]│[/]  [bold white]STEP 1: QUALITY CONTROL[/] 🔬                                 [bold green]│[/]
[bold green]├─────────────────────────────────────────────────────────────┤[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]│[/]   [cyan]Check:[/]  Phred quality scores of every base                [bold green]│[/]
[bold green]│[/]   [cyan]Trim:[/]   Low quality ends cut off                          [bold green]│[/]
[bold green]│[/]   [cyan]Check:[/]  Sequence length (>200bp required)                 [bold green]│[/]
[bold green]│[/]   [cyan]Output:[/] passed_sequences.fasta (trimmed)                  [bold green]│[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]│[/]   [green]▓▓▓▓▓▓▓▓▓▓[/][yellow]▓▓▓[/][red]░░░[/]  [dim]Quality Score Profile[/]                   [bold green]│[/]
[bold green]│[/]   [green]ACGTACGT[/][yellow]NNN[/][red]...[/]   [dim]Low-quality ends trimmed[/]                 [bold green]│[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]└─────────────────────────────────────────────────────────────┘[/]
""",
    2: """
[bold green]┌─────────────────────────────────────────────────────────────┐[/]
[bold green]│[/]  [bold white]STEP 2: READING FRAME AND STOP CODONS[/] 🔤                   [bold green]│[/]
[bold green]├─────────────────────────────────────────────────────────────┤[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]│[/]   [cyan]Read:[/]     [green]ACT TTA TAT TTT ATT[/] [red]TAA[/]                         [bold green]│[/]
[bold green]│[/]   [cyan]Protein:[/]   [green]T   L   Y   F   I[/]   [red]*[/]                          [bold green]│[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]│[/]   [cyan]Check:[/]  three reading frames, one has no stop codon       [bold green]│[/]
[bold green]│[/]   [red]* stop:[/] TAA or TAG in the invertebrate mito code          [bold green]│[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]│[/]   [dim]A stop codon inside COI warns of a read error or NUMT[/]     [bold green]│[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]└─────────────────────────────────────────────────────────────┘[/]
""",
    3: """
[bold green]┌─────────────────────────────────────────────────────────────┐[/]
[bold green]│[/]  [bold white]STEP 3: CONSENSUS SEQUENCES[/] 🧬                             [bold green]│[/]
[bold green]├─────────────────────────────────────────────────────────────┤[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]│[/]   [cyan]Forward:[/]  5'──ACGT...──────▶ 3'                           [bold green]│[/]
[bold green]│[/]                    [green]║║║║[/]                                     [bold green]│[/]
[bold green]│[/]   [cyan]Reverse:[/]  3'◀──────...TGCA──5'                            [bold green]│[/]
[bold green]│[/]                    [green]║║║║[/]                                     [bold green]│[/]
[bold green]│[/]   [cyan]Consensus:[/] ════ACGT...════                                [bold green]│[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]│[/]   [dim]Combines F and R into one sequence[/]                        [bold green]│[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]└─────────────────────────────────────────────────────────────┘[/]
""",
    4: """
[bold green]┌─────────────────────────────────────────────────────────────┐[/]
[bold green]│[/]  [bold white]STEP 4: SEQUENCE ALIGNMENT[/] 📐                              [bold green]│[/]
[bold green]├─────────────────────────────────────────────────────────────┤[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]│[/]   Sample1:  [cyan]ACGT--ACGTACGT[/]                                  [bold green]│[/]
[bold green]│[/]   Sample2:  [cyan]ACGTACACGTACGT[/]                                  [bold green]│[/]
[bold green]│[/]   Sample3:  [cyan]ACGT--ACGT-CGT[/]                                  [bold green]│[/]
[bold green]│[/]   Ref:      [cyan]ACGTACACGTACGT[/]                                  [bold green]│[/]
[bold green]│[/]             [green]****  **** ***[/]                                  [bold green]│[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]│[/]   [dim]MAFFT aligns all sequences[/]                                [bold green]│[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]└─────────────────────────────────────────────────────────────┘[/]
""",
    5: """
[bold green]┌─────────────────────────────────────────────────────────────┐[/]
[bold green]│[/]  [bold white]STEP 5: SPECIES IDENTIFICATION (BLAST)[/] 🦟                  [bold green]│[/]
[bold green]├─────────────────────────────────────────────────────────────┤[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]│[/]   Your sequence ──▶ [bold cyan]NCBI GenBank[/]                            [bold green]│[/]
[bold green]│[/]                         [cyan]│[/]                                   [bold green]│[/]
[bold green]│[/]                         [cyan]▼[/]                                   [bold green]│[/]
[bold green]│[/]   [cyan]┌─────────────────────────────┐[/]                           [bold green]│[/]
[bold green]│[/]   [cyan]│[/] [bold white]Top Hit:[/] [purple]species name[/]       [cyan]│[/]                           [bold green]│[/]
[bold green]│[/]   [cyan]│[/] [bold white]Identity:[/] [green]percent match[/]     [cyan]│[/]                           [bold green]│[/]
[bold green]│[/]   [cyan]│[/] [bold white]Accession:[/] GenBank ID       [cyan]│[/]                           [bold green]│[/]
[bold green]│[/]   [cyan]└─────────────────────────────┘[/]                           [bold green]│[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]│[/]   [dim]BLAST searches global database for species match[/]          [bold green]│[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]└─────────────────────────────────────────────────────────────┘[/]
""",
    6: """
[bold green]┌─────────────────────────────────────────────────────────────┐[/]
[bold green]│[/]  [bold white]STEP 6: PHYLOGENETIC TREE[/] 🌳                               [bold green]│[/]
[bold green]├─────────────────────────────────────────────────────────────┤[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]│[/]   Aligned samples + reference mosquitoes                    [bold green]│[/]
[bold green]│[/]                         [cyan]│[/]                                   [bold green]│[/]
[bold green]│[/]                         [cyan]▼[/]                                   [bold green]│[/]
[bold green]│[/]   [cyan]IQ-TREE[/]: best model, 1000 ultrafast bootstraps           [bold green]│[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]│[/]   [dim]Which known species does each sample group with?[/]        [bold green]│[/]
[bold green]│[/]                                                             [bold green]│[/]
[bold green]└─────────────────────────────────────────────────────────────┘[/]
""",
}


# ============================================================================
# Public API Functions
# ============================================================================


def print_banner():
    """Print the main DNA Barcoding banner."""
    if RICH_AVAILABLE:
        console.print(MAIN_BANNER)
    else:
        print("=" * 70)
        print("   DNA BARCODING ANALYSIS PIPELINE")
        print("   ENTM 201L - UC Riverside")
        print("=" * 70)


def print_workflow():
    """Print the workflow diagram."""
    if RICH_AVAILABLE:
        console.print(WORKFLOW_DIAGRAM)
    else:
        print("\n[.ab1] → [QC] → [FRAME] → [CONSENSUS] → [ALIGN] → [BLAST] and [TREE]\n")


def print_step_banner(step_num: int):
    """Print banner for a specific step."""
    if RICH_AVAILABLE and step_num in STEP_BANNERS:
        console.print(STEP_BANNERS[step_num])
    else:
        step_names = {
            1: "Quality Control",
            2: "Reading Frame and Stop Codons",
            3: "Consensus Sequences",
            4: "Sequence Alignment",
            5: "Species Identification",
            6: "Phylogenetic Tree",
        }
        name = step_names.get(step_num, f"Step {step_num}")
        print(f"\n{'=' * 60}")
        print(f"  STEP {step_num}: {name}")
        print(f"{'=' * 60}\n")


def print_step_header(step_num: int, total_steps: int, title: str):
    """Print a step header with progress indication."""
    if RICH_AVAILABLE:
        console.print(
            "\n[bold cyan]━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━[/]"
        )
        console.print(
            f"[bold white]STEP {step_num} of {total_steps}:[/] [bold green]{title}[/]"
        )
        console.print(
            "[bold cyan]━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━[/]\n"
        )
    else:
        print(f"\n{'━' * 68}")
        print(f"STEP {step_num} of {total_steps}: {title}")
        print(f"{'━' * 68}\n")


def print_completion(results: str = "results", script: str = SCRIPT_NAME):
    """Print the completion banner for the results folder that the script wrote."""
    if RICH_AVAILABLE:
        results_line = (
            f"   Your results from [cyan]{script}[/] are ready in [cyan]{results}/[/]:"
        )
        pad = 78 - len(re.sub(r"\[/?[a-z ]*\]", "", results_line))
        results_line = f"[bold green]║[/]{results_line}{' ' * max(pad, 1)}[bold green]║[/]"
        console.print(COMPLETION_BANNER.replace("{RESULTS_LINE}", results_line))
    else:
        print("\n" + "=" * 70)
        print("   ✓ ANALYSIS COMPLETE!")
        print("=" * 70)
        print(f"\nYour results from {script} are in {results}/ (qc, frame, consensus, alignment, blast, tree).\n")


def print_success(message: str):
    """Print a success message."""
    if RICH_AVAILABLE:
        console.print(f"[bold green]✓[/] {message}")
    else:
        print(f"✓ {message}")


def print_error(message: str):
    """Print an error message."""
    if RICH_AVAILABLE:
        console.print(f"[bold red]✗[/] {message}")
    else:
        print(f"✗ {message}")


def print_warning(message: str):
    """Print a warning message."""
    if RICH_AVAILABLE:
        console.print(f"[bold yellow]⚠[/] {message}")
    else:
        print(f"⚠ {message}")


def print_info(message: str):
    """Print an info message."""
    if RICH_AVAILABLE:
        console.print(f"[bold cyan]ℹ[/] {message}")
    else:
        print(f"ℹ {message}")


def create_progress_bar(description: str = "Processing"):
    """Create a progress bar context manager."""
    if RICH_AVAILABLE:
        return Progress(
            SpinnerColumn(),
            TextColumn("[bold blue]{task.description}"),
            BarColumn(),
            TaskProgressColumn(),
            console=console,
        )
    else:
        # Return a dummy context manager for non-Rich environments
        class DummyProgress:
            def __enter__(self):
                return self

            def __exit__(self, *args):
                pass

            def add_task(self, description, total):
                return 0

            def update(self, task_id, advance=1):
                pass

        return DummyProgress()


def create_status_table(title: str, data: dict) -> None:
    """Create and print a status table."""
    if RICH_AVAILABLE:
        table = Table(title=title, box=ROUNDED)
        table.add_column("Metric", style="cyan")
        table.add_column("Value", style="green")

        for key, value in data.items():
            table.add_row(key, str(value))

        console.print(table)
    else:
        print(f"\n{title}")
        print("-" * 40)
        for key, value in data.items():
            print(f"  {key}: {value}")
        print()


# ============================================================================
# Main - Demo all UI elements
# ============================================================================

if __name__ == "__main__":
    print_banner()
    print_workflow()

    for i in range(1, 7):
        print_step_banner(i)

    # Demo messages
    print_success("This is a success message")
    print_error("This is an error message")
    print_warning("This is a warning message")
    print_info("This is an info message")

    print_completion()
