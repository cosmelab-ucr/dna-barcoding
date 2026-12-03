#!/usr/bin/env python3
"""
Show Welcome Screen for DNA Barcoding Pipeline

This script displays a beautiful welcome message with:
- DNA Barcoding banner
- Workflow diagram
- Step banners

Usage:
    python3 modules/show_welcome.py [--welcome] [--step N] [--complete [RESULTS SCRIPT]] [--workflow]
"""

import argparse
import os
import sys
from pathlib import Path

# Import our UI module from the folder this script is in
sys.path.insert(0, str(Path(__file__).resolve().parent))
from pipeline_ui import (  # noqa: E402
    print_banner,
    print_workflow,
    print_step_banner,
    print_step_header,
    print_completion,
    print_info,
)

SCRIPT_NAME = os.environ.get("SCRIPT_NAME", "./run-analysis.sh")

STEP_TITLES = {
    1: "Quality Control",
    2: "Reading Frame and Stop Codons",
    3: "Consensus Sequences",
    4: "Sequence Alignment",
    5: "Species Identification (BLAST)",
    6: "Phylogenetic Tree",
    7: "Download Your Results",
}


def show_welcome():
    """Show the welcome screen."""
    print_banner()
    print_workflow()
    print_info("Running the analysis on the class data...\n")


def show_step(step_num: int, total_steps: int = 7):
    """Show a specific step banner."""
    title = STEP_TITLES.get(step_num, f"Step {step_num}")
    print_step_header(step_num, total_steps, title)
    print_step_banner(step_num)


def show_completion(results: str = "results", script: str = SCRIPT_NAME):
    """Show the completion message for the results folder the script wrote."""
    print_completion(results, script)


def main():
    parser = argparse.ArgumentParser(description="Show pipeline UI elements")
    parser.add_argument("--welcome", action="store_true", help="Show welcome screen")
    parser.add_argument("--step", type=int, help="Show step N banner (1-7)")
    parser.add_argument(
        "--complete", action="store_true", help="Show completion banner"
    )
    parser.add_argument("results", nargs="?", default="results", help="results folder (with --complete)")
    parser.add_argument("script", nargs="?", default=SCRIPT_NAME, help="script name (with --complete)")
    parser.add_argument(
        "--workflow", action="store_true", help="Show workflow diagram only"
    )

    args = parser.parse_args()

    if args.welcome:
        show_welcome()
    elif args.step:
        show_step(args.step)
    elif args.complete:
        show_completion(args.results, args.script)
    elif args.workflow:
        print_workflow()
    else:
        # Default: show everything
        show_welcome()


if __name__ == "__main__":
    main()
