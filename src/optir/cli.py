"""Command-line interface for OpTIR.

Usage:
    optir --aa MVRSSSRTPSDK --vector pET-28a(+) --threshold -3.0 \\
          --top 20 --allow-rare --workers 8 --output results.csv
"""

import csv
import sys
import time

import click
from tqdm import tqdm

from optir.engine import OpTIRParams, run_optir, TIRCandidate
from optir.vectors import list_vectors


@click.command()
@click.option(
    "--aa",
    required=True,
    help="First 12 amino acids of the target protein (must start with M).",
)
@click.option(
    "--vector",
    default="pET-28a(+)",
    show_default=True,
    type=click.Choice(list_vectors(), case_sensitive=False),
    help="Expression vector name.",
)
@click.option(
    "--custom-upstream",
    default=None,
    help="Custom 35-nt upstream sequence (required if vector is Custom).",
)
@click.option(
    "--threshold",
    type=float,
    default=-3.0,
    show_default=True,
    help="ΔG threshold (kcal/mol). Only candidates with ΔG > threshold are kept.",
)
@click.option(
    "--top",
    type=int,
    default=50,
    show_default=True,
    help="Number of top candidates to return.",
)
@click.option(
    "--allow-rare/--no-allow-rare",
    default=True,
    show_default=True,
    help="Allow rare codons as fallback if no candidates found.",
)
@click.option(
    "--workers",
    type=int,
    default=None,
    help="Number of parallel workers. Default: CPU count - 1.",
)
@click.option(
    "--output",
    "-o",
    default=None,
    help="Output CSV file path. If not provided, print to stdout.",
)
@click.option(
    "--max-combinations",
    type=int,
    default=5_000_000,
    show_default=True,
    help="Safety limit on total codon combinations.",
)
@click.option(
    "--early-stop/--no-early-stop",
    default=True,
    show_default=True,
    help="Enable early stopping when enough candidates are found.",
)
def main(
    aa: str,
    vector: str,
    custom_upstream: str | None,
    threshold: float,
    top: int,
    allow_rare: bool,
    workers: int | None,
    output: str | None,
    max_combinations: int,
    early_stop: bool,
) -> None:
    """OpTIR: Optimize Translation Initiation Region for E. coli expression.

    Enumerates synonymous codon combinations for the first 12 amino acids
    of a target protein, computes ΔG of mRNA secondary structure for each
    TIR variant, and ranks candidates by ΔG.
    """
    import os

    n_workers = workers if workers else max(1, (os.cpu_count() or 1) - 1)

    params = OpTIRParams(
        aa_seq=aa,
        vector=vector,
        custom_upstream=custom_upstream,
        dg_threshold=threshold,
        allow_rare_if_needed=allow_rare,
        top_n=top,
        n_workers=n_workers,
        max_combinations=max_combinations,
        enable_early_stop=early_stop,
    )

    # Set up progress tracking
    pbar = tqdm(desc="Computing ΔG", unit="seq", leave=True)
    total_seen = [0]
    total_expected = [0]

    def progress_cb(done: int, total: int) -> None:
        if total > 0 and total_expected[0] == 0:
            total_expected[0] = total
            pbar.total = total
            pbar.refresh()
        if done > total_seen[0]:
            pbar.update(done - total_seen[0])
            total_seen[0] = done

    click.echo(f"OpTIR: Optimizing TIR for '{aa}' in {vector}")
    click.echo(f"  ΔG threshold: {threshold} kcal/mol")
    click.echo(f"  Workers: {n_workers}")

    start_time = time.time()

    try:
        results = run_optir(params, progress_cb=progress_cb)
    except Exception as e:
        click.echo(f"\nError: {e}", err=True)
        sys.exit(1)
    finally:
        pbar.close()

    elapsed = time.time() - start_time

    click.echo(f"\nCompleted in {elapsed:.1f}s. Found {len(results)} candidates.")

    if not results:
        click.echo("No candidates found matching the threshold. Try:")
        click.echo("  1. Lowering the ΔG threshold (e.g., --threshold -5.0)")
        click.echo("  2. Enabling rare codons (--allow-rare)")
        return

    # Output results
    _output_results(results, output)


def _output_results(results: list[TIRCandidate], output_path: str | None) -> None:
    """Write results to CSV file or stdout.

    Args:
        results: List of TIRCandidate results.
        output_path: Path to output CSV file, or None for stdout.
    """
    header = ["rank", "delta_g", "used_rare", "rare_positions", "dna_seq", "rna_seq"]

    rows = []
    for rank, r in enumerate(results, 1):
        rare_pos_str = ";".join(str(p) for p in r.rare_positions) if r.rare_positions else ""
        rows.append([
            rank,
            f"{r.delta_g:.2f}",
            "Yes" if r.used_rare else "No",
            rare_pos_str,
            r.dna_sequence,
            r.rna_sequence,
        ])

    if output_path:
        with open(output_path, "w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(header)
            writer.writerows(rows)
        click.echo(f"Results saved to {output_path}")
    else:
        # Print to stdout as a formatted table
        click.echo()
        click.echo(f"{'Rank':>4}  {'ΔG (kcal/mol)':>14}  {'Rare':>4}  {'DNA Sequence':>75}")
        click.echo("-" * 100)
        for row in rows:
            click.echo(
                f"{row[0]:>4}  {row[1]:>14}  {row[2]:>4}  {row[4][:75]}"
            )
        click.echo()


if __name__ == "__main__":
    main()
