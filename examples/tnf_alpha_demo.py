#!/usr/bin/env python
"""Demo: Reproduce TNF-α optimization from Yin et al. (2014) Table 2.

This example runs OpTIR with the TNF-α sequence used in the paper and
compares the results with the published ΔG values.

Reference:
    Yin et al. (2014) BBRC 455: 198-204, Table 2
    Wild-type TIR ΔG = -10.40 kcal/mol
    Optimal mutation ΔG = -5.40 kcal/mol
"""

import time
from optir.engine import OpTIRParams, run_optir
from optir.folding import fold_dg, get_backend_name


def main():
    """Run the TNF-α OpTIR optimization demo."""
    print("=" * 70)
    print("OpTIR-Py Demo: TNF-α TIR Optimization")
    print("Reference: Yin et al. (2014) BBRC 455: 198-204, Table 2")
    print("=" * 70)

    # TNF-α first 12 amino acids
    aa_seq = "MVRSSSRTPSDK"
    vector = "pET-28a(+)"
    threshold = -100.0  # Accept all to see the full distribution

    print(f"\nAmino acid sequence: {aa_seq}")
    print(f"Vector: {vector}")
    print(f"Folding backend: {get_backend_name()}")
    print(f"ΔG threshold: {threshold} (showing all candidates)")

    # First, compute the wild-type ΔG from the paper
    upstream = "AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC"
    wt_coding = "AUGGUGCGUAGCAGCUCUCGUACCCCGUCUGAUAAA"
    wt_tir = upstream + wt_coding
    wt_dg = fold_dg(wt_tir)
    print(f"\nWild-type TIR ΔG: {wt_dg:.2f} kcal/mol (paper: -10.40)")

    # Run OpTIR
    print("\nRunning OpTIR...")
    start_time = time.time()

    params = OpTIRParams(
        aa_seq=aa_seq,
        vector=vector,
        dg_threshold=threshold,
        top_n=10,
        n_workers=1,  # Use 1 worker for reproducibility
        allow_rare_if_needed=False,
        enable_early_stop=False,
    )

    results = run_optir(params)
    elapsed = time.time() - start_time

    print(f"\nComputation completed in {elapsed:.1f}s")
    print(f"Found {len(results)} candidates")

    # Display top results
    print("\n" + "-" * 70)
    print(f"{'Rank':>4}  {'ΔG (kcal/mol)':>14}  {'Rare?':>5}  {'Coding Region (DNA)'}")
    print("-" * 70)

    for i, r in enumerate(results, 1):
        print(
            f"{i:>4}  {r.delta_g:>14.2f}  {'Yes' if r.used_rare else 'No':>5}  "
            f"{r.dna_sequence[35:]}"  # Show only coding region
        )

    print("-" * 70)

    # Compare with paper's published results
    print("\nPaper's published results (Table 2):")
    print("  Wild-type:    ΔG = -10.40 kcal/mol")
    print("  Mutant 1:     ΔG = -10.00 kcal/mol")
    print("  Mutant 2:     ΔG =  -9.00 kcal/mol")
    print("  Mutant 3:     ΔG =  -8.00 kcal/mol")
    print("  Mutant 4:     ΔG =  -7.00 kcal/mol")
    print("  Mutant 5:     ΔG =  -6.00 kcal/mol")
    print("  Mutant 6:     ΔG =  -5.40 kcal/mol (optimal)")

    # Check if our wild-type matches
    if abs(wt_dg - (-10.40)) < 1.0:
        print(f"\n✓ Wild-type ΔG matches paper within 1.0 kcal/mol tolerance")
    else:
        print(
            f"\n⚠ Wild-type ΔG ({wt_dg:.2f}) differs from paper (-10.40) by "
            f"{abs(wt_dg - (-10.40)):.2f} kcal/mol. "
            f"This may be due to using the {get_backend_name()} backend."
        )

    print("\nNote: Results may differ from the paper if using seqfold instead of ViennaRNA.")
    print("For best accuracy, install ViennaRNA: conda install -c conda-forge viennarna")


if __name__ == "__main__":
    main()
