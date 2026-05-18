"""Core OpTIR engine: enumeration, parallel ΔG computation, and filtering.

This module implements the central algorithm described in Yin et al. (2014):
1. Enumerate all synonymous codon combinations for positions 2-12 of the
   target protein (position 1 is always AUG).
2. Combine each codon variant with the vector upstream sequence to form
   a 71 nt TIR.
3. Compute the minimum free energy (ΔG) for each TIR.
4. Filter and rank candidates by ΔG threshold.

Key optimizations:
- Two-phase enumeration: preferred codons first, rare codons only if needed.
- Parallel computation using ProcessPoolExecutor.
- LRU caching of ΔG results (shared via folding module).
- Early stopping when sufficient candidates are found.
- Combination count safety limit (max_combinations).
"""

import itertools
import math
import os
import time
import logging
from concurrent.futures import ProcessPoolExecutor, FIRST_COMPLETED, wait
from dataclasses import dataclass, field
from typing import Callable, List, Optional

from optir import InvalidSequenceError, CombinationOverflowError
from optir.codon_table import get_codons, count_codons, ALL_CODONS, PREFERRED_CODONS, RARE_CODONS
from optir.vectors import get_upstream
from optir.folding import fold_dg, clear_cache
from optir.utils import to_rna, to_dna

logger = logging.getLogger(__name__)


@dataclass
class OpTIRParams:
    """Parameters for an OpTIR optimization run.

    Attributes:
        aa_seq: Target protein first 12 amino acids. Must start with M.
        vector: Name of the expression vector.
        custom_upstream: Custom 35 nt upstream sequence (if vector is "Custom").
        dg_threshold: ΔG threshold in kcal/mol. Only candidates with ΔG > threshold
            are kept (less negative = less stable = easier translation initiation).
        allow_rare_if_needed: If True and no candidates found with preferred codons,
            re-run with all codons including rare ones.
        top_n: Maximum number of candidates to return.
        n_workers: Number of parallel workers. Default uses (CPU count - 1).
        max_combinations: Safety limit on total codon combinations.
        enable_early_stop: If True, stop enumeration after collecting enough
            candidates (top_n * early_stop_multiplier).
        early_stop_multiplier: Multiplier for early stop threshold.
        rare_sensitive_positions: Positions (2-based) where rare codons are
            allowed when using the sensitive-position strategy. Default focuses
            on the 5' end (positions 2-6).
    """

    aa_seq: str = ""
    vector: str = "pET-28a(+)"
    custom_upstream: str | None = None
    dg_threshold: float = -3.0
    allow_rare_if_needed: bool = True
    top_n: int = 50
    n_workers: int = max(1, (os.cpu_count() or 1) - 1)
    max_combinations: int = 5_000_000
    enable_early_stop: bool = True
    early_stop_multiplier: int = 5
    rare_sensitive_positions: list[int] = field(default_factory=lambda: [2, 3, 4, 5, 6])


@dataclass
class TIRCandidate:
    """A single TIR candidate result.

    Attributes:
        rna_sequence: The full 71 nt TIR RNA sequence.
        dna_sequence: The full 71 nt TIR DNA sequence.
        coding_region: The coding region only (AUG + 33 nt), RNA format.
        delta_g: Minimum free energy (ΔG) in kcal/mol.
        used_rare: Whether this candidate uses any rare codons.
        rare_positions: Positions (2-based) where rare codons were used.
    """

    rna_sequence: str
    dna_sequence: str
    coding_region: str
    delta_g: float
    used_rare: bool = False
    rare_positions: list[int] = field(default_factory=list)


def _compute_dg_for_tir(args: tuple[str, str, str, list[int], bool]) -> Optional[TIRCandidate]:
    """Worker function for parallel ΔG computation.

    Args:
        args: Tuple of (upstream, coding_rna, full_tir_rna, rare_positions, used_rare).

    Returns:
        TIRCandidate if computation succeeds, None otherwise.
    """
    upstream, coding_rna, full_tir_rna, rare_positions, used_rare = args
    try:
        dg = fold_dg(full_tir_rna)
        return TIRCandidate(
            rna_sequence=full_tir_rna,
            dna_sequence=to_dna(full_tir_rna),
            coding_region=coding_rna,
            delta_g=dg,
            used_rare=used_rare,
            rare_positions=rare_positions,
        )
    except Exception as e:
        logger.warning(f"Failed to compute ΔG for {full_tir_rna[:20]}...: {e}")
        return None


def _generate_codon_combinations(
    aa_seq: str,
    allow_rare: bool = False,
    sensitive_positions: list[int] | None = None,
) -> tuple[list[list[str]], list[list[int]]]:
    """Generate all codon combinations for positions 2-12.

    Args:
        aa_seq: 12-amino acid sequence (position 1 is M, fixed as AUG).
        allow_rare: Whether to include rare codons.
        sensitive_positions: If provided and allow_rare is True, only allow
            rare codons at these positions; use preferred at others.

    Returns:
        Tuple of (codon_combinations, rare_position_lists) where each entry
        corresponds to one combination. rare_position_lists tracks which
        positions use rare codons.
    """
    # Build codon options for each position (2-12)
    position_codons: list[list[str]] = []
    position_is_rare: list[set[str]] = []

    for i, aa in enumerate(aa_seq[1:], start=2):  # positions 2..12
        if allow_rare and sensitive_positions and i in sensitive_positions:
            # At sensitive positions: use all codons (preferred + rare)
            codons = get_codons(aa, allow_rare=True)
        elif allow_rare:
            # Full rare: use all codons everywhere
            codons = get_codons(aa, allow_rare=True)
        else:
            # Preferred only
            codons = get_codons(aa, allow_rare=False)

        # Determine which codons are rare
        preferred = set(PREFERRED_CODONS[aa])
        rare = set(RARE_CODONS.get(aa, []))

        position_codons.append(codons)
        position_is_rare.append(rare)

    # Generate all combinations
    codon_combos = []
    rare_pos_lists = []

    for combo in itertools.product(*position_codons):
        # Track rare codon positions
        rare_pos = []
        for idx, codon in enumerate(combo):
            if codon in position_is_rare[idx]:
                rare_pos.append(idx + 2)  # 2-based position

        codon_combos.append(list(combo))
        rare_pos_lists.append(rare_pos)

    return codon_combos, rare_pos_lists


def run_optir(
    params: OpTIRParams,
    progress_cb: Callable[[int, int], None] | None = None,
    cancel_flag: Callable[[], bool] | None = None,
) -> list[TIRCandidate]:
    """Run the OpTIR optimization algorithm.

    Flow:
        1. Validate input; resolve vector upstream (35 nt).
        2. First pass: enumerate with PREFERRED_CODONS only.
        3. Check total combinations against max_combinations.
        4. Compute ΔG in parallel; report progress via progress_cb.
        5. Filter candidates with ΔG > dg_threshold; sort by ΔG descending.
        6. If no results and allow_rare_if_needed=True, re-run with ALL_CODONS.
        7. Return top_n candidates.

    Args:
        params: OpTIR optimization parameters.
        progress_cb: Progress callback (done_count, total_count).
            Called approximately every 1% progress.
        cancel_flag: Cancellation check function. Returns True if the
            computation should be aborted.

    Returns:
        List of TIRCandidate sorted by ΔG (descending = least stable first).

    Raises:
        InvalidSequenceError: If the amino acid sequence is invalid.
        CombinationOverflowError: If combinations exceed max_combinations.
    """
    from optir.utils import validate_aa_sequence

    # Step 1: Validate input
    validate_aa_sequence(params.aa_seq)
    upstream = get_upstream(params.vector, params.custom_upstream)

    aa_seq = params.aa_seq.strip().upper()

    # Clear the folding cache for a fresh run
    clear_cache()

    # Step 2: First pass with preferred codons only
    candidates = _run_pass(
        aa_seq=aa_seq,
        upstream=upstream,
        allow_rare=False,
        params=params,
        progress_cb=progress_cb,
        cancel_flag=cancel_flag,
    )

    # Check cancel before deciding on second pass
    if cancel_flag and cancel_flag():
        return []

    # Step 5-6: If no candidates and rare codons allowed, try second pass
    if not candidates and params.allow_rare_if_needed:
        logger.info("No candidates found with preferred codons. Trying with rare codons...")
        if progress_cb:
            progress_cb(0, 0)  # Signal start of second pass

        # Use sensitive positions strategy to limit combinations
        candidates = _run_pass(
            aa_seq=aa_seq,
            upstream=upstream,
            allow_rare=True,
            params=params,
            progress_cb=progress_cb,
            cancel_flag=cancel_flag,
            sensitive_positions=params.rare_sensitive_positions,
        )

        # Check cancel before deciding on third pass
        if cancel_flag and cancel_flag():
            return []

        if not candidates:
            # Last resort: full rare enumeration (if within limits)
            total_rare = count_codons(aa_seq, allow_rare=True)
            if total_rare <= params.max_combinations:
                candidates = _run_pass(
                    aa_seq=aa_seq,
                    upstream=upstream,
                    allow_rare=True,
                    params=params,
                    progress_cb=progress_cb,
                    cancel_flag=cancel_flag,
                    sensitive_positions=None,  # All positions can use rare
                )

    # Sort by ΔG descending (least negative / most favorable for expression first)
    candidates.sort(key=lambda c: c.delta_g, reverse=True)

    return candidates[: params.top_n]


def _run_pass(
    aa_seq: str,
    upstream: str,
    allow_rare: bool,
    params: OpTIRParams,
    progress_cb: Callable[[int, int], None] | None = None,
    cancel_flag: Callable[[], bool] | None = None,
    sensitive_positions: list[int] | None = None,
) -> list[TIRCandidate]:
    """Run a single enumeration pass (preferred or with rare codons).

    Args:
        aa_seq: 12-AA sequence.
        upstream: 35 nt upstream RNA sequence.
        allow_rare: Whether to include rare codons.
        params: OpTIR parameters.
        progress_cb: Progress callback.
        cancel_flag: Cancellation check.
        sensitive_positions: Positions where rare codons are allowed.

    Returns:
        List of candidates passing the ΔG threshold.
    """
    # Count total combinations
    if allow_rare and sensitive_positions:
        # Calculate for sensitive-position strategy
        total = 1
        for i, aa in enumerate(aa_seq[1:], start=2):
            if i in sensitive_positions:
                total *= len(get_codons(aa, allow_rare=True))
            else:
                total *= len(get_codons(aa, allow_rare=False))
    else:
        total = count_codons(aa_seq, allow_rare=allow_rare)

    # Check safety limit
    if total > params.max_combinations:
        raise CombinationOverflowError(
            f"Total codon combinations ({total:,}) exceeds the safety limit "
            f"({params.max_combinations:,}). Try reducing the search space by "
            f"limiting rare codon positions or increasing the threshold."
        )

    if total == 0:
        return []

    # Generate all codon combinations
    codon_combos, rare_pos_lists = _generate_codon_combinations(
        aa_seq, allow_rare=allow_rare, sensitive_positions=sensitive_positions
    )

    # Build TIR sequences for all combinations
    # TIR = upstream (35 nt) + AUG + codons for positions 2-12 (11 × 3 = 33 nt) = 71 nt
    tir_tasks = []
    for codon_combo, rare_pos in zip(codon_combos, rare_pos_lists):
        coding_rna = "AUG" + "".join(codon_combo)  # 36 nt
        full_tir_rna = upstream + coding_rna  # 71 nt
        used_rare = len(rare_pos) > 0
        tir_tasks.append((upstream, coding_rna, full_tir_rna, rare_pos, used_rare))

    # Compute ΔG in parallel
    candidates: list[TIRCandidate] = []
    done = 0
    report_interval = max(1, total // 100)  # Report every ~1%

    if params.n_workers <= 1 or total <= 100:
        # Sequential computation for small jobs
        for task in tir_tasks:
            if cancel_flag and cancel_flag():
                break

            result = _compute_dg_for_tir(task)
            done += 1

            if result and result.delta_g > params.dg_threshold:
                candidates.append(result)

                # Early stopping
                if (
                    params.enable_early_stop
                    and len(candidates) >= params.top_n * params.early_stop_multiplier
                ):
                    break

            if progress_cb and done % report_interval == 0:
                progress_cb(done, total)
    else:
        # Parallel computation with responsive cancel checking.
        # Submit futures in batches so that unstarted futures can be
        # actually cancelled when the user requests cancellation.
        executor = ProcessPoolExecutor(max_workers=params.n_workers)
        # Keep at most 2× workers in flight so most futures are still
        # cancellable (not yet picked up by a worker process).
        max_inflight = params.n_workers * 2

        all_tasks = iter(tir_tasks)
        futures: dict = {}  # future -> task
        # Seed initial batch
        for task in itertools.islice(all_tasks, max_inflight):
            futures[executor.submit(_compute_dg_for_tir, task)] = task

        try:
            while futures:
                if cancel_flag and cancel_flag():
                    break

                done_set, not_done = wait(
                    futures, timeout=0.5, return_when=FIRST_COMPLETED
                )

                for future in done_set:
                    del futures[future]
                    try:
                        result = future.result()
                        done += 1

                        if result and result.delta_g > params.dg_threshold:
                            candidates.append(result)

                            if (
                                params.enable_early_stop
                                and len(candidates) >= params.top_n * params.early_stop_multiplier
                            ):
                                # Drain remaining iterator & break
                                all_tasks = iter([])
                                break

                    except Exception as e:
                        done += 1
                        logger.warning(f"Worker failed: {e}")

                # Refill batch from remaining tasks
                for task in itertools.islice(all_tasks, max_inflight - len(futures)):
                    futures[executor.submit(_compute_dg_for_tir, task)] = task

                if progress_cb and done % report_interval == 0:
                    progress_cb(done, total)
        finally:
            for f in futures:
                f.cancel()
            executor.shutdown(wait=False, cancel_futures=True)

    # Final progress report
    if progress_cb:
        progress_cb(done, total)

    return candidates
